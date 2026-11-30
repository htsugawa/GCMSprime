nmf_files <- function(files, time_range, mass = NULL) {
  need_package("mzR")
  if (!is.null(time_range) && (!is.numeric(time_range) || length(time_range) != 2L ||
      any(!is.finite(time_range)) || diff(time_range) <= 0))
    stop("time_range must contain increasing retention times in minutes.")
  samples <- lapply(files, function(file) {
    f <- mzR::openMSfile(file)
    on.exit(mzR::close(f))
    rt <- mzR::header(f)$retentionTime / 60
    j <- seq_along(rt)
    if (!is.null(time_range)) j <- j[rt >= time_range[1L] & rt <= time_range[2L]]
    if (!length(j)) stop("The window is empty in ", file)
    spectra <- mzR::peaks(f, j)
    if (is.matrix(spectra)) spectra <- list(spectra)
    list(time = rt[j], spectra = spectra)
  })
  if (is.null(mass)) {
    limits <- unlist(lapply(samples, function(s)
      unlist(lapply(s$spectra, function(a) if (nrow(a)) range(a[,1L])))))
    if (!length(limits)) stop("No measured ions in the selected window.")
    mass <- seq.int(floor(min(limits)+.5), floor(max(limits)+.5))
  }
  if (!is.numeric(mass) || !length(mass) || any(!is.finite(mass)) ||
      any(mass != floor(mass)) || is.unsorted(mass, strictly = TRUE))
    stop("mass must be increasing nominal ion channels.")
  ys <- lapply(samples, function(s) {
    y <- matrix(0, length(s$time), length(mass), dimnames = list(NULL, as.character(mass)))
    for (i in seq_along(s$spectra)) {
      a <- s$spectra[[i]]
      if (!nrow(a)) next
      counts <- rowsum(a[,2L,drop=FALSE], floor(a[,1L]+.5))
      col <- match(as.numeric(rownames(counts)),mass)
      y[i,col[!is.na(col)]] <- counts[!is.na(col),1L]
    }
    y
  })
  list(Y = ys, time = lapply(samples, "[[", "time"), mass = mass)
}

nmf_adapter <- function(method) {
  force(method)
  function(files, out, ncores, control, timeout, dots) {
    need_package("NMFbenchmarks")
    prep <- bench_time(nmf_files(files, control$time_range, control$mass))
    control$time_range <- NULL
    control$mass <- NULL
    cutoff <- if (is.null(control$occurrence)) .01 else control$occurrence
    if (!is.numeric(cutoff) || length(cutoff)!=1L || !is.finite(cutoff) ||
        cutoff<0 || cutoff>1) stop("occurrence must be between zero and one.")
    control$occurrence <- NULL
    args <- utils::modifyList(list(threads=ncores, timeout=timeout), as.list(control))
    data <- prep$value
    fit <- do.call(NMFbenchmarks::nmfBenchmark, c(list(Y=data$Y, method=method), args))
    saveRDS(fit,file.path(out,"factors.rds"))
    if (fit$status!="ok") stop(fit$message, " SVD diagnostics saved to factors.rds.")
    areas <- do.call(rbind,lapply(fit$H,colSums))
    keep <- areas>0
    if (ncol(areas)) keep <- sweep(areas,2L,apply(areas,2L,max)*cutoff,">")
    parts <- lapply(seq_along(files), function(i) {
      h <- fit$H[[i]]
      j <- which(keep[i,])
      rt <- data$time[[i]]
      peaks <- peak_table(sample_id(files[i]), j,
        rt[vapply(j,function(k) which.max(h[,k]),0L)], areas[i,j],
        vapply(j,function(k) max(h[,k]),0.), group=j)
      records(peaks, lapply(j,function(k) positive_pairs(data$mass,fit$S[k,])),
                     lapply(j,function(k) positive_pairs(rt,h[,k])))
    })
    ans <- combine_records(parts,"integrated counts","component TIC")
    ans$analysis <- fit$elapsed_s
    ans$preparation <- prep$seconds
    ans$shared <- fit$rank
    ans$rank_source <- fit$rank_source
    ans$note <- paste("Factor count",fit$rank_source,"| start",fit$start)
    ans$tic_units <- TRUE
    ans
  }
}
