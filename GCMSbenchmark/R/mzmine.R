read_mgf <- function(path) {
  x <- trimws(readLines(path,warn=FALSE))
  start <- which(x=="BEGIN IONS")
  stop <- which(x=="END IONS")
  if (length(start)!=length(stop) || any(stop<=start))
    stop("Malformed mzmine MGF export.",call.=FALSE)
  ids <- vapply(seq_along(start),function(i) {
    rows <- x[seq.int(start[i]+1L,stop[i]-1L)]
    id <- sub("^FEATURE_ID=","",grep("^FEATURE_ID=",rows,value=TRUE))
    if (length(id)==1L) id else sub("^SCANS=","",grep("^SCANS=",rows,value=TRUE))[1L]
  },"")
  ans <- lapply(seq_along(start),function(i) {
    rows <- x[seq.int(start[i]+1L,stop[i]-1L)]
    rows <- rows[grepl("^[0-9.]+[[:blank:]]",rows)]
    numeric_pairs(paste(rows,collapse=";"),"[[:blank:]]+")
  })
  if (anyNA(ids) || anyDuplicated(ids)) stop("Ambiguous mzmine MGF identifiers.",call.=FALSE)
  stats::setNames(ans,ids)
}

# The GNPS export pairs a quantification CSV with an MGF of the same stem.
# In per-sample exports each table starts its own sequence of feature IDs.
read_mzmine_exports <- function(out, files, inputs, aligned, group_table = NULL) {
  tables <- list.files(out, "_quant[.]csv$", full.names = TRUE, ignore.case = TRUE)
  split_groups <- !is.null(group_table)
  if (split_groups) {
    groups <- utils::read.csv(group_table, check.names = FALSE)
    if (!"row ID" %in% names(groups) || anyNA(groups[["row ID"]]) || anyDuplicated(groups[["row ID"]]))
      stop("Invalid mzmine alignment group IDs.", call. = FALSE)
    tables <- tables[basename(tables) != basename(group_table)]
  }
  if (length(tables) != (if (aligned) 1L else length(files)))
    stop("Expected one quantification table per exported feature list in ", out, call. = FALSE)
  parts <- vector("list", length(files))
  area_columns <- paste0(basename(inputs), " Peak area")
  for (table in tables) {
    mgf <- sub("_quant[.]csv$", ".mgf", table, ignore.case = TRUE)
    if (!file.exists(mgf) && length(tables) == 1L && !split_groups) {
      candidates <- list.files(out, "[.]mgf$", full.names = TRUE, ignore.case = TRUE)
      if (length(candidates) == 1L) mgf <- candidates
    }
    if (!file.exists(mgf)) stop("Missing spectral export for ", basename(table), call. = FALSE)
    a <- utils::read.csv(table, check.names = FALSE)
    ms <- read_mgf(mgf)
    ids <- as.character(a[["row ID"]])
    if (!all(c("row ID", "row retention time", "row m/z") %in% names(a)) ||
        anyNA(ids) || anyDuplicated(ids))
      stop("Invalid mzmine quantification table: ", basename(table), call. = FALSE)
    samples <- which(area_columns %in% names(a))
    if (length(samples) != (if (aligned) length(files) else 1L) ||
        any(lengths(parts[samples]) > 0L))
      stop("mzmine export does not identify the expected input samples: ", basename(table), call. = FALSE)
    for (i in samples) {
      area <- a[[area_columns[i]]]
      keep <- which(is.finite(area) & area > 0)
      rt_column <- paste0(basename(inputs[i]), " RT")
      if (!rt_column %in% names(a)) rt_column <- "row retention time"
      active <- ids[keep]
      if (!all(active %in% names(ms)))
        stop("Missing spectrum for a quantified feature in ", basename(table), call. = FALSE)
      if (split_groups) {
        group_area <- groups[[area_columns[i]]]
        observed <- which(is.finite(group_area) & group_area > 0)
        if (is.null(group_area) || !setequal(active, as.character(groups[["row ID"]][observed])) ||
            !identical(as.numeric(area[keep]), as.numeric(group_area[match(active, groups[["row ID"]])])))
          stop("Per-sample feature IDs or areas disagree with the mzmine alignment in ", basename(table),
               call. = FALSE)
      }
      peaks <- peak_table(sample_id(files[i]), active, a[[rt_column]][keep], area[keep],
                          group = if (aligned || split_groups) active else rep(NA_character_, length(keep)))
      peaks$quant_mass <- a[["row m/z"]][keep]
      parts[[i]] <- records(peaks, unname(ms[active]))
    }
  }
  if (any(lengths(parts) == 0L)) stop("Missing mzmine sample export.", call. = FALSE)
  ans <- combine_records(parts, "mzmine representative-ion area", "unavailable")
  if (length(files) > 1L) {
    ans$shared <- if (split_groups) nrow(groups) else if (aligned) nrow(a) else NA_integer_
    ans$note <- if (split_groups) "Native GC alignment groups with sample-specific retention times, spectra and areas." else
      if (aligned) "Aligned group retention times and spectra are shared across samples." else
      "Each sample has its own deconvolved spectra and peak list. No cross-sample rank was estimated."
  }
  ans
}

bench_mzmine <- function(files, out, ncores, control, timeout, dots) {
  exe <- executable(control$exe, "mzmine_console.exe")
  batch <- if (is.null(control$batch))
    system.file("extdata", "mzmine-gcei.mzbatch", package = "GCMSbenchmark") else control$batch
  if (length(batch) != 1L || !file.exists(batch))
    stop("Supply an exported mzmine GC-EI .mzbatch in control.", call. = FALSE)
  batch <- normalizePath(batch, winslash = "/", mustWork = TRUE)
  out <- normalizePath(out, winslash = "/", mustWork = TRUE)
  need_package("xml2")
  xml <- xml2::read_xml(batch)
  steps <- xml2::xml_find_all(xml, "/batch/batchstep")
  modules <- sub(".*[.]", "", xml2::xml_attr(steps, "method"))
  align <- match("GCAlignerModule", modules)
  split <- match("SplitAlignedFeatureListModule", modules)
  group_table <- NULL
  # mzmine's split module retains aligned row IDs in the individual feature lists.
  if (!is.na(align) && !is.na(split) && split == align + 2L &&
      modules[align + 1L] == "GnpsFbmnExportAndSubmitModule") {
    if (length(files) == 1L) {
      xml2::xml_remove(steps[align:split])
    } else {
      target <- xml2::xml_find_first(steps[align + 1L], "./parameter[@name='Filename']/current_file")
      name <- basename(chartr("\\", "/", xml2::xml_text(target)))
      group_table <- file.path(out, paste0(tools::file_path_sans_ext(name), "_quant.csv"))
    }
  }
  filenames <- xml2::xml_find_all(xml, "//batchstep/parameter[@name='Filename']/*[self::last_file or self::current_file]")
  per_sample <- any(grepl("{}", xml2::xml_text(filenames), fixed = TRUE))
  grouped <- !per_sample && any(grepl("Aligner", modules))
  if (length(list.files(out, "_quant[.]csv$|[.]mgf$|[.]msp$|^result", ignore.case = TRUE)))
    stop("mzmine exports already exist. Use a fresh output directory.", call. = FALSE)
  if (per_sample) {
    # Keep mzmine's per-list substitution and direct all exports to this run.
    xml2::xml_text(filenames) <- file.path(out, basename(chartr("\\", "/", xml2::xml_text(filenames))))
    batch <- file.path(out, "settings.mzbatch")
    xml2::write_xml(xml, batch)
    prep <- list(value = files, seconds = 0)
    output <- character()
  } else {
    prep <- bench_time(stage_inputs(files, file.path(out, "input"), "mzXML"))
    output <- c("-output", file.path(out, "result"))
  }
  input_list <- file.path(out, "files.txt")
  writeLines(normalizePath(prep$value, winslash = "\\", mustWork = TRUE), input_list)
  temp <- tempfile("temp-", tmpdir = out)
  dir.create(temp)
  user <- if (is.null(control$user_file)) character() else
    c("-user", normalizePath(control$user_file, winslash = "\\", mustWork = TRUE))
  run <- bench_time(run_logged(exe, c(user, "-batch", batch, "-input", input_list, output,
    "-threads", as.character(ncores), "-temp", temp), out, file.path(out, "run.log"), timeout))
  ans <- read_mzmine_exports(out, files, prep$value, aligned = grouped, group_table = group_table)
  ans$analysis <- run$seconds
  ans$preparation <- prep$seconds
  ans
}
