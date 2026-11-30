# Score every full sample against every reference with the 16-sample benchmark's rules.
out <- normalizePath(commandArgs(TRUE)[1L])
key <- file.path(out, "scoring")
mass <- 30:579
read_spectra <- function(path) {
  n <- file.info(path)$size / 8
  stopifnot(n %% length(mass) == 0)
  matrix(readBin(path, "double", n=n, endian="little"), ncol=length(mass), byrow=TRUE)
}
refs <- read.csv(file.path(key, "references.csv"))
reference <- list(mass=mass, P=read_spectra(file.path(key, "reference.f64")), ri=refs$ri, id=refs$id)
factors <- read_spectra(file.path(out, "P.bin"))
stopifnot(nrow(reference$P)==nrow(refs), all(is.finite(factors)), all(factors>=0),
          all(abs(rowSums(factors)-1)<1e-7))
spectra <- lapply(seq_len(nrow(factors)), function(k) {
  ions <- which(factors[k,]>0)
  cbind(mass[ions], factors[k,ions])
})
occurrences <- read.csv(file.path(key, "occurrences.csv"))
occurrences$acid <- tolower(occurrences$acid)=="true"
calls <- read.csv(file.path(out, "calls.csv"))
calibrations <- read.csv(file.path(key, "calibrations.csv"))
stopifnot(!anyDuplicated(calls[c("sample","call")]), !anyDuplicated(calls[c("sample","factor")]),
          all(calls$area>0), all(calls$factor %in% seq_len(nrow(factors))))
score_sample <- function(sample) {
  peaks <- calls[calls$sample==sample,,drop=FALSE]
  truth <- as.list(occurrences[occurrences$sample==sample,,drop=FALSE])
  truth$ri_calibration <- calibrations[calibrations$sample==sample,,drop=FALSE]
  fit <- list(peaks=data.frame(id=peaks$call, rt=peaks$time, area=peaks$area),
              spectra=spectra[peaks$factor], profiles=vector("list", nrow(peaks)))
  scores <- GCMSbenchmark:::reciprocal_sample(fit, seq_len(nrow(peaks)), truth,
    reference, as.character(sample), "GCMSprime", 30, .70, .001)
  m <- scores$matches
  id <- as.integer(m$estimate_id)
  known <- data.frame(sample=rep.int(sample,nrow(m)), call=id, factor=peaks$factor[match(id,peaks$call)],
    truth_id=as.integer(m$truth_id), cosine=m$spectral_cosine,
    area_ratio=m$area_estimated/m$area_true, acid=m$acid)
  other <- scores$identifications[!scores$identifications$estimate_id %in% id,,drop=FALSE]
  missed <- data.frame(sample=rep.int(sample,nrow(other)),call=as.integer(other$estimate_id),
    factor=peaks$factor[other$peak_row],best_reference=as.integer(other$reference_id),
    present=other$present,cosine=other$spectral_cosine,ri=other$ri_estimated)
  n <- nrow(m)
  list(matches=known, unmatched=missed, count=data.frame(sample=sample, true=length(truth$id),
    calls=nrow(peaks), TP=n, FP=nrow(peaks)-n, FN=length(truth$id)-n))
}
samples <- sort(unique(occurrences$sample))
workers <- parallel::makeCluster(min(4L,length(samples)))
scored <- tryCatch({
  parallel::clusterExport(workers, c("score_sample","calls","occurrences","calibrations","spectra","reference"))
  parallel::parLapplyLB(workers, samples, score_sample)
}, finally=parallel::stopCluster(workers))
combine <- function(field) do.call(rbind,lapply(scored,\(s) s[[field]]))
by_sample <- combine("count")
matches <- combine("matches")
unmatched <- combine("unmatched")
links <- unique(matches[c("truth_id","factor")])
links_per_truth <- table(links$truth_id)
split_ids <- as.integer(names(links_per_truth)[links_per_truth>1L])
by_factor <- aggregate(list(occurrences=matches$call),matches[c("truth_id","factor")],length)
split_table <- by_factor[by_factor$truth_id %in% split_ids,,drop=FALSE]
for (name in c("by-sample.csv","matches.csv","unmatched.csv","split-identities.csv")) {
  value <- switch(name, "by-sample.csv"=by_sample, "matches.csv"=matches,
                  "unmatched.csv"=unmatched, "split-identities.csv"=split_table)
  write.csv(value,file.path(out,name),row.names=FALSE)
}
summary <- read.csv(file.path(out,"fit.csv"))
if (file.exists(file.path(out,"process.csv"))) {
  measurement <- read.csv(file.path(out,"process.csv"))
  stopifnot(measurement$exit_code==0L)
  summary <- cbind(summary,measurement)
}
stopifnot(summary$rank==nrow(factors), summary$calls==nrow(calls),
          sum(by_sample$TP)==nrow(matches), sum(by_sample$FP)==nrow(unmatched))
summary$true_rank <- nrow(refs)
summary$TP <- sum(by_sample$TP)
summary$FP <- sum(by_sample$FP)
summary$FN <- sum(by_sample$FN)
summary$true_identities_recovered <- length(links_per_truth)
summary$true_identities_split <- length(split_ids)
summary$factors_never_matched <- nrow(factors)-length(unique(links$factor))
truth_n <- table(occurrences$id)
match_n <- table(factor(matches$truth_id,levels=names(truth_n)))
summary$identities_recovered_in_all_samples_by_one_factor <- sum(match_n==truth_n &
  !names(truth_n) %in% split_ids)
summary$acid_truth <- sum(occurrences$acid)
summary$acid_TP <- sum(matches$acid)
summary$median_acid_area_ratio <- median(matches$area_ratio[matches$acid])
area_error <- abs(matches$area_ratio - 1)
acid_error <- area_error[matches$acid]
summary$median_abs_acid_area_error <- median(acid_error)
summary$median_abs_area_error <- median(area_error)
summary$q25_abs_area_error <- unname(quantile(area_error, .25))
summary$q75_abs_area_error <- unname(quantile(area_error, .75))
summary$q25_abs_acid_area_error <- unname(quantile(acid_error, .25))
summary$q75_abs_acid_area_error <- unname(quantile(acid_error, .75))
write.csv(summary,file.path(out,"validation.csv"),row.names=FALSE)
print(summary[c("true_rank","rank","TP","FP","FN","acid_TP","seconds","GIC")])
