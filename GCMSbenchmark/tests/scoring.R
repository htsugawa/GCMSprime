library(GCMSbenchmark)
internal <- asNamespace("GCMSbenchmark")
time <- c(.9,1,1.05,1.2)
truth <- list(sample=list(id=c("a","b"),time=time,mass=c(44,55),
  H=cbind(c(0,3,0,0),c(0,0,4,0)),P=diag(2),area=c(3,4),
  apex=c(1,1.05),acid=c(FALSE,TRUE)))
peaks <- internal$peak_table("sample",1:3,c(1,1.05,1.06),c(3,4,4))
f <- internal$records(peaks,list(rbind(c(44,1),c(44.01,1)),
  rbind(c(55,3)),rbind(c(55,2))),
  list(cbind(time,c(0,3,0,0)),cbind(time,c(0,0,4,0)),NULL),"integrated counts")
f$status <- "ok"
f$message <- ""
x <- structure(list(methods=list(test=f),files="sample.cdf"),class="GCMSbenchmark")
s <- scoreGCMSbenchmark(x,truth)
stopifnot(s$summary$TP==2L,s$summary$FP==1L,s$summary$FN==0L,
  s$summary$acid_TP==1L,s$summary$area_median_error_factor==0,
  all(s$matches$spectral_cosine==1),all(s$matches$profile_cosine==1))
stopifnot(s$summary$median_area_error_pct == 0, s$summary$q25_area_error_pct == 0,
          s$summary$q75_area_error_pct == 0)
errors <- internal$peak_area_error_summary(data.frame(area_true = c(2, 2, 2, 0, NA),
  area_estimated = c(1, 4, 0, 7, 1)))
stopifnot(errors$median_area_error_pct == 100, errors$q25_area_error_pct == 75,
          errors$q75_area_error_pct == 100)
unscaled <- x
unscaled$methods$test$area_kind <- "relative intensity"
stopifnot(is.na(scoreGCMSbenchmark(unscaled,truth)$summary$median_area_error_pct))
stopifnot(is.na(scoreGCMSbenchmark(x)$summary$F1),
          is.na(scoreGCMSbenchmark(x)$summary$median_area_error_pct))
stopifnot(s$summary$true_rank==2L,is.na(s$summary$estimated_rank),is.na(s$summary$rank_exact))
y <- x
names(y$methods) <- "GCMSprime"
single <- scoreGCMSbenchmark(y,truth)$summary
stopifnot(single$estimated_rank==3L,identical(single$rank_exact,FALSE))
y$files <- c("sample.cdf","second.cdf")
both <- c(truth,list(second=truth$sample))
y$methods$GCMSprime$shared <- 2L
joint <- scoreGCMSbenchmark(y,both)$summary
stopifnot(joint$true_rank==2L,joint$estimated_rank==2L,isTRUE(joint$rank_exact))
# Both mzmine resolver labels report the unfiltered alignment count.
for (resolver in c("mzmine", "mzmine-local-minimum")) {
  aligned <- y
  names(aligned$methods) <- resolver
  aligned$methods[[resolver]]$shared <- 5L
  scored <- scoreGCMSbenchmark(aligned, both)$summary
  blind <- scoreGCMSbenchmark(aligned)$summary
  stopifnot(scored$estimated_rank == 5L, scored$TP == 2L,
            scored$distinct_truth_compounds_matched == 2L, is.na(blind$distinct_truth_compounds_matched),
            identical(scored$rank_exact, FALSE), blind$estimated_rank == 5L,
            is.na(blind$rank_exact))
}
second <- f
second$peaks$sample <- "second"
repeated <- internal$combine_records(list(f, second), "integrated counts", "component TIC")
repeated$status <- "ok"
repeated$message <- ""
duplicate_batch <- y
duplicate_batch$methods <- list(test=repeated)
deduplicated <- scoreGCMSbenchmark(duplicate_batch, both)$summary
stopifnot(deduplicated$TP == 4L, deduplicated$distinct_truth_compounds_matched == 2L)
missing_truth <- scoreGCMSbenchmark(y)$summary
stopifnot(is.na(missing_truth$true_rank),is.na(missing_truth$rank_exact))

area <- internal$area_regression(data.frame(area_true=c(1,10,100,1,NA),
  area_estimated=c(5,50,500,0,10)))
stopifnot(nrow(area$data)==3L,isTRUE(all.equal(area$adjusted_R2,1)),
  isTRUE(all.equal(unname(stats::coef(area$fit)[2L]),1)))
stopifnot(is.na(internal$area_regression(data.frame(area_true=rep(1,3),
  area_estimated=1:3))$adjusted_R2))

f <- tempfile(fileext=".elu")
writeLines(c("NAME: |SC2|CN1|AM3|FR1-3|RT1|", "RE","0 3 0",
  "NUM PEAKS: 2", "(44,100 )(55,9 B0.1)"),f)
e <- internal$read_elu(f,"sample",time)
stopifnot(e$peaks$area==3,e$peaks$amdis_base_ion_signal==3,
  all(e$spectra[[1L]][,1L]==c(44,55)),all(e$profiles[[1L]][,1L]==time[1:3]))
