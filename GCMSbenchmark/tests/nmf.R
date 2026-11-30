library(GCMSbenchmark)
if (all(vapply(c("NMFbenchmarks","ALS","GCMSprime","mzR","ncdf4"),
               requireNamespace, TRUE, quietly=TRUE))) {
  d <- NMFbenchmarks::nmfBenchmarkWindow(2L)
  work <- tempfile("nmf-cdf-"); dir.create(work)
  file <- file.path(work,"sample_002.cdf")
  GCMSprime::writeGCMSCDF(d$Y[[1]],file,time=d$time[[1]],mass=d$mass)
  fit <- GCMSbenchmark(file,file.path(work,"out"),method="ALS",
           control=list(ALS=list(rank=3L,maxiter=4L)))
  stopifnot(fit$methods$ALS$status=="ok",fit$methods$ALS$shared==3L,
            is.na(fit$summary$estimated_rank),any(fit$methods$ALS$peaks$area>0))
  auto <- GCMSbenchmark(file,file.path(work,"blind"),method="ALS",
           control=list(ALS=list(rank="parallel",permutations=3L,maxiter=3L)))
  stopifnot(auto$methods$ALS$status=="ok",auto$summary$estimated_rank==auto$methods$ALS$shared)
}
