test_that("parallel pooled imports keep scan order and noise estimates", {
  skip_if_not_installed("ncdf4")
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root,recursive=TRUE))
  set.seed(1438)
  inputs <- file.path(root, paste0("sample",1:2,".cdf"))
  for (i in seq_along(inputs)) {
    y <- matrix(rpois(120L*6,30+i),120,6)
    writeGCMSCDF(y,inputs[i],time=seq_len(nrow(y))/60,mass=41:46)
  }
  read_group <- function(workers) {
    out <- file.path(root,paste0("workers",workers))
    dir.create(file.path(out,"samples"),recursive=TRUE)
    jobs <- lapply(seq_along(inputs),function(i) {
      list(id=paste0("sample",i),output=out,file=inputs[i],time_range=NULL,
           family=quasipoisson("identity"),dispersion=NULL,theta=NULL,
           correlation="none",threads=1L)
    })
    GCMS_batch_apply(jobs,workers,1L,fun=GCMS_read_pooled_sample)
  }
  one <- read_group(1L)
  two <- read_group(2L)
  for (i in seq_along(inputs)) {
    expect_identical(two[[i]]$time,one[[i]]$time)
    expect_identical(two[[i]]$total,one[[i]]$total)
    expect_equal(two[[i]]$spec$dispersion,one[[i]]$spec$dispersion)
    expect_identical(readRDS(two[[i]]$y),readRDS(one[[i]]$y))
  }
})


test_that("streamed Poisson Ward groups equal grouping the full stacked summaries", {
  set.seed(1309)
  d <- tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive=TRUE))
  mass <- 41:47
  ys <- lapply(c(15L, 21L, 13L), function(n) {
    y <- matrix(rpois(7L*n, rep(1:7, each=n)), n, 7L)
    y[,4L] <- 0L
    y
  })
  slices <- lapply(seq_along(ys), function(i) {
    path <- file.path(d,paste0(i,".rds"))
    saveRDS(ys[[i]],path)
    list(y=path)
  })
  stacked <- do.call(rbind,lapply(ys,function(y) rowsum(y,(seq_len(nrow(y))-1L)%/%3L)))
  for (k in c(1L,3L,6L)) {
    expected <- logconNMF::channelGroups(stacked,k,as.character(mass),ncores=1L,reserve_unknown=FALSE)
    expect_identical(GCMS_stream_groups(slices,3L,k,mass,1L),expected)
  }
})
