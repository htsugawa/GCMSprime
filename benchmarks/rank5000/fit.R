# Rscript fit.R CDF_DIRECTORY PSF_STANDARD_CDF NEW_OUTPUT_DIRECTORY
library(GCMSprime)
library(logconNMF)
args <- commandArgs(TRUE)
stopifnot(length(args)==3L, length(list.files(args[1L], "[.]cdf$", ignore.case=TRUE))==100L)
out <- args[3L]
if (dir.exists(file.path(out,"analysis"))) stop("Use a fresh analysis directory.")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
ncores <- 16L
set.seed(171117L)
start <- proc.time()[["elapsed"]]
standard <- GCMSprime:::GCMS_read_cdf(args[2L],NULL)
psf <- estimatePSF(standard$Y,time=standard$time,family=quasipoisson("identity"),
  method="standard",nwindows=10L,precluster=1L,ncores=8L)
rm(standard)
calibration <- proc.time()[["elapsed"]]-start
batch <- gcmsDeco(args[1L],output_dir=file.path(out,"analysis"),ncores=ncores,
  psf_control=list(standard=psf),
  batch=list(workers=8L,coupling=list(penalty_search=TRUE)),verbose=TRUE)
elapsed <- proc.time()[["elapsed"]]-start
summary <- cbind(data.frame(mode="package", samples=100L,seconds=elapsed,calibration_seconds=calibration),
  batch$coupled$conditional_objective)
summary$GIC <- as.numeric(GCMSprime::GIC(batch))
summary$initial_seconds <- batch$coupled$seconds["initial"]
summary$conditional_seconds <- batch$coupled$seconds["simultaneous"]
write.csv(summary,file.path(out,"fit.csv"),row.names=FALSE)
stage_times <- as.data.frame(as.list(c(calibration=calibration,batch$seconds)))
write.csv(stage_times,file.path(out,"timing.csv"),row.names=FALSE)
saveRDS(batch,file.path(out,"fit.rds"))
