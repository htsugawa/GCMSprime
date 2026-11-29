directory <- commandArgs(TRUE)[1L]
stopifnot(length(directory)==1L,!is.na(directory))
dir.create(directory,recursive=TRUE,showWarnings=FALSE)
template<-readRDS(system.file("benchmarks","gcms-data2-background.rds",package="GCMSbenchmark",mustWork=TRUE))
print(c(dispersion=template$dispersion,area=template$area))
bg<-template$basis%*%template$alpha
mass<-30:579
env<-new.env()
data("simulatedSpectra",package="L0glm",envir=env)
out<-matrix(.2*median(bg),nrow(bg),length(mass))
out[,match(as.integer(colnames(env$simulatedSpectra)),mass)]<-bg
writeBin(as.double(t(out)),file.path(directory,"background.bin"),size=8L,endian="little")
write.csv(data.frame(rows=nrow(out),ions=ncol(out),area=template$area,dispersion=template$dispersion),file.path(directory,"background.csv"),row.names=FALSE)
