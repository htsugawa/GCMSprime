library(logconNMF)
out <- normalizePath(commandArgs(TRUE)[1L])
batch<-readRDS(file.path(out,"fit.rds")); fit<-batch$coupled
writeBin(as.double(t(fit$P)),file.path(out,"P.bin"),size=8L,endian="little")
calls<-do.call(rbind,lapply(seq_along(fit$paths),function(i){
  x<-logconNMF::sampleNMF(fit,i)
  if(!length(x$compound_id)) return(NULL)
  data.frame(sample=i,call=seq_along(x$compound_id),factor=x$compound_id,
             time=x$time[x$apex_scan],area=rowSums(stats::coef(x)))
}))
stopifnot(nrow(calls)==fit$L,all(calls$area>0))
write.csv(calls,file.path(out,"calls.csv"),row.names=FALSE)
