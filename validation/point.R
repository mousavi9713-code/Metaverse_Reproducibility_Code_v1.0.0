source("models.R")
print(sessionInfo())
print(formals(csem))
write.csv(installed.packages()[,c("Package","Version","Built")],"logs/packages.csv",row.names=FALSE)
stopifnot(nrow(ref)==71,!anyDuplicated(ref[1:3]))
out=list()
for(m in models){
 cat(m,syntax[[m]],"\n")
 f=fit(m);w=f$Information$Weight_info;print(w)
 saveRDS(f,paste0("raw/",m,".rds"))
 capture.output(print(summarize(f)),file=paste0("raw/",m,".txt"))
 e=f$Estimates;s=orientation(f);print(s)
 H=e$Construct_scores
 print(apply(H,2,sd))
 stopifnot(w$Convergence_status,all(w$Modes=="modeA"),all(s!=0),nrow(H)==185,
  max(abs(cor(H,as.matrix(d[,colnames(e$Loading_estimates)]))*f$Information$Model$measurement-e$Loading_estimates))<1e-10)
 y=ref[ref$model==m,1:3]
 y$csem_raw=NA_real_; y$multiplier=1L
 for(i in seq_len(nrow(y))){
 k=y$key[i]; a=strsplit(k,"->|:")[[1]]
 if(y$metric[i]=="R2") y$csem_raw[i]=e$R2[k] else if(y$metric[i]=="path"){
 y$csem_raw[i]=e$Path_estimates[a[2],a[1]];y$multiplier[i]=prod(s[a])
 }else{
 y$csem_raw[i]=e$Loading_estimates[a[1],a[2]];y$multiplier[i]=s[a[1]]
 }
 }
 stopifnot(all(is.finite(y$csem_raw)),all(abs(y$multiplier)==1),
 sum(f$Information$Model$structural)==sum(y$metric=="path"),
 sum(f$Information$Model$measurement)==sum(y$metric=="loading"))
 out[[m]]=y
}
csv(do.call(rbind,out),"raw/point.csv")
print(sessionInfo())
