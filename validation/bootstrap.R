source("models.R")
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(20261214)
print(RNGkind())
B=5000L
indices=replicate(B,sample.int(185L,185L,replace=TRUE))
saveRDS(indices,"raw/indices.rds")
cat("Seed 20261214; paired case draws; 5000 attempts per model\n")
res=list()
for(m in models){
 base=readRDS(paste0("raw/",m,".rds"))
 model=base$Information$Model
 point=paths(m,base,orientation(base))
 check=fit(m,1:185,model)
 stopifnot(identical(point,paths(m,check,orientation(check))))
 worker=function(j){
 warn=character();it=NA_integer_;conv=NA;flips=""
 v=tryCatch(withCallingHandlers({
 f=fit(m,indices[,j],model)
 w=f$Information$Weight_info;it=w$Number_iterations;conv=w$Convergence_status
 stopifnot(isTRUE(conv),all(w$Modes=="modeA"))
 s=orientation(f);stopifnot(all(s!=0))
 flips=paste(names(s)[s<0],collapse="|")
 p=paths(m,f,s);stopifnot(all(is.finite(p)));p
 },warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e)conditionMessage(e))
 ok=is.numeric(v)
 list(value=if(ok)v else point*NA_real_,log=list(draw=j,iterations=it,converged=conv,valid=ok,flips=flips,warning=paste(warn,collapse=" | "),error=if(ok)"" else v))
 }
 print(system.time(ans<-parallel::mclapply(seq_len(B),worker,mc.cores=if(.Platform$OS.type=="windows")1L else 5L,mc.set.seed=FALSE)))
 log=do.call(rbind,lapply(ans,function(a)as.data.frame(a$log)))
 z=do.call(rbind,lapply(ans,"[[","value"))
 write.csv(log,paste0("logs/",m,"_draws.csv"),row.names=FALSE)
 csv(data.frame(draw=1:B,z,check.names=FALSE),paste0("raw/",m,"_paths.csv"))
 print(m);print(table(log$iterations,useNA="always"));print(table(log$valid));print(table(log$flips));print(table(log$warning))
 z=z[log$valid,,drop=FALSE];n=nrow(z)
 lo=colSums(z<=0);hi=colSums(z>=0)
 p=pmin(1,2*(pmin(lo,hi)+1)/(n+1))
 ci=apply(z,2,quantile,c(.025,.975),type=7)
 res[[m]]=data.frame(model=m,path=names(point),estimate=point,valid=n,mean=colMeans(z),se=apply(z,2,sd),lower95=ci[1,],upper95=ci[2,],nonpositive=lo,nonnegative=hi,p_sign=p,p_holm=p.adjust(p,"holm"))
}
csv(do.call(rbind,res),"Bootstrap_Results.csv")
print(sessionInfo())
