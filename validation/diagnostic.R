source("models.R")
for(m in models){
 f=readRDS(paste0("raw/",m,".rds"))
 W=f$Estimates$Weight_estimates
 csv(data.frame(block=rownames(W),W),paste0("raw/",m,"_weights.csv"))
}
