options(warn=1,digits=17)
library(cSEM)
stopifnot(packageVersion("cSEM")=="0.7.1")
d=read.csv("input/scored_items_only.csv",check.names=FALSE)
blocks=c(PIIT=4,PCR=4,SE=3,PEU=4,PU=3,PE=4,BI=3)
items=function(n) unlist(lapply(n,function(k)paste0(k,seq_len(blocks[k]))))
stopifnot(nrow(d)==185,identical(names(d),items(names(blocks))),all(is.finite(as.matrix(d))),all(sapply(d,sd)>0))
terms=list("25item"=c("SE ~ PIIT","PEU ~ PIIT + SE","PU ~ PIIT + SE + PCR + PEU","PE ~ PEU","BI ~ PIIT + PCR + PEU + PU + PE"),
 reduced17=c("PEU ~ SE","PU ~ SE + PEU","PE ~ PEU","BI ~ PEU + PU + PE"))
models=names(terms)
constructs=list("25item"=names(blocks),reduced17=names(blocks)[-(1:2)])
syntax=lapply(models,function(m)paste(c(terms[[m]],sapply(constructs[[m]],function(k)paste(k,"=~",paste(items(k),collapse=" + ")))),collapse="\n"))
names(syntax)=models
fit=function(m,i=1:185,model=syntax[[m]])csem(.data=d[i,items(constructs[[m]]),drop=FALSE],.model=model,
 .approach_weights="PLS-PM",.PLS_modes="modeA",.PLS_weight_scheme_inner="path",
 .disattenuate=FALSE,.approach_paths="OLS",.iter_max=500,.conv_criterion="diff_absolute",.tolerance=1e-9)
orientation=function(f)sign(rowSums(f$Estimates$Weight_estimates))
ref=read.csv("input/python_reference.csv")
paths=function(m,f,s){
 keys=ref$key[ref$model==m & ref$metric=="path"]
 a=sub("->.*","",keys);b=sub(".*->","",keys)
 setNames(f$Estimates$Path_estimates[cbind(b,a)]*s[a]*s[b],keys)
}
csv=function(x,name){
 for(k in names(x))if(is.double(x[[k]]))x[[k]]=sprintf("%.17g",x[[k]])
 write.csv(x,name,row.names=FALSE)
}
