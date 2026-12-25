release = "2.1.0"
suppressPackageStartupMessages(library(lcmm))
library(splines)
a=commandArgs(TRUE)
k=a[1];g=as.integer(a[2]);root=a[3];out=a[4];lp=a[5]
stem=file.path(out,paste0(k,"_k",g))
tag=""
dir.create(lp,recursive=TRUE,showWarnings=FALSE)
original=file.path(root,paste0(k,"_SIC_model_k",g,"_3dots96h",tag,"_all.rds"))
candidate=file.path(root,paste0(k,"_96"),paste0("refit_k",g,".rds"))
if(!file.exists(original) && !file.exists(candidate)) stop("Run trajectory_lcmm.R for 96 hours first.")
base=readRDS(if(file.exists(original)) original else candidate)
readh=function(h) read.csv(file.path(out,paste0(k,h,".csv")))
d=readh(96)
basis=ns(d$time_bin,df=3,Boundary.knots=range(d$time_bin))
addT=function(x){b=predict(basis,x$time_bin);x$T1=b[,1];x$T2=b[,2];x$T3=b[,3];x}
d=addT(d)
m=lcmm(SIC~T1+T2+T3,mixture=~T1+T2+T3,random=~1,subject="stay_id",classmb=~1,ng=g,link="thresholds",data=d,B=base$best,maxiter=250,verbose=FALSE)
print(c(m$conv,m$BIC,m$ns,m$niter));saveRDS(m,paste0(stem,".rds"));stopifnot(m$conv==1)
pp=m$pprob
write.csv(data.frame(K=g,N=m$ns,BIC=m$BIC,SABIC=-2*m$loglik+length(m$best)*log((m$ns+2)/24),Min_Class_Pct=min(table(pp$class))/m$ns,Mean_PostProb=mean(apply(pp[,3:(g+2)],1,max)),Convergence=m$conv),paste0(stem,"fit.csv"),row.names=FALSE)
if(g==3){
  t=addT(data.frame(time_bin=seq(0,96,length.out=50)))
  m$call$ng=3
  cur=predictY(m,t,var.time="time_bin")$pred
  ord=order(colMeans(cur));print(ord)
  pp$Final_Clinical_Class=match(pp$class,ord);pp$Stable_Class=paste("Pattern",pp$Final_Clinical_Class)
  write.csv(pp,file.path(lp,paste0(k,"_SIC_Phenotypes_k3_3dots96h",tag,"_all.csv")),row.names=FALSE)
  write.csv(data.frame(time_bin=t$time_bin,cur[,ord]),paste0(stem,"curves.csv"),row.names=FALSE)
  u=addT(readh(72));p=predictClass(m,newdata=u,subject="stay_id")
  names(p)[1]="stay_id";p$Final_Clinical_Class=match(p$class,ord)
  write.csv(p,paste0(stem,"short.csv"),row.names=FALSE)
}
