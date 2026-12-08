# Audited demonstration on the user's existing COAD objects. No outcome-based
# feature screening before CV, no external-cohort model selection/sign reversal.
args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)])
root <- normalizePath(file.path(dirname(script), "..", ".."), winslash = "/", mustWork = TRUE)
if (nzchar(Sys.getenv("BCMC_PROJECT_ROOT"))) root <- normalizePath(Sys.getenv("BCMC_PROJECT_ROOT"), winslash = "/")
libs <- c(file.path(root,"environment","R-library"))
.libPaths(c(libs[dir.exists(libs)], .libPaths()))
suppressPackageStartupMessages({library(qs2);library(survival);library(glmnet)})
set.seed(20261115)
data_root <- file.path(root,"data","bulk","coad")
out <- file.path(root, "results", "coad", "validation")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
objects <- lapply(c("TCGA","GSE29621","GSE17536"), function(x) qs_read(file.path(data_root,"processed",paste0("coad_",x,".qs2"))))
names(objects) <- c("TCGA","GSE29621","GSE17536")
qc <- list()
for (name in names(objects)) {
  o <- objects[[name]]
  stopifnot(is.matrix(o$expr),all(c("sample","time","status") %in% names(o$surv)))
  if (anyDuplicated(colnames(o$expr)) || anyDuplicated(o$surv$sample)) stop("Duplicate sample IDs in ",name)
  ix <- match(o$surv$sample,colnames(o$expr))
  keep <- !is.na(ix) & is.finite(o$surv$time) & o$surv$time>0 & o$surv$status %in% c(0,1)
  o$surv <- o$surv[keep,,drop=FALSE]
  o$expr <- o$expr[,ix[keep],drop=FALSE]
  if (name=="TCGA") {
    # One primary tumor per patient, deterministic barcode ordering.
    ord <- order(o$surv$sample); o$expr<-o$expr[,ord,drop=FALSE];o$surv<-o$surv[ord,,drop=FALSE]
    keep <- !duplicated(substr(o$surv$sample,1,12))
    o$expr<-o$expr[,keep,drop=FALSE];o$surv<-o$surv[keep,,drop=FALSE]
  }
  if (any(!is.finite(o$expr))) stop("Nonfinite expression; explicit preprocessing needed: ",name)
  qc[[name]] <- data.frame(cohort=name,n=nrow(o$surv),events=sum(o$surv$status),genes=nrow(o$expr),time_min=min(o$surv$time),time_max=max(o$surv$time))
  objects[[name]] <- o
}
write.csv(do.call(rbind,qc),file.path(out,"coad_qc.csv"),row.names=FALSE)
genes <- Reduce(intersect,lapply(objects,function(o)rownames(o$expr)))
genes <- setdiff(genes,"TAZ") # Stable ID unresolved (WWTR1 versus TAFAZZIN); never guess.
write.csv(data.frame(gene="TAZ",reason="Ambiguous historical symbol; WWTR1 versus TAFAZZIN, no stable ID in prior"),file.path(out,"excluded_ambiguous_symbols.csv"),row.names=FALSE)
if(length(genes)<10)stop("Insufficient shared candidate genes")
# Within-sample rank scores avoid assuming equivalence of TPM and array intensity.
# All 110 (or shared) prespecified substrates; a methodology deviation from paper.
rank_transform <- function(o) t(apply(o$expr[genes,,drop=FALSE],2,function(x)(rank(x,ties.method="average")-.5)/length(x)))
X <- lapply(objects,rank_transform)
tr<-objects$TCGA$surv; y<-Surv(tr$time,tr$status)
folds <- function(status,k=5) {
  id<-integer(length(status))
  for(ev in unique(status)){ix<-which(status==ev);id[ix]<-sample(rep(seq_len(k),length.out=length(ix)))}
  id
}
train_model <- function(x,time,event) {
  foldid<-folds(event,min(5,min(table(event))))
  candidates<-lapply(c(0,0.5,1),function(a){
    f<-cv.glmnet(x,Surv(time,event),family="cox",alpha=a,foldid=foldid,type.measure="C",nlambda=60,standardize=TRUE,cox.ties="breslow",lambda.min.ratio=0.01,control=list(maxit=1000000))
    list(fit=f,alpha=a,cv=max(f$cvm,na.rm=TRUE))
  })
  candidates[[which.max(vapply(candidates,function(z)z$cv,numeric(1)))]]
}
outer<-folds(tr$status,5);oof<-rep(NA_real_,nrow(tr));nested<-list()
for(k in 1:5){
  fit<-train_model(X$TCGA[outer!=k,,drop=FALSE],tr$time[outer!=k],tr$status[outer!=k])
  oof[outer==k]<-as.numeric(predict(fit$fit,X$TCGA[outer==k,,drop=FALSE],s="lambda.min",type="link"))
  nested[[k]]<-data.frame(fold=k,n_train=sum(outer!=k),n_test=sum(outer==k),alpha=fit$alpha,lambda=fit$fit$lambda.min,inner_C=fit$cv)
  cat("outer fold",k,"complete\n")
}
write.csv(do.call(rbind,nested),file.path(out,"coad_nested_folds.csv"),row.names=FALSE)
locked <- train_model(X$TCGA,tr$time,tr$status)
saveRDS(list(model=locked,genes=genes,transform="within_sample_fractional_rank",seed=20261115),file.path(out,"coad_locked_model.rds"))
coef<-as.matrix(coef(locked$fit,s="lambda.min"))
write.csv(data.frame(gene=rownames(coef),coefficient=coef[,1]),file.path(out,"coad_model_coefficients.csv"),row.names=FALSE)
scores<-lapply(X,function(x)as.numeric(predict(locked$fit,x,s="lambda.min",type="link")))
scores$TCGA_nested_OOF<-oof
cidx <- function(time,event,score) as.numeric(concordance(Surv(time,event)~score,reverse=TRUE)$concordance)
metric<-list(); risks<-list();boot_n<-500
train_threshold<-median(scores$TCGA)
for(name in names(scores)){
  s<-if(name=="TCGA_nested_OOF")tr else objects[[name]]$surv
  score<-scores[[name]]
  b<-replicate(boot_n,{ix<-sample.int(nrow(s),replace=TRUE);tryCatch(cidx(s$time[ix],s$status[ix],score[ix]),error=function(e)NA_real_)})
  ci<-quantile(b,c(.025,.975),na.rm=TRUE)
  group<-ifelse(score>median(score),"High","Low")
  p<-if(length(unique(group))==2)pchisq(survdiff(Surv(s$time,s$status)~group)$chisq,1,lower.tail=FALSE)else NA_real_
  metric[[name]]<-data.frame(cohort=name,n=nrow(s),events=sum(s$status),C_index=cidx(s$time,s$status,score),CI_lower=ci[1],CI_upper=ci[2],median_split_logrank_p=p,role=if(name=="TCGA")"apparent_training" else if(name=="TCGA_nested_OOF")"nested_internal_validation" else "external_no_model_selection")
  risks[[name]]<-data.frame(cohort=name,sample=s$sample,time_months=s$time,event=s$status,risk=score,group_cohort_median=group,group_training_threshold=ifelse(score>train_threshold,"High","Low"))
  png(file.path(out,paste0("coad_KM_",name,".png")),width=1100,height=850,res=130)
  if(length(unique(group))==2){
    sf<-survfit(Surv(s$time,s$status)~group)
    plot(sf,col=c("#C33D38","#2C6F9E"),lwd=2,xlab="Time (months; inherited clinical metadata)",ylab="Overall survival",mark.time=TRUE,main=paste(name,"-",metric[[name]]$role))
    legend("topright",legend=levels(factor(group)),col=c("#C33D38","#2C6F9E"),lwd=2,bty="n")
    mtext(sprintf("C=%.3f; exploratory cohort-median split p=%.3g",metric[[name]]$C_index,p),side=3,line=.2)
  }else{plot.new();text(.5,.5,"Constant risk; no estimable risk-group comparison")}
  dev.off()
}
metrics<-do.call(rbind,metric);rownames(metrics)<-NULL
write.csv(metrics,file.path(out,"coad_validation_metrics.csv"),row.names=FALSE)
write.csv(do.call(rbind,risks),file.path(out,"coad_riskscores.csv"),row.names=FALSE)
writeLines(c("Selected using TCGA only (5-fold inner CV; alpha 0,0.5,1)",paste("Final alpha",locked$alpha),paste("Final lambda",locked$fit$lambda.min),paste("Shared prespecified genes",length(genes)),"Internal performance: stratified 5-fold nested CV, including hyperparameter selection.","No pre-CV univariate screening. Expression: within-sample fractional rank across shared candidate genes.","External cohort outcomes never used for model selection, feature selection, or score orientation.","95% CIs: 500 patient bootstraps of fixed predictions; nested-OOF interval does not capture refit variability.","Cohort-median KM is exploratory and does not validate a deployable fixed cutoff.","Time units inherited from legacy objects; source metadata provenance is separately audited.","This COAD signature is NOT a breast-brain-metastasis prognostic model."),file.path(out,"coad_analysis_notes.txt"))
capture.output(sessionInfo(),file=file.path(out,"R_sessionInfo.txt"))
capture.output(warnings(),file=file.path(out,"R_warnings.txt"))
print(metrics)
