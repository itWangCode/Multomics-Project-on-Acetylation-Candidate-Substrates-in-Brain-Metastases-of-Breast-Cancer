argv<-commandArgs(FALSE);file<-sub("^--file=","",argv[grepl("^--file=",argv)])
root<-normalizePath(file.path(dirname(file),"..",".."),winslash="/")
if(nzchar(Sys.getenv("BCMC_PROJECT_ROOT")))root<-normalizePath(Sys.getenv("BCMC_PROJECT_ROOT"),winslash="/")
.libPaths(c(file.path(root,"environment","R-library"),.libPaths()))
library(qs2)
dat<-file.path(root,"data","bulk","coad")
out<-file.path(root,"results","coad","validation");dir.create(out,recursive=TRUE,showWarnings=FALSE)
rows<-list();details<-list()
for(cn in c("TCGA","GSE29621","GSE17536")){
 o<-qs_read(file.path(dat,"processed",paste0("coad_",cn,".qs2")))
 s<-o$surv;e<-o$expr
 title<-s$sample; unit_source<-"Unverified cache: original OS.txt absent; legacy code divides days by 30.4375"
 time_agree<-event_agree<-NA;unknown_dfs<-NA_integer_
 if(cn!="TCGA"){
   path<-file.path(dat,"raw",cn,paste0(cn,"_series_matrix.txt.gz"))
   con<-gzfile(path);lines<-readLines(con,warn=FALSE);close(con)
   getrow<-function(prefix)gsub('"','',strsplit(grep(paste0("^",prefix),lines,value=TRUE)[1],"\t")[[1]][-1])
   sample<-getrow("!Sample_geo_accession\\t")
   title<-getrow("!Sample_title\\t")
   chars<-grep("^!Sample_characteristics_ch1\\t",lines,value=TRUE)
   getvalue<-function(key){v<-gsub('"','',strsplit(grep(key,chars,value=TRUE,ignore.case=TRUE)[1],"\t")[[1]][-1]);sub("^[^:]+:[ ]*","",v)}
   rawtime<-as.numeric(getvalue(if(cn=="GSE29621")"overall survival"else"overall survival follow-up time"))
   event<-tolower(getvalue(if(cn=="GSE29621")"os event"else"overall_event"))
   rawevent<-ifelse(event %in% c("dead","death"),1L,ifelse(event %in% c("alive","no death"),0L,NA_integer_))
   ix<-match(s$sample,sample)
   time_agree<-all(abs(rawtime[ix]-s$time)<1e-7)
   event_agree<-all(rawevent[ix]==s$status)
   title<-title[ix]
   unit_source<-"Legacy script/paper preprocessing says months; local series metadata does not explicitly label units; no conversion applied"
   if(cn=="GSE17536")unknown_dfs<-sum(is.na(suppressWarnings(as.numeric(getvalue("dfs_time"))))|tolower(getvalue("dfs_event"))=="na")
   details[[cn]]<-data.frame(cohort=cn,sample=s$sample,patient_title=title,cached_time=s$time,raw_time=rawtime[ix],cached_status=s$status,raw_status=rawevent[ix])
 }
 patient<-if(cn=="TCGA")substr(s$sample,1,12)else title
 rows[[cn]]<-data.frame(cohort=cn,cached_expression_samples=ncol(e),cached_survival_rows=nrow(s),genes=nrow(e),events=sum(s$status),unique_sample_ids=length(unique(s$sample)),unique_patient_or_titles=length(unique(patient)),duplicate_patient_or_titles=sum(duplicated(patient)),primary_tumor_code_01=if(cn=="TCGA")sum(substr(s$sample,14,15)=="01")else NA_integer_,columns_match_survival_order=identical(colnames(e),s$sample),finite_expression=all(is.finite(e)),missing_survival=sum(!is.finite(s$time)|!s$status%in%c(0,1)),expression_min=min(e),expression_max=max(e),raw_OS_time_matches=time_agree,raw_OS_event_matches=event_agree,unknown_raw_DFS=unknown_dfs,time_unit_provenance=unit_source)
}
write.csv(do.call(rbind,rows),file.path(out,"cohort_integrity.csv"),row.names=FALSE)
write.csv(do.call(rbind,details),file.path(out,"GEO_survival_source_concordance.csv"),row.names=FALSE)
capture.output(str(qs_read(file.path(dat,"processed","coad_TCGA.qs2")),max.level=2),file=file.path(out,"TCGA_object_structure.txt"))
print(do.call(rbind,rows))
