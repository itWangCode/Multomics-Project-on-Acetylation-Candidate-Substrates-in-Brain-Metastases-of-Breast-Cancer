started<-proc.time()["elapsed"]
args<-commandArgs(trailingOnly=FALSE)
script<-sub("^--file=","",args[grepl("^--file=",args)])
root<-normalizePath(file.path(dirname(script),"..",".."),winslash="/",mustWork=TRUE)
source(file.path(root,"code/legacy/00_common.R"))
elapsed<-proc.time()["elapsed"]-started
cat("Common sourced in",elapsed,"seconds\n")
stopifnot(!isNamespaceLoaded("data.table"),length(ENZYMES)==33)
result<-tryCatch({fread(text="a\n1");"unexpected success"},error=function(e)conditionMessage(e))
cat("First data.table use:",result,"\n")
stopifnot(grepl("Known native-load incompatibility",result,fixed=TRUE))
stopifnot(!isNamespaceLoaded("data.table"))
cat("PASS: common imports no data.table; incompatible binary rejected before dyn.load\n")
