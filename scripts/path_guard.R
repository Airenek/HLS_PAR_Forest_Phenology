
.assert_local <- function(path) {
 if(!is.character(path)||!length(path))return(invisible(TRUE))
 for(f in path) {
  if(!nzchar(f))next
  if(grepl("^https?://",f))stop("External data access blocked: ",f)
  p<-normalizePath(f,winslash="/",mustWork=FALSE)
  p<-gsub("\\\\","/",p)
  root<-gsub("\\\\","/",normalizePath(getwd(),winslash="/"))
  if(!startsWith(tolower(paste0(p,"/")),tolower(paste0(root,"/"))))stop("Data path outside standalone branch: ",p)
  cat(p,"\n",file="logs/data_access.log",append=TRUE)
 }
 invisible(TRUE)
}
for(w in c("package:data.table","namespace:data.table")){
 env<-if(startsWith(w,"namespace:"))asNamespace("data.table")else as.environment(w)
 trace("fread",tracer=quote(.assert_local(if(!is.null(file))file else input)),where=env,print=FALSE)
}
for(w in c("package:readr","namespace:readr")){
 env<-if(startsWith(w,"namespace:"))asNamespace("readr")else as.environment(w)
 trace("read_csv",tracer=quote(.assert_local(file)),where=env,print=FALSE)
}
stopifnot(inherits(try(.assert_local("../external_path_guard_probe.csv"),silent=TRUE),"try-error"))
cat("DATA PATH GUARD ACTIVE; outside-branch rejection verified\n")
