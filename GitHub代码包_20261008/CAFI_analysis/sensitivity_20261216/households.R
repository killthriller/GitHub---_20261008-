suppressPackageStartupMessages({library(haven);library(data.table)})
args <- commandArgs(TRUE)
root <- base
original <- raw_base
bm <- as.data.table(readRDS(file.path(root,"results/prediction/target_lastwave/participant_split_manifest.rds")))[scenario=="internal"]
lm <- fread(file.path(root,"results/trajectory/landmark_prediction_partitions.csv"),showProgress=FALSE)
bl <- as.data.table(readRDS(file.path(root,"data/baseline.rds")))
get_data <- function(co, file, idc, sp, extra=NULL) {
  hid <- switch(co,CHARLS="householdID_w1",HRS="h11hhidc",SHARE="hhid4",KLoSA="hh4hhidc")
  v <- c(idc,sp,hid,extra,if(co=="CHARLS")"ID_w1")
  z <- as.data.table(read_dta(file.path(original,file),col_select=tidyselect::all_of(v)))
  sid <- as.character(z[[sp]])
  keys <- paste0(co,":",as.character(z[[idc]]))
  stopifnot(!anyDuplicated(keys),all(bm[cohort==co]$id%in%keys),all(lm[cohort==co]$id%in%keys))
  # CHARLS wave 1 uses the older 11-character identifier; the analysis uses the 12-character ID.
  local_id <- if(co=="CHARLS") as.character(z[["ID_w1"]]) else as.character(z[[idc]])
  valid <- !is.na(local_id)&nzchar(local_id)
  stopifnot(!anyDuplicated(local_id[valid]))
  idx <- match(sid,local_id)
  spouses <- keys[idx]
  reciprocal <- valid & !is.na(sid) & nzchar(sid) & !is.na(idx) & (sid[idx]==local_id) & spouses!=keys
  reciprocal[is.na(reciprocal)] <- FALSE
  if(co=="SHARE"){
    # Confirm the stored baseline care indicator is the joint variable. Compare available codes only.
    sel <- bl[cohort=="SHARE"]
    vv <- as.numeric(z[["h4rcaany"]])[match(sel$id,keys)]
    stopifnot(identical(is.na(vv),is.na(sel$item_care)),all(vv==sel$item_care,na.rm=TRUE))
    cat("SHARE H4RCAANY at baseline. Non-missing, yes, total:",sum(!is.na(vv)),sum(vv==1,na.rm=TRUE),length(vv),"\n")
  }
  h <- as.character(z[[hid]])
  hh <- ifelse(is.na(h)|!nzchar(trimws(h)),NA_character_,paste0(co,"_",h))
  data.table(id=keys,spouse=ifelse(reciprocal,spouses,NA_character_),house=hh)
}
pairs <- rbind(
    get_data("CHARLS","Harmonized_CHARLS_D/H_CHARLS_D_Data.dta","ID","s1id"),
    get_data("HRS","randhrs1992_2020v2_archive_STATA/randhrs1992_2020v2.dta","hhidpn","s11hhidpn"),
    get_data("SHARE","Harmonized SHARE/H_SHARE_f2.dta","mergeid","s4mergeid","h4rcaany"),
    get_data("KLoSA","H_KLoSA/H_KLoSA_e2.dta","pid","s4pid"))
hh <- function(ids) {
 keys <- pairs$house[match(ids,pairs$id)]
 stopifnot(!anyNA(keys))
 keys
}
