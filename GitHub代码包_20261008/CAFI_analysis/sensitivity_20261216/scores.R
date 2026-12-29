# Analyses within the original cohorts. Scores are recalculated without any change to the source data.
dic <- rd("data/dictionary.rds")
av <- as.data.table(dic$measurable_domains)
variants <- list(Original=character(),NoCare="item_care",NoServices=c("item_doctor","item_hospital","item_care","item_institution"),NoMood="item_depression")
rescore <- function(z,rmv){
   m <- as.matrix(z[,setdiff(dic$items,rmv),with=FALSE])
   nums <- av[!domain%in%rmv,.(den=.N),by=.(cohort,wave_index)]
   n_exp <- nums[z,on=.(cohort,wave_index),den]
   nv <- rowSums(!is.na(m))
   stopifnot(all(nv<=n_exp),!anyNA(n_exp))
   score <- ifelse(!is.na(z$CAFI)&nv*10>=n_exp*7,rowSums(m,na.rm=TRUE)/nv,NA_real_)
   if(length(rmv)==0)stopifnot(identical(is.na(score),is.na(z$CAFI)),max(abs(score-z$CAFI),na.rm=TRUE)<1e-12)
   score
}
avtbl <- rbindlist(lapply(names(variants),function(v)av[cohort%in%cohs & !domain%in%variants[[v]],.(items=.N,required=ceiling(.7*.N),variant=v),by=.(cohort,wave_index)]))
