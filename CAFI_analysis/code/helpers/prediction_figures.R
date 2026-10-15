# 原ROC、PR和校准图章节，输出集中在新版目录。
cp_save_plot <- function(p, dir, name, w = 11, h = 7) {
  ggplot2::ggsave(file.path(dir,paste0(name,".png")),p,width=w,height=h,dpi=300,bg="white")
  ggplot2::ggsave(file.path(dir,paste0(name,".pdf")),p,width=w,height=h,device=grDevices::pdf,bg="white")
}
cp_plot_prediction <- function(probs, perf, comparisons, figdir, endpoint) {
  theme<-ggplot2::theme_bw(base_size=11)+ggplot2::theme(legend.position="bottom",panel.grid.minor=ggplot2::element_blank(),strip.text=ggplot2::element_text(face="bold"))
  d<-probs[probs$feature_set=="routine_CAFI" & probs$weighting=="unweighted",,drop=FALSE]
  rocdata<-prdata<-caldata<-list()
  for(k in unique(paste(d$scenario,d$algorithm))) {
    a<-d[paste(d$scenario,d$algorithm)==k,,drop=FALSE]
    r<-pROC::roc(a$outcome,a$raw,direction="<",levels=c(0,1),quiet=TRUE)
    kk<-unique(round(seq(1,length(r$sensitivities),length.out=min(600L,length(r$sensitivities)))))
    rocdata[[k]]<-data.frame(scenario=a$scenario[1],algorithm=a$algorithm[1],fpr=1-r$specificities[kk],tpr=r$sensitivities[kk])
    ord<-order(a$raw,decreasing=TRUE); yy<-a$outcome[ord];ss<-a$raw[ord];ends<-which(c(diff(ss)!=0,TRUE));tp<-cumsum(yy)[ends]
    precision<-tp/ends;recall<-tp/sum(yy);kk<-unique(round(seq(1,length(ends),length.out=min(600L,length(ends)))))
    prdata[[k]]<-data.frame(scenario=a$scenario[1],algorithm=a$algorithm[1],recall=c(0,recall[kk]),precision=c(1,precision[kk]))
    for(cal in c("raw","platt","isotonic")) {
      # 预测值分位数分箱；重复分数不按结局拆分。
      pp<-a[[cal]];breaks<-unique(as.numeric(quantile(pp,seq(0,1,.1))))
      bin<-if(length(breaks)>1) cut(pp,breaks,include.lowest=TRUE) else factor(rep("all",length(pp)))
      z<-split(seq_along(pp),bin,drop=TRUE)
      caldata[[paste(k,cal)]]<-do.call(rbind,lapply(z,function(ii)data.frame(scenario=a$scenario[1],algorithm=a$algorithm[1],calibration=cal,n=length(ii),mean_prediction=mean(pp[ii]),observed=mean(a$outcome[ii]))))
    }
  }
  rd<-do.call(rbind,rocdata);pd<-do.call(rbind,prdata);cd<-do.call(rbind,caldata)
  cd$calibration<-factor(cd$calibration,levels=c("raw","platt","isotonic"))
  endpoint_label<-if(endpoint=="target_lastwave") "Baseline to recorded death through wave 4" else "Baseline to recorded death through next wave"
  prevalence<-stats::aggregate(d$outcome,list(scenario=d$scenario),mean);names(prevalence)[2]<-"observed_risk"
  cp_write(cd,file.path(figdir,paste0(endpoint,"_calibration_points.csv")))
  p<-ggplot2::ggplot(rd,ggplot2::aes(fpr,tpr,color=algorithm))+ggplot2::geom_line(linewidth=.65)+ggplot2::geom_abline(slope=1,intercept=0,linetype=2,color="grey65")+ggplot2::facet_wrap(~scenario,ncol=3)+ggplot2::coord_equal()+ggplot2::labs(x="False positive rate",y="True positive rate",color="Model",title=paste("Mortality discrimination:",endpoint_label),subtitle="Routine predictors + original CAFI; unweighted; untouched test participants")+theme
  cp_save_plot(p,figdir,paste0(endpoint,"_ROC"),12,8)
  p<-ggplot2::ggplot(pd,ggplot2::aes(recall,precision,color=algorithm))+ggplot2::geom_hline(data=prevalence,ggplot2::aes(yintercept=observed_risk),color="grey65",linetype=2)+ggplot2::geom_line(linewidth=.65)+ggplot2::facet_wrap(~scenario,ncol=3)+ggplot2::coord_cartesian(xlim=c(0,1),ylim=c(0,1))+ggplot2::labs(x="Recall",y="Precision",color="Model",title=paste("Precision-recall:",endpoint_label),subtitle="Routine predictors + original CAFI; dashed line: test-set event prevalence")+theme
  cp_save_plot(p,figdir,paste0(endpoint,"_PR"),12,8)
  p<-ggplot2::ggplot(cd,ggplot2::aes(mean_prediction,observed,color=algorithm))+ggplot2::geom_abline(slope=1,intercept=0,linetype=2,color="grey65")+ggplot2::geom_line(linewidth=.5)+ggplot2::geom_point(size=1.3)+ggplot2::facet_grid(scenario~calibration)+ggplot2::coord_equal(xlim=c(0,1),ylim=c(0,1))+ggplot2::labs(x="Mean predicted probability",y="Observed mortality proportion",color="Model",title=paste("Calibration:",endpoint_label),subtitle="Platt and isotonic mappings fitted in development calibration participants only")+theme
  cp_save_plot(p,figdir,paste0(endpoint,"_calibration"),11,14)
  if(endpoint=="target_lastwave") {
    z<-comparisons[comparisons$comparison_type=="score_increment" & comparisons$reference_feature=="routine",,drop=FALSE]
    p<-ggplot2::ggplot(z,ggplot2::aes(delta_auc,candidate_algorithm,color=scenario))+ggplot2::geom_vline(xintercept=0,linetype=2,color="grey65")+ggplot2::geom_errorbar(ggplot2::aes(xmin=delta_ci_low,xmax=delta_ci_high),orientation="y",width=.2)+ggplot2::geom_point(size=2)+ggplot2::facet_wrap(~scenario,ncol=3)+ggplot2::labs(x="AUC increment after adding CAFI (95% paired bootstrap CI)",y=NULL,title="Incremental predictive information from original CAFI",color="Scenario")+theme+ggplot2::theme(legend.position="none")
    cp_save_plot(p,figdir,paste0(endpoint,"_CAFI_increment"),12,8)
  }
}
