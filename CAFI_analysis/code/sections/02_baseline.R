# ORIGINAL MAIN 534-723: baseline selection, grouping, summary and Table 1.
# Revised in the original order: use designated baseline; preserve missing categories.
suppressPackageStartupMessages(library(dplyr))
REV<-Sys.getenv('CAFI_REVISION_ROOT')
stopifnot(nzchar(REV),file.exists(file.path(normalizePath(REV), 'code/data_helpers.R')))
setwd(REV)
source(file.path(REV,'code/helpers/assert_final_data.R'))
cafi_assert_final_data(REV)
baseline_data<-readRDS('data/baseline.rds')
stopifnot(!anyDuplicated(baseline_data$id),all(baseline_data$wave_index==1),
          all(baseline_data$age>=50),all(baseline_data$status==1))
baseline_data<-baseline_data %>% dplyr::mutate(
  age_group=dplyr::case_when(age<65~'50-64',age>=65~'65+'),
  gender_label=sex,
  education_label=dplyr::case_when(education==0~'Lower (cohort definition)',education==1~'Higher (cohort definition)'),
  marital_label=dplyr::case_when(married==1~'Married/partnered',married==0~'Unmarried/others'),
  smoke_label=dplyr::case_when(smoking==1~'Yes',smoking==0~'No'),
  drink_label=dplyr::case_when(drinking==1~'Yes',drinking==0~'No'))
cohort_order<-c('CHARLS','HRS','SHARE','KLoSA','ELSA')
meansd<-function(x,digits=2) if(!any(!is.na(x)))'Unavailable' else
  sprintf(paste0('%.',digits,'f (%.',digits,'f)'),mean(x,na.rm=TRUE),sd(x,na.rm=TRUE))
countpct<-function(x,value) {
  denominator<-sum(!is.na(x));n<-sum(x==value,na.rm=TRUE)
  if(!denominator)'0 (not observed)' else sprintf('%d (%.1f%%)',n,100*n/denominator)
}
missingn<-function(x)as.character(sum(is.na(x)))
row_labels<-c('N','Age, mean (SD)','  50-64, n (%)','  65+, n (%)',
 'Sex, n (%)','  Male','  Female','  Missing sex, n',
 'Education, n (%)','  Lower (cohort definition)','  Higher (cohort definition)','  Missing education, n',
 'Marital status, n (%)','  Married/partnered','  Unmarried/others','  Missing marital status, n',
 'Current smoking, n (%)','  Yes','  No','  Missing smoking, n',
 'Drinking, n (%)','  Yes','  No','  Missing drinking, n',
 'Chronic diseases, mean (SD)','  Missing chronic count, n',
 'CAFI, mean (SD)','Observed CAFI items, mean (SD)')
final_table<-data.frame(Characteristics=row_labels,check.names=FALSE)
for(country in cohort_order) {
  data<-baseline_data[baseline_data$cohort==country,,drop=FALSE]
  final_table[[country]]<-c(as.character(nrow(data)),meansd(data$age),
   countpct(data$age_group,'50-64'),countpct(data$age_group,'65+'),'',
   countpct(data$gender_label,'Male'),countpct(data$gender_label,'Female'),missingn(data$gender_label),'',
   countpct(data$education_label,'Lower (cohort definition)'),countpct(data$education_label,'Higher (cohort definition)'),missingn(data$education_label),'',
   countpct(data$marital_label,'Married/partnered'),countpct(data$marital_label,'Unmarried/others'),missingn(data$marital_label),'',
   countpct(data$smoke_label,'Yes'),countpct(data$smoke_label,'No'),missingn(data$smoke_label),'',
   countpct(data$drink_label,'Yes'),countpct(data$drink_label,'No'),missingn(data$drink_label),
   meansd(data$chronic_count),missingn(data$chronic_count),meansd(data$CAFI,3),meansd(data$n_items))
}
write.csv(final_table[,c('Characteristics',cohort_order[1:4])],
 'results/tables/Table1_Baseline_Characteristics.csv',row.names=FALSE,na='')
write.csv(final_table[,c('Characteristics','ELSA')],
 'results/tables/TableS_ELSA_Descriptive.csv',row.names=FALSE,na='')
write.csv(final_table,'results/tables/baseline_characteristics_all_cohorts.csv',row.names=FALSE,na='')
baseline_table<-baseline_data %>% dplyr::group_by(cohort) %>% dplyr::summarise(
 N=dplyr::n(),age_mean=mean(age),age_sd=sd(age),CAFI_mean=mean(CAFI),CAFI_sd=sd(CAFI),
 primary_known=sum(!is.na(target_lastwave)),primary_deaths=sum(target_lastwave==1,na.rm=TRUE),
 primary_living=sum(target_lastwave==0,na.rm=TRUE),primary_unknown=sum(is.na(target_lastwave)),
 nextwave_known=sum(!is.na(target_nextwave)),nextwave_deaths=sum(target_nextwave==1,na.rm=TRUE),
 nextwave_living=sum(target_nextwave==0,na.rm=TRUE),nextwave_unknown=sum(is.na(target_nextwave)),.groups='drop')
write.csv(baseline_table,'results/tables/baseline_endpoint_counts.csv',row.names=FALSE)
stopifnot(all(baseline_table$primary_known+baseline_table$primary_unknown==baseline_table$N),
 all(baseline_table$primary_deaths+baseline_table$primary_living==baseline_table$primary_known),
 all(baseline_table$nextwave_known+baseline_table$nextwave_unknown==baseline_table$N))
md<-c('# 基线表说明','',
 'Table 1保留原四队列基线特征表的结构，采用指定基线纳入人群。ELSA单列描述性附表，不属于死亡验证样本。',
 '分类百分比以该变量非缺失者为分母；缺失人数另列。慢病计数仅在原8项慢病均有观察值时计算。',
 '教育保留原队列二分类编码；HRS的GED（raeduc=2）归入原低组，因此不把所有队列低组统一称为低于高中。',
 '年龄和CAFI等连续变量表示均值（标准差）。原教育和生活方式协变量定义在清洗说明中列出，不能将不同问法视为完全测量等价。',
 '死亡模型和三轮landmark模型的分析人数另见对应流程与结果表，不以整张Table 1人数代替。')
writeLines(md,'docs/Table1说明.md',useBytes=TRUE)
writeLines('PASS: baseline Table 1 uses only fixed baseline; endpoint totals reconcile.',
 'verification/baseline_table_checks.txt')
cat('Original Table 1 section revised and recalculated.\n')
# 同阶段导出原Table 1的Word格式与原Figure 1修订图。
artifact_python<-Sys.getenv('CAFI_ARTIFACT_PYTHON',
 Sys.which('python3'))
if(!file.exists(artifact_python))stop('Set CAFI_ARTIFACT_PYTHON to Python with python-docx')
plot_python<-Sys.getenv('CAFI_PLOT_PYTHON',Sys.which('python3'))
if(!file.exists(plot_python))stop('Set CAFI_PLOT_PYTHON to Python with matplotlib')
for(builder in c('build_baseline_docx.py','Figure1_Flowchart.py')) {
  python<-if(builder=='build_baseline_docx.py')artifact_python else plot_python
  result<-system2(python,shQuote(file.path(REV,'code',builder)))
  if(result!=0)stop('Baseline artifact export failed: ',builder)
}
cafi_assert_final_data(REV)
