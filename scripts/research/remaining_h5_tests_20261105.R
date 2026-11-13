args<-commandArgs(trailingOnly=TRUE);out<-args[[1]]
d<-read.csv(file.path(out,'data/donor_values.csv'),colClasses=c(case_id='character'))
groups<-c('ND','Aab+','T1D');all<-list();failed<-list()
for(cl in unique(d$object_class))for(ep in unique(d$endpoint)){
 z<-d[d$object_class==cl&d$endpoint==ep,];xs<-lapply(groups,function(g)z$value[z$donor_status==g]);names(xs)<-groups
 fam<-z$family[1]
 record<-function(test,comparison,x,y=NULL,g1='',g2=''){
  row<-data.frame(hypothesis='H5',object_class=cl,endpoint=ep,family=fam,test=test,comparison=comparison,
    group_1=g1,group_2=g2,n_1=if(is.null(y))NA else length(x),n_2=if(is.null(y))NA else length(y),
    n_donors=if(is.null(y))length(unlist(xs))else length(x)+length(y),statistic=NA_real_,df1=NA_real_,df2=NA_real_,
    mean_difference=NA_real_,lower=NA_real_,upper=NA_real_,p_value=NA_real_)
  result<-tryCatch(suppressWarnings({
   if(is.null(y)){
    if(any(lengths(xs)<2)||sd(unlist(xs))==0)stop('insufficient values or variation')
    if(test=='Welch ANOVA'){
     if(any(vapply(xs,var,numeric(1))<=0))stop('zero within-group variance')
     a<-oneway.test(value~factor(donor_status,levels=groups),data=z,var.equal=FALSE)
    }else a<-kruskal.test(value~factor(donor_status,levels=groups),data=z)
   }else{
    if(length(x)<2||length(y)<2||sd(c(x,y))==0)stop('insufficient values or variation')
    a<-if(test=='Welch t-test')t.test(x,y)else wilcox.test(x,y,exact=anyDuplicated(c(x,y))==0,correct=TRUE)
   }
   a
  }),error=function(e)NULL)
  if(is.null(result)||!is.finite(result$p.value)){failed[[length(failed)+1]]<<-row;return()}
  row$statistic<-unname(result$statistic);row$p_value<-result$p.value
  if(length(result$parameter)>0)row$df1<-unname(result$parameter[1])
  if(length(result$parameter)>1)row$df2<-unname(result$parameter[2])
  if(!is.null(y))row$mean_difference<-mean(x)-mean(y)
  if(test=='Welch t-test'){row$lower<-result$conf.int[1];row$upper<-result$conf.int[2]}
  all[[length(all)+1]]<<-row
 }
 for(test in c('Welch ANOVA','Kruskal-Wallis'))record(test,'ND vs Aab+ vs T1D',unlist(xs))
 for(pair in combn(groups,2,simplify=FALSE))for(test in c('Welch t-test','Wilcoxon rank-sum'))record(test,paste(pair,collapse=' vs '),xs[[pair[1]]],xs[[pair[2]]],pair[1],pair[2])
}
t<-do.call(rbind,all);t$p_bh_family<-NA_real_;t$planned_family_size<-NA_integer_
for(cl in unique(t$object_class))for(fam in unique(t$family))for(test in unique(t$test)){
 i<-which(t$object_class==cl&t$family==fam&t$test==test)
 planned<-(if(fam=='primary')1 else 17)*(if(test%in%c('Welch t-test','Wilcoxon rank-sum'))3 else 1)
 t$p_bh_family[i]<-p.adjust(t$p_value[i],method='BH',n=planned);t$planned_family_size[i]<-planned
}
write.csv(t,file.path(out,'statistics/calculated_tests.csv'),row.names=FALSE,na='')
write.csv(do.call(rbind,failed),file.path(out,'audit/uncalculated_tests.csv'),row.names=FALSE,na='')
capture.output(sessionInfo(),file=file.path(out,'audit/R_session.txt'))
