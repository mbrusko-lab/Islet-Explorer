#!/usr/bin/env Rscript
options(warn=1)
suppressPackageStartupMessages(library(jsonlite))
base='output/remaining_hypotheses_20261105/h2_h4';src='output/app_hypotheses_20261104/h1_h4/data'
out=file.path(base,'statistics');audit=file.path(base,'audit');groups=c('ND','Aab+','T1D')
write=function(d,n,where=out)write.csv(d,file.path(where,paste0(n,'.csv')),row.names=FALSE,na='')
meta=function(d,h,v,cl,e,label,fam) cbind(data.frame(hypothesis=h,variant=v,object_class=cl,endpoint=e,endpoint_label=label,family=fam),d)
valrows=list();coeff=list();scales=list();excluded=list();testrows=list();cond=list()
append_values=function(d,h,v,cl,e,label,fam){valrows[[length(valrows)+1]]<<-meta(d,h,v,cl,e,label,fam)}
model=function(d,h,v,cl,x,y,controls){
 d=d[complete.cases(d[,c(x,y,controls)]),];ys=sd(d[[y]]);ym=mean(d[[y]])
 scales[[length(scales)+1]]<<-data.frame(hypothesis=h,variant=v,object_class=cl,response=y,response_mean=ym,response_sd=ys)
 rr=list()
 for(id in unique(d$case_id)){
  a=d[d$case_id==id,];n=nrow(a);vv=controls[vapply(controls,function(z)sd(a[[z]])>1e-12,logical(1))]
  xx=if(sd(a[[x]])>1e-12)as.numeric(scale(a[[x]]))else rep(0,n)
  X=cbind(1,xx);if(length(vv))for(control in vv)X=cbind(X,as.numeric(scale(a[[control]])))
  rank=qr(X)$rank;ok=is.finite(ys)&&ys>0&&sd(a[[x]])>1e-12&&rank==ncol(X)&&n>rank
  formula=paste(y,'~',paste(c(x,vv),collapse=' + '))
  if(!ok){excluded[[length(excluded)+1]]<<-data.frame(hypothesis=h,variant=v,object_class=cl,case_id=id,n_objects=n,rank=rank,parameters=ncol(X),reason='Insufficient independent information for specified coefficient');next}
  yy=(a[[y]]-ym)/ys;b=solve(crossprod(X),crossprod(X,yy));res=yy-as.numeric(X%*%b);df=n-rank
  se=sqrt(diag(solve(crossprod(X)))*sum(res^2)/df)[2];ci=b[2]+c(-1,1)*qt(.975,df)*se
  fit=lm.fit(X,yy);stopifnot(abs(fit$coefficients[2]-b[2])<1e-8)
  r=data.frame(case_id=id,donor_status=as.character(a$donor_status[1]),n_objects=n,value=b[2],estimate=b[2],SE=se,lower=ci[1],upper=ci[2],df=df,formula=formula)
  coeff[[length(coeff)+1]]<<-cbind(data.frame(hypothesis=h,variant=v,object_class=cl),r)
  rr[[length(rr)+1]]=r[,c('case_id','donor_status','n_objects','value')]
 }
 if(length(rr))append_values(do.call(rbind,rr),h,v,cl,'slope','Conditional regression coefficient (standardized)',if(v=='primary')'primary'else'sensitivity')
}
donor_means=function(d,h,cl,columns,labels){for(k in seq_along(columns)){
 c=columns[k];a=d[is.finite(d[[c]]),];v=aggregate(a[[c]],a[c('case_id','donor_status')],mean);names(v)[3]='value';n=aggregate(a[[c]],a[c('case_id','donor_status')],length);v$n_objects=n$x
 append_values(v,h,'primary',cl,c,labels[k],'measurements')
}}
h2=read.csv(file.path(src,'h2_analysis_objects.csv'),colClasses=c(case_id='character'))
h3=read.csv(file.path(src,'h3_analysis_objects.csv'),colClasses=c(case_id='character'))
h4=read.csv(file.path(src,'h4_analysis_objects.csv'),colClasses=c(case_id='character'))
for(cl in c('Islet','EndocrineCluster')){
 d=h2[h2$object_class==cl,]
 for(w in c(2,5))for(y in c('core_density','log_density'))model(d,'H2',if(w==2&&y=='core_density')'primary'else paste0('band',w,'_',y),cl,paste0('coliv_coverage_',w,'um'),y,'peri_density_log')
 donor_means(d,'H2',cl,c('coliv_coverage_2um','immune_density_core_mm2','immune_density_peri_mm2','immune_density_field20_100_mm2'),c('Collagen IV boundary coverage','Core immune cells/mm²','Peri immune cells/mm²','Surrounding immune cells/mm²'))
 for(v in c('primary','CK19','all_exocrine')){
  a=h4[h4$object_class==cl&h4$variant==v,];a$log_positive_pool=log1p(a$positive_pool_density_mm2);a$log_immune=log1p(a$immune_density_mm2)
  model(a,'H4',v,cl,'myeloid_fraction','beta_density_mm2',c('log_positive_pool','log_immune'))
  if(v=='primary')donor_means(a,'H4',cl,c('myeloid_fraction','beta_density_mm2','positive_pool_density_mm2','immune_density_mm2','n_macrophage_positive','n_epithelial_positive'),c('LGALS3+ macrophage share','Core β cells/mm²','LGALS3+ source cells/mm²','Nearby immune cells/mm²','LGALS3+ macrophage count','LGALS3+ epithelial count'))
 }
 for(w in c(10,5,20)){
  a=h3[h3$object_class==cl&h3$width_um==w,];a$objects=1
  a=aggregate(a[c('n_near','n_reference','near_area_um2','reference_area_um2','objects')],a[c('case_id','donor_status')],sum)
  a$near_density_mm2=a$n_near*1e6/a$near_area_um2;a$reference_density_mm2=a$n_reference*1e6/a$reference_area_um2;a$difference_density_mm2=a$near_density_mm2-a$reference_density_mm2
  a$width_um=w;a$object_class=cl
  write(a,paste0('h3_',cl,'_width',w,'_compartments'),file.path(base,'data'))
  v=data.frame(case_id=a$case_id,donor_status=a$donor_status,n_objects=a$objects,value=a$difference_density_mm2)
  append_values(v,'H3',if(w==10)'primary'else paste0('width',w),cl,'difference','Vessel-near minus reference immune cells/mm²',if(w==10)'primary'else'sensitivity')
 }
}
lymphatic_path=file.path(base,'data','h3_lymphatic_objects.csv')
if(file.exists(lymphatic_path)){
 lymph=read.csv(lymphatic_path,colClasses=c(case_id='character'))
 for(cl in c('Islet','EndocrineCluster')){
  a=lymph[lymph$object_class==cl,]
  model(a,'H3','lymphatic_distance',cl,'log_lymphatic_distance','immune_density_peri_mm2','peri_capillary_area_fraction')
  valrows[[length(valrows)]]$family='lymphatic_alternative'
  before=length(valrows)
  donor_means(a,'H3',cl,c('lymphatic_boundary_distance_um','peri_capillary_area_fraction','immune_density_peri_mm2'),c('Boundary to lymphatic distance (µm)','Peri capillary area fraction','Peri immune cells/mm²'))
  for(k in seq.int(before+1,length(valrows))){valrows[[k]]$variant='lymphatic_distance';valrows[[k]]$family='lymphatic_measurements'}
 }
}
values=do.call(rbind,valrows);coefficients=do.call(rbind,coeff);write(coefficients,'donor_coefficients');write(do.call(rbind,scales),'response_scaling');if(length(excluded))write(do.call(rbind,excluded),'unestimated_donors',audit)
keycols=c('hypothesis','variant','object_class','endpoint','endpoint_label','family')
keys=unique(values[keycols]);failure=list()
for(i in seq_len(nrow(keys))){
 k=keys[i,];d=values[Reduce(`&`,lapply(keycols,function(x)values[[x]]==k[[x]])),];b=lapply(groups,function(g)d$value[d$donor_status==g]);names(b)=groups
 base_row=function(test,comparison,g1='',g2='',n1=NA,n2=NA) data.frame(test=test,comparison=comparison,group_1=g1,group_2=g2,n_1=n1,n_2=n2,n_donors=if(g1=='')nrow(d)else n1+n2,statistic=NA,df=NA,df_num=NA,df_den=NA,estimate=NA,lower=NA,upper=NA,p_value=NA)
 capture=function(expr) tryCatch(suppressWarnings(expr),error=function(e)NULL)
 for(tt in c('Welch ANOVA','Kruskal-Wallis')){
  row=base_row(tt,'ND vs Aab+ vs T1D');ok=all(lengths(b)>=2)&&sd(d$value)>0
  if(tt=='Welch ANOVA')ok=ok&&all(vapply(b,var,numeric(1))>0)
  r=if(ok)capture(if(tt=='Welch ANOVA')oneway.test(value~donor_status,d,var.equal=FALSE)else kruskal.test(value~donor_status,d))else NULL
  if(!is.null(r)&&is.finite(r$p.value)){row$statistic=unname(r$statistic);row$p_value=r$p.value;if(tt=='Welch ANOVA'){row$df_num=r$parameter[1];row$df_den=r$parameter[2]}else row$df=unname(r$parameter);testrows[[length(testrows)+1]]=cbind(k,row)}
 }
 for(tt in c('Welch t-test','Wilcoxon rank-sum'))for(pair in combn(groups,2,simplify=FALSE)){
  x=b[[pair[1]]];y=b[[pair[2]]];row=base_row(tt,paste(pair,collapse=' vs '),pair[1],pair[2],length(x),length(y))
  r=if(length(x)>=2&&length(y)>=2&&sd(c(x,y))>0)capture(if(tt=='Welch t-test')t.test(x,y,var.equal=FALSE)else wilcox.test(x,y,exact=anyDuplicated(c(x,y))==0,correct=TRUE))else NULL
  if(!is.null(r)&&is.finite(r$p.value)){row$statistic=unname(r$statistic);row$p_value=r$p.value;row$estimate=mean(x)-mean(y);if(tt=='Welch t-test'){row$df=unname(r$parameter);row$lower=r$conf.int[1];row$upper=r$conf.int[2]};testrows[[length(testrows)+1]]=cbind(k,row)}
 }
 if(k$endpoint %in% c('slope','difference'))for(g in c(groups,'All donors')){
  x=if(g=='All donors')d$value else b[[g]];tt=if(k$hypothesis=='H3'&&k$endpoint=='difference')'Paired t-test'else'One-sample t-test'
  r=if(length(x)>=2&&sd(x)>0)capture(t.test(x))else NULL
  if(!is.null(r)&&is.finite(r$p.value))cond[[length(cond)+1]]=cbind(k,data.frame(donor_status=g,test=tt,n_donors=length(x),estimate=mean(x),SE=sd(x)/sqrt(length(x)),lower=r$conf.int[1],upper=r$conf.int[2],statistic=unname(r$statistic),df=unname(r$parameter),p_value=r$p.value))
  if(k$hypothesis=='H3'&&k$endpoint=='difference'){
   r=if(length(x)>=2&&any(x!=0))capture(wilcox.test(x,mu=0,exact=all(x!=0)&&anyDuplicated(abs(x))==0,correct=FALSE))else NULL
   if(!is.null(r)&&is.finite(r$p.value))cond[[length(cond)+1]]=cbind(k,data.frame(donor_status=g,test='Paired Wilcoxon signed-rank',n_donors=length(x),estimate=mean(x),SE=sd(x)/sqrt(length(x)),lower=NA,upper=NA,statistic=unname(r$statistic),df=NA,p_value=r$p.value))
  }
 }
}
tests=do.call(rbind,testrows);tests$p_BH=NA_real_;tests$planned_family_tests=NA_integer_
for(h in unique(tests$hypothesis))for(cl in unique(tests$object_class))for(fam in unique(tests$family))for(tt in unique(tests$test)){
 ix=which(tests$hypothesis==h&tests$object_class==cl&tests$family==fam&tests$test==tt);if(!length(ix))next
 endpoints=keys[keys$hypothesis==h&keys$object_class==cl&keys$family==fam,];m=nrow(endpoints)*if(tt %in% c('Welch t-test','Wilcoxon rank-sum'))3 else 1
 tests$p_BH[ix]=p.adjust(tests$p_value[ix],'BH',n=m);tests$planned_family_tests[ix]=m
}
conditional=do.call(rbind,cond);conditional$p_BH=NA_real_
for(h in unique(conditional$hypothesis))for(cl in unique(conditional$object_class))for(fam in unique(conditional$family))for(tt in unique(conditional$test)){
 ix=which(conditional$hypothesis==h&conditional$object_class==cl&conditional$family==fam&conditional$test==tt);if(!length(ix))next
 m=nrow(unique(conditional[ix,c('variant','endpoint')]))*4;conditional$p_BH[ix]=p.adjust(conditional$p_value[ix],'BH',n=m)
}
# Public values and comparisons only involve disease pairs that can be calculated.
pairs=tests[tests$test=='Welch t-test',];plotgroups=unique(rbind(pairs[c('hypothesis','variant','object_class','endpoint','group_1')],setNames(pairs[c('hypothesis','variant','object_class','endpoint','group_2')],c('hypothesis','variant','object_class','endpoint','group_1'))));names(plotgroups)[5]='donor_status'
public=merge(values,plotgroups,by=c('hypothesis','variant','object_class','endpoint','donor_status'))
summary=do.call(rbind,lapply(split(public,interaction(public$hypothesis,public$variant,public$object_class,public$endpoint,public$donor_status,drop=TRUE)),function(d){x=d$value;n=length(x);se=sd(x)/sqrt(n);m=mean(x);cbind(d[1,c(keycols,'donor_status')],data.frame(n_donors=n,n_objects=sum(d$n_objects),mean=m,SE=se,lower=m-qt(.975,n-1)*se,upper=m+qt(.975,n-1)*se))}))
write(tests,'comparisons');write(pairs,'plot_comparisons');write(plotgroups,'plot_groups');write(public,'donor_values');write(summary,'group_means');write(conditional,'conditional_associations');write(values,'all_donor_values',audit)
stopifnot(all(is.finite(tests$p_value)),all(is.finite(tests$p_BH)),all(public$donor_status%in%groups),!anyDuplicated(paste(coefficients$hypothesis,coefficients$variant,coefficients$object_class,coefficients$case_id)))
write_json(list(status='passed',donor_coefficients=nrow(coefficients),calculated_comparisons=nrow(tests),plotted_donor_values=nrow(public),within_disease_or_global_tests=nrow(conditional),prism_exports=0),file.path(out,'validation.json'),pretty=TRUE,auto_unbox=TRUE)
print(table(coefficients$hypothesis,coefficients$object_class));cat(nrow(tests),'calculated tests\n')
