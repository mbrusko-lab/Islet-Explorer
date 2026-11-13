#!/usr/bin/env Rscript
# H1 component and overlap analyses carried from h1_paper_models_20261025.R.
suppressPackageStartupMessages({library(lme4);library(emmeans)})
base='output/app_hypotheses_20261104/h1_h4';out=file.path(base,'statistics');d=read.csv(file.path(base,'data/h1_companion_objects.csv'))
d$case_id=factor(d$case_id);d$donor_status=factor(d$donor_status,levels=c('ND','Aab+','T1D'));d$object_class=factor(d$object_class)
zscale=function(x)if(sd(x)>0)as.numeric(scale(x)) else rep(0,length(x))
fit_component=function(kind,scope){
  z=d
  if(scope=='separate T1D')z=droplevels(z[z$donor_status=='T1D',]);if(kind=='positive_density')z=droplevels(z[z$n_beta_core>0,])
  exclusive=kind=='reciprocal_exclusive';reciprocal=startsWith(kind,'reciprocal');if(exclusive){z$n_immune_nearby=z$n_immune_nearby_exclusive;z=z[z$n_immune_nearby>0,]}
  z$n_model_peri=z$n_immune_nearby-z$n_immune_core;z$log_nearby=log1p(z$n_immune_nearby);z$exposure_z=ave(z$immune_localization_fraction,z$case_id,FUN=zscale);z$beta_log2=log2(1+z$beta_density_mm2/1000);z$present=as.integer(z$n_beta_core>0);z$density_k=z$beta_density_mm2/1000
  control=c('log_area','log_area_ratio','log_nearby','log_field');for(v in control)z[[v]]=as.numeric(scale(z[[v]]))
  term=if(reciprocal)'beta_log2' else 'exposure_z';ex=if(scope=='disease-specific')paste0(term,'*donor_status') else if(scope=='pooled')paste(term,'+donor_status') else term
  response=switch(kind,presence='present',positive_density='density_k',reciprocal_shared='cbind(n_immune_core,n_model_peri)',reciprocal_exclusive='cbind(n_immune_core,n_model_peri)')
  fm=as.formula(paste(response,'~',ex,'+',paste(control,collapse='+'),'+object_class +(1|case_id)',if(reciprocal)'+offset(log(core_area_um2/peri_area_um2))' else ''))
  warnings=character(); fit=tryCatch(withCallingHandlers(glmer(fm,z,family=if(kind=='positive_density')Gamma(link='log') else binomial(),nAGQ=if(kind=='positive_density')9 else 1,control=glmerControl(optimizer='bobyqa',optCtrl=list(maxfun=150000))),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
  diagnostic=data.frame(kind=kind,scope=scope,n_objects=nrow(z),n_donors=nlevels(z$case_id),formula=deparse1(fm),singular=NA,convergence='');if(inherits(fit,'error')){diagnostic$convergence=conditionMessage(fit);return(list(rows=NULL,diagnostics=diagnostic))}
  diagnostic$singular=isSingular(fit);diagnostic$convergence=paste(c(warnings,fit@optinfo$conv$lme4$messages),collapse=' | '); saveRDS(fit,file.path(out,paste0('h1_companion_',kind,'_',gsub(' ','_',scope),'.rds')))
  tr=emtrends(fit,if(scope=='disease-specific')~donor_status else ~1,var=term);est=as.data.frame(summary(tr,infer=c(TRUE,TRUE),adjust='none'))
  g=if(scope=='disease-specific')as.character(est$donor_status) else if(scope=='pooled')'Pooled' else 'T1D'; b=est[[paste0(term,'.trend')]];rows=data.frame(kind=kind,scope=scope,group=g,log_coefficient=b,ratio=exp(b),lower=exp(est$asymp.LCL),upper=exp(est$asymp.UCL),p_value=est$p.value,
    n_objects=vapply(g,function(s)if(s=='Pooled')nrow(z) else sum(z$donor_status==s),integer(1)),n_donors=vapply(g,function(s)if(s=='Pooled')nlevels(z$case_id) else length(unique(z$case_id[z$donor_status==s])),integer(1)))
  list(rows=rows,diagnostics=diagnostic)
}
jobs=expand.grid(kind=c('presence','positive_density','reciprocal_shared','reciprocal_exclusive'),scope=c('pooled','disease-specific','separate T1D'),stringsAsFactors=FALSE)
res=parallel::mclapply(seq_len(nrow(jobs)),function(i)fit_component(jobs$kind[i],jobs$scope[i]),mc.cores=4)
if(any(vapply(res,inherits,logical(1),'try-error')))stop(paste(res[vapply(res,inherits,logical(1),'try-error')]))
write.csv(do.call(rbind,lapply(res,'[[','rows')),file.path(out,'h1_companion_estimates.csv'),row.names=FALSE,na='');write.csv(do.call(rbind,lapply(res,'[[','diagnostics')),file.path(out,'h1_companion_diagnostics.csv'),row.names=FALSE,na='')
