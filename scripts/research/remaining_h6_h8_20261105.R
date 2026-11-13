#!/usr/bin/env Rscript
options(warn=1)
suppressPackageStartupMessages(library(jsonlite))
src <- 'output/app_hypotheses_20261104/h6_h8'
out <- 'output/remaining_hypotheses_20261105/h6_h8'
for(s in c('statistics','data','audit','figures'))dir.create(file.path(out,s),recursive=TRUE,showWarnings=FALSE)
groups <- c('ND','Aab+','T1D')
classes <- c('Islet','EndocrineCluster')
save <- function(x,n,folder='statistics')write.csv(x,file.path(out,folder,paste0(n,'.csv')),row.names=FALSE,na='')
spec <- list(H6='Separate classes; donor OLS beta density ~ excess adjacency + beta fraction + log1p nearby immune count. Existing 1999 fixed-composition label permutations retained. Alpha and delta excess are separate sensitivities.',
 H7='Separate classes; donor OLS log1p beta density ~ image B3TUBB 20um nerve-vessel proximity + image nerve area fraction + image vessel area fraction + log1p nearby immune density. Include zero-beta objects. Current accepted geometry 20/10/5um and image GAP43 20um are sensitivities.',
 H8='Preserve current donor OLS tile-density model using immune, epithelial and stromal fields, log valid tile area and variable missing marker fraction. Retain all tissue tiles including zero objects. 200um primary;100/400um, identity bounds and alternate size definitions are separate sensitivities.',
 scaling='Response standardized across each physical class/specification; exposure and controls standardized within donor. Constant within-donor controls contribute no conditioning and are omitted, independent of results.',
 comparisons='Donor means/slopes use Welch ANOVA and two-sided Welch t tests, with existing Kruskal-Wallis/Wilcoxon comparators. One-sample donor t tests test conditional mean slopes against zero. Only calculated comparisons enter public results; no significance filtering.',
 added_foundations='H8 six tissue/field denominator endpoints use a separate 6-overall/18-pair family. H6 composition/size matched beta-density differences reuse the current fixed tertile assignments, crossing strata within donor and physical class; separate 2-overall/6-pair/6-within family.',
 multiplicity='H6/H7 primary coefficients:2 class overall tests,6 pairs,6 within-state tests each hypothesis. H6 two component sensitivities:4 overall,12pairs,12within. H7 four sensitivities:8overall,24pairs,24within. H8 each grid/size model:3field overall,9pairs,9within. Donor measurement foundation endpoints:one family per hypothesis,3measures x2classes=6overall18pairs forH6;4measuresx2classes=8overall24pairs forH7. H8 natural-density4endpoints:4overall12pairs.',
 interpretation='No biological branch judgment; no Prism exports; no source pipeline changes.')
write_json(spec,file.path(out,'analysis_specification_before_fit.json'),pretty=TRUE,auto_unbox=TRUE)
allvalues<-list();allaudit<-list();allobjects<-list();specrows<-list()
zscore<-function(x){s<-sd(x);if(is.finite(s)&&s>1e-12)(x-mean(x))/s else rep(0,length(x))}
addvalues<-function(d,hyp,cl,endpoint,label,family,overall_n,pair_n,within_n=0,kind='measurement'){
 d$hypothesis<-hyp;d$object_class<-cl;d$endpoint<-endpoint;d$label<-label;d$family<-family;d$overall_n<-overall_n;d$pair_n<-pair_n;d$within_n<-within_n;d$kind<-kind
 allvalues[[length(allvalues)+1L]]<<-d
}
fitdonors<-function(d,hyp,cl,name,label,response,exposure,controls,family,no,np,nw){
 d<-d[complete.cases(d[,c(response,exposure,controls)]),]
 d$response_z<-zscore(d[[response]])
 records<-list();audit<-list()
 for(id in unique(d$case_id)){
  a<-d[d$case_id==id,];n<-nrow(a);reason<-'';value<-NA_real_;se<-lo<-hi<-NA_real_
  a$exposure_z<-zscore(a[[exposure]])
  vary<-controls[sapply(a[controls],function(x)length(x)>1&&is.finite(sd(x))&&sd(x)>1e-12)]
  for(v in vary)a[[paste0(v,'_z')]]<-zscore(a[[v]])
  predictors<-c('exposure_z',if(length(vary))paste0(vary,'_z')else character(0))
  formula<-reformulate(predictors,'response_z')
  if(n<length(predictors)+2L)reason<-'Too few measurements for this minimal conditional model'
  else if(sd(a$exposure_z)<=1e-12)reason<-'No within-donor exposure variation'
  else{
   m<-lm(formula,a)
   if(m$rank<ncol(model.matrix(m)))reason<-'Redundant varying predictors'
   else{
    if(sd(a$response_z)<=1e-12){value<-0;se<-0;lo<-0;hi<-0}else{
     value<-unname(coef(m)['exposure_z']);se<-sqrt(vcov(m)['exposure_z','exposure_z']);ci<-confint(m,'exposure_z');lo<-ci[1];hi<-ci[2]
    }
    if(!is.finite(value))reason<-'No finite coefficient'
   }
  }
  audit[[length(audit)+1L]]<-data.frame(hypothesis=hyp,object_class=cl,model=name,case_id=id,donor_status=a$donor_status[1],n=n,value=value,SE=se,lower=lo,upper=hi,controls=paste(vary,collapse=';'),omitted_constant_controls=paste(setdiff(controls,vary),collapse=';'),reason=reason)
  if(is.finite(value))records[[length(records)+1L]]<-data.frame(case_id=id,donor_status=a$donor_status[1],n_objects=n,value=value)
 }
 allaudit[[length(allaudit)+1L]]<<-do.call(rbind,audit)
 if(length(records))addvalues(do.call(rbind,records),hyp,cl,name,label,family,no,np,nw,'slope')
 d$hypothesis<-hyp;d$model<-name;d$response_name<-response;d$exposure_name<-exposure
 d$response_value<-d[[response]];d$exposure_value<-d[[exposure]]
 allobjects[[length(allobjects)+1L]]<<-d[,c('hypothesis','model','object_class','islet_id','case_id','donor_status','response_name','exposure_name','response_value','exposure_value','umap_1','umap_2','leiden_0.5','pseudotime','pt_rank')]
 specrows[[length(specrows)+1L]]<<-data.frame(hypothesis=hyp,object_class=cl,endpoint=name,label=label,response=response,exposure=exposure,controls=paste(controls,collapse=';'))
}
for(h in c('H6','H7')){
 d<-read.csv(file.path(src,'data',paste0(tolower(h),'_model_cohort.csv')),colClasses=c(case_id='character'),check.names=FALSE)
 for(cl in classes){
  q<-d[d$object_class==cl,]
  if(h=='H6'){
   for(component in c('combined','alpha','delta')){
    name<-if(component=='combined')'primary'else paste0(component,'_component')
    fitdonors(q,h,cl,name,paste(if(component=='combined')'α/δ'else if(component=='alpha')'α'else'δ','excess adjacency versus β-cell density'),'beta_density_mm2',paste0(component,'_excess'),c('beta_fraction','log_nearby_immune'),if(component=='combined')'H6_primary'else'H6_components',if(component=='combined')2 else 4,if(component=='combined')6 else 12,if(component=='combined')6 else 12)
   }
   q$nearby_density<-q$n_immune_nearby/((q$core_area_um2+q$peri_area_um2)/1e6)
   measures<-c(combined_excess='Excess α/δ adjacency',beta_density_mm2='Core β cells/mm²',nearby_density='Core + peri immune cells/mm²')
  }else{
   exposures<-c(primary='image_nerve_near_cd31_20um',geometry20='nerve_near_cd31_20um',geometry10='nerve_near_cd31_10um',geometry5='nerve_near_cd31_5um',gap43='image_gap43_nerve_near_cd31_20um')
   for(name in names(exposures)){
    image<-name%in%c('primary','gap43');controls<-c(if(image)c('image_nerve_area_fraction','image_cd31_area_fraction')else c('nerve_area_fraction','cd31_area_fraction'),'log_nearby_immune_density')
    lab<-switch(name,primary='B3TUBB nerve–vessel proximity (20 µm)',geometry20='Accepted nerve–vessel proximity (20 µm)',geometry10='Accepted nerve–vessel proximity (10 µm)',geometry5='Accepted nerve–vessel proximity (5 µm)',gap43='GAP43-supported proximity (20 µm)')
    fitdonors(q,h,cl,name,lab,'log1p_beta_density',unname(exposures[name]),controls,if(name=='primary')'H7_primary'else'H7_sensitivities',if(name=='primary')2 else 8,if(name=='primary')6 else 24,if(name=='primary')6 else 24)
   }
   measures<-c(image_nerve_near_cd31_20um='B3TUBB nerve area within 20 µm of vessels',image_nerve_area_fraction='Peri B3TUBB nerve area fraction',image_cd31_area_fraction='Peri vessel area fraction',beta_density_mm2='Core β cells/mm²')
  }
  for(v in names(measures)){
   z<-q[is.finite(q[[v]]),];ag<-aggregate(z[[v]],z[c('case_id','donor_status')],mean);names(ag)[3]<-'value'
   ns<-aggregate(z[[v]],z[c('case_id','donor_status')],length);ag$n_objects<-ns$x
   addvalues(ag[,c('case_id','donor_status','n_objects','value')],h,cl,paste0('measurement_',v),unname(measures[v]),paste0(h,'_measurements'),if(h=='H6')6 else 8,if(h=='H6')18 else 24)
  }
 }
}
# Retain the established matched-composition/size companion with physical classes separated.
ma<-read.csv(file.path(src,'data/h6_matched_beta_density_assignments.csv'),colClasses=c(case_id='character'))
co<-read.csv(file.path(src,'data/h6_model_cohort.csv'),colClasses=c(case_id='character'))
ma<-merge(ma,co[,c('islet_id','object_class')],by='islet_id')
ma$positive_excess<-tolower(as.character(ma$positive_excess))=='true'
ks<-c('case_id','donor_status','object_class','beta_fraction_stratum','delta_fraction_stratum','log_core_area_stratum')
ag<-aggregate(ma$beta_density_mm2,ma[c(ks,'positive_excess')],mean);names(ag)[ncol(ag)]<-'density'
nn<-aggregate(ma$beta_density_mm2,ma[c(ks,'positive_excess')],length);ag$n<-nn$x
paired<-merge(ag[ag$positive_excess,],ag[!ag$positive_excess,],by=ks,suffixes=c('_positive','_nonpositive'))
paired$difference<-paired$density_positive-paired$density_nonpositive;paired$n<-paired$n_positive+paired$n_nonpositive
save(paired,'h6_matched_strata','data')
for(cl in classes){
 a<-paired[paired$object_class==cl,];if(!nrow(a))next
 z<-aggregate(a$difference,a[c('case_id','donor_status')],mean);names(z)[3]<-'value'
 n<-aggregate(a$n,a[c('case_id','donor_status')],sum);z$n_objects<-n$x
 addvalues(z[,c('case_id','donor_status','n_objects','value')],'H6',cl,'matched_composition_size','Matched beta-density difference','H6_matched',2,6,6,'slope')
}
# H8: the existing full tile-census model has ample observations per donor.
t<-read.csv(file.path(src,'data/h8_all_tissue_tiles.csv'),colClasses=c(case_id='character'))
specs<-data.frame(model=c('primary_200um','grid100','grid400','identity_lower','identity_upper','wholecell_size','area_size'),grid_um=c(200,100,400,200,200,200,200),endpoint=c(rep('small_beta_cluster_observed',3),'small_beta_cluster_lower','small_beta_cluster_upper','small_beta_cluster_wholecells','small_beta_cluster_area'))
tileaudit<-list()
for(i in seq_len(nrow(specs))){
 s<-specs[i,];d<-t[t$grid_um==s$grid_um,];d$response<-d[[paste0(s$endpoint,'_density_mm2')]];d$response_z<-zscore(d$response)
 d$immune<-log1p(d$immune_cells_density_mm2);d$epithelial<-log1p(d$epithelial_positive_cells_density_mm2);d$stromal<-log1p(d$stromal_positive_cells_density_mm2);d$area<-log(d$valid_area_um2);d$missing_fraction<-d$field_marker_missing_cells/pmax(d$extraendocrine_cells,1)
 rec<-list()
 for(id in unique(d$case_id)){
  a<-d[d$case_id==id,];vars<-c('immune','epithelial','stromal','area','missing_fraction');vars<-vars[sapply(a[vars],sd)>1e-12]
  for(v in vars)a[[paste0(v,'_z')]]<-zscore(a[[v]])
  m<-lm(reformulate(paste0(vars,'_z'),'response_z'),a);stopifnot(m$rank==ncol(model.matrix(m)))
  for(field in c('immune','epithelial','stromal'))if(paste0(field,'_z')%in%names(coef(m)))rec[[length(rec)+1L]]<-data.frame(case_id=id,donor_status=a$donor_status[1],n_objects=nrow(a),field=field,value=if(sd(a$response)<=1e-12)0 else unname(coef(m)[paste0(field,'_z')]))
  tileaudit[[length(tileaudit)+1L]]<-data.frame(model=s$model,case_id=id,donor_status=a$donor_status[1],tiles=nrow(a),zero_object_tiles=sum(a$all_geometric_objects==0),zero_endpoint_tiles=sum(a[[s$endpoint]]==0),endpoint_count=sum(a[[s$endpoint]]),area_mm2=sum(a$valid_area_um2)/1e6)
 }
 rec<-do.call(rbind,rec)
 for(field in c('immune','epithelial','stromal'))addvalues(rec[rec$field==field,c('case_id','donor_status','n_objects','value')],'H8','EndocrineCluster',paste(s$model,field,sep='_'),paste(field,'field association;',s$model),paste0('H8_',s$model),3,9,9,'slope')
}
save(do.call(rbind,tileaudit),'tile_denominators','data')
foundation<-t[t$grid_um==200,]
for(vv in c('immune_cells','epithelial_positive_cells','stromal_positive_cells','area','zero_object','tiles')){
 rr<-lapply(split(foundation,foundation$case_id),function(a){
 value<-switch(vv,area=sum(a$valid_area_um2)/1e6,zero_object=100*mean(a$all_geometric_objects==0),tiles=nrow(a),sum(a[[vv]])/(sum(a$valid_area_um2)/1e6))
 data.frame(case_id=a$case_id[1],donor_status=a$donor_status[1],n_objects=nrow(a),value=value)
 })
 addvalues(do.call(rbind,rr),'H8','Tissue',paste0('measurement_',vv),vv,'H8_foundation',6,18)
}
census<-read.csv(file.path(src,'data/h8_donor_census.csv'),colClasses=c(case_id='character'))
for(v in c('small_beta_cluster_observed','small_beta_islet','large_beta_islet','beta_single')){
 z<-data.frame(case_id=census$case_id,donor_status=census$donor_status,n_objects=census[[v]],value=census[[v]]/census$valid_tissue_area_mm2)
 cl<-if(v=='beta_single')'EndocrineSingle'else if(v=='small_beta_cluster_observed')'EndocrineCluster'else'Islet'
 addvalues(z,'H8',cl,paste0('density_',v),gsub('_',' ',v),'H8_census',4,12)
}
v<-do.call(rbind,allvalues);save(v,'all_donor_values','audit');save(do.call(rbind,allaudit),'donor_model_status','audit');save(do.call(rbind,specrows),'model_specifications','data');save(do.call(rbind,allobjects),'model_objects','data')
tests<-list();means<-list();omitted<-list()
testrow<-function(z,test,comparison,g1='',g2='',n1=0,n2=0,stat=NA,df=NA,df2=NA,p=NA,effect=NA,lo=NA,hi=NA){
 data.frame(hypothesis=z$hypothesis[1],object_class=z$object_class[1],endpoint=z$endpoint[1],label=z$label[1],family=z$family[1],kind=z$kind[1],test=test,comparison=comparison,group_1=g1,group_2=g2,n_1=n1,n_2=n2,n_donors=nrow(z),n_objects=sum(z$n_objects),statistic=stat,df=df,df2=df2,p_value=p,estimate=effect,lower=lo,upper=hi,planned_n=if(test%in%c('Welch ANOVA','Kruskal-Wallis'))z$overall_n[1]else if(test=='One-sample t-test')z$within_n[1]else z$pair_n[1])
}
for(key in unique(paste(v$hypothesis,v$object_class,v$endpoint,sep='|'))){
 z<-v[paste(v$hypothesis,v$object_class,v$endpoint,sep='|')==key,];z<-z[is.finite(z$value),];z$donor_status<-factor(z$donor_status,levels=groups);by<-split(z$value,z$donor_status)
 for(g in groups){
  x<-by[[g]];if(length(x)<2)next;s<-sd(x);se<-s/sqrt(length(x));ci<-mean(x)+c(-1,1)*qt(.975,length(x)-1)*se
  means[[length(means)+1L]]<-data.frame(hypothesis=z$hypothesis[1],object_class=z$object_class[1],endpoint=z$endpoint[1],label=z$label[1],donor_status=g,n_donors=length(x),mean=mean(x),lower=ci[1],upper=ci[2])
  if(z$kind[1]=='slope'&&s>1e-12){tt<-t.test(x);tests[[length(tests)+1L]]<-testrow(z[z$donor_status==g,],'One-sample t-test',paste(g,if(z$endpoint[1]=='matched_composition_size')'paired difference vs zero'else'slope vs zero'),g,n1=length(x),stat=unname(tt$statistic),df=unname(tt$parameter),p=tt$p.value,effect=mean(x),lo=tt$conf.int[1],hi=tt$conf.int[2])}
 }
 if(all(lengths(by)>=2)&&sd(z$value)>1e-12){
  kw<-kruskal.test(value~donor_status,z);tests[[length(tests)+1L]]<-testrow(z,'Kruskal-Wallis','ND vs Aab+ vs T1D',stat=unname(kw$statistic),df=unname(kw$parameter),p=kw$p.value)
  if(all(sapply(by,var)>0)){a<-oneway.test(value~donor_status,z,var.equal=FALSE);tests[[length(tests)+1L]]<-testrow(z,'Welch ANOVA','ND vs Aab+ vs T1D',stat=unname(a$statistic),df=unname(a$parameter[1]),df2=unname(a$parameter[2]),p=a$p.value)}
 }
 for(gs in combn(groups,2,simplify=FALSE)){
  x<-by[[gs[1]]];y<-by[[gs[2]]];zz<-z[z$donor_status%in%gs,]
  if(length(x)<2||length(y)<2||sd(c(x,y))<=1e-12)next
  wt<-tryCatch(t.test(x,y),error=function(e)NULL)
  if(!is.null(wt)&&is.finite(wt$p.value))tests[[length(tests)+1L]]<-testrow(zz,'Welch t-test',paste(gs,collapse=' vs '),gs[1],gs[2],length(x),length(y),unname(wt$statistic),unname(wt$parameter),p=wt$p.value,effect=mean(x)-mean(y),lo=wt$conf.int[1],hi=wt$conf.int[2])
  w<-wilcox.test(x,y,exact=!anyDuplicated(c(x,y)),correct=TRUE);if(is.finite(w$p.value))tests[[length(tests)+1L]]<-testrow(zz,'Wilcoxon rank-sum',paste(gs,collapse=' vs '),gs[1],gs[2],length(x),length(y),unname(w$statistic),p=w$p.value,effect=mean(x)-mean(y))
 }
}
tt<-do.call(rbind,tests);stopifnot(all(is.finite(tt$p_value)));tt$p_adjusted<-NA_real_
for(f in unique(paste(tt$family,tt$test))){ix<-paste(tt$family,tt$test)==f;nn<-unique(tt$planned_n[ix]);stopifnot(length(nn)==1,nn>=sum(ix));tt$p_adjusted[ix]<-p.adjust(tt$p_value[ix],'BH',n=nn)}
pair<-tt[tt$test=='Welch t-test',];keys<-unique(rbind(pair[,c('hypothesis','object_class','endpoint','group_1')],setNames(pair[,c('hypothesis','object_class','endpoint','group_2')],c('hypothesis','object_class','endpoint','group_1'))));names(keys)[4]<-'donor_status'
public<-merge(v,keys,by=c('hypothesis','object_class','endpoint','donor_status'))
mm<-merge(do.call(rbind,means),keys,by=c('hypothesis','object_class','endpoint','donor_status'))
validkeys<-unique(paste(keys$hypothesis,keys$object_class,keys$endpoint));tt<-tt[paste(tt$hypothesis,tt$object_class,tt$endpoint)%in%validkeys,]
save(public,'donor_values');save(mm,'group_means');save(tt,'tests');save(pair,'plot_comparisons');save(keys,'plot_groups')
write_json(list(status='passed',source_h6_objects=766,source_h7_objects=4602,source_tiles=nrow(t),calculated_tests=nrow(tt),welch_pairs=nrow(pair),published_donor_values=nrow(public),published_groups=nrow(mm),uncomputed_comparisons_published=0,prism_exports=0,interpretations_added=0),file.path(out,'model_validation.json'),pretty=TRUE,auto_unbox=TRUE)
cat('Calculated tests',nrow(tt),'Welch pairs',nrow(pair),'published donor values',nrow(public),'\n')
