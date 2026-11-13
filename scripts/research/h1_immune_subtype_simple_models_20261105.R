#!/usr/bin/env Rscript
# Repeat the subtype analysis using an intercept and core fraction only.
options(warn = 1)
base <- 'output/h1_immune_subtypes_simple_20261105'
input <- 'output/h1_immune_subtypes_20261105/data/h1_subtype_objects.csv'
audit <- file.path(base, 'audit')
dir.create(audit, recursive = TRUE, showWarnings = FALSE)
out <- file.path(base, 'statistics')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
groups <- c('ND','Aab+','T1D')
controls <- character(0)
eq <- response_z ~ exposure_z
endpoints <- c('simple_beta_density_slope','immune_localization_fraction','immune_density_core_mm2')
raw <- read.csv(input, colClasses=c(case_id='character'))
stopifnot(nrow(raw)==1219L*19L, length(unique(raw$subtype_id))==19L,
          !anyDuplicated(paste(raw$subtype_id,raw$islet_id)), all(raw$object_class=='Islet'))
cohort <- unique(raw[,c('case_id','donor_status')]);cohort <- cohort[order(cohort$case_id),]
stopifnot(nrow(cohort)==20L)
types <- unique(raw[,c('subtype_id','subtype_label','subtype_family')])
leaf <- types$subtype_id[types$subtype_family %in% c('nonmacrophage','macrophage_profile')]
stopifnot(length(leaf)==17L)
save <- function(x,name) write.csv(x,file.path(out,paste0(name,'.csv')),row.names=FALSE,na='')
within_z <- function(x,g) ave(x,g,FUN=function(z) {
  s <- sd(z); if(is.finite(s) && s>1e-12) (z-mean(z))/s else rep(0,length(z))
})
capture <- function(expr) {
  warnings <- character();error <- ''
  value <- tryCatch(withCallingHandlers(expr,warning=function(w) {
    warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')
  }),error=function(e) {error <<- conditionMessage(e);NULL})
  list(value=value,error=error,warnings=paste(unique(warnings),collapse=' | '))
}
meta <- function(frame,type,endpoint,subset) {
  data.frame(subtype_id=type$subtype_id,subtype_label=type$subtype_label,
             subtype_family=type$subtype_family,beta_subset=subset,endpoint=endpoint,frame,
             row.names=NULL,check.names=FALSE)
}
stats_base <- function(test,comparison) data.frame(test=test,comparison=comparison,
  group_1=NA_character_,group_2=NA_character_,n_1=NA_integer_,n_2=NA_integer_,
  n_donors=NA_integer_,n_islets=NA_integer_,statistic=NA_real_,df_num=NA_real_,
  df_den=NA_real_,df=NA_real_,mean_difference=NA_real_,SE=NA_real_,
  lower=NA_real_,upper=NA_real_,p_value=NA_real_,status='not estimable',reason='',warnings='')

all_coefficients <- list();all_scaling <- list();all_values <- list();all_groups <- list()
all_counts <- list();all_tests <- list();model_status <- list()

for(ti in seq_len(nrow(types))) {
  type <- types[ti,];q <- raw[raw$subtype_id==type$subtype_id,]
  stopifnot(nrow(q)==1219L,sum(q$beta_subset=='beta_positive')==866L,
            sum(q$beta_subset=='beta_absent')==353L,
            all(is.na(q$immune_localization_fraction)==(q$n_immune_nearby==0)),
            all(is.finite(q$immune_density_core_mm2)))
  d <- q[q$beta_subset=='beta_positive' & q$n_immune_nearby>0,]
  stopifnot(all(complete.cases(d[,c('immune_localization_fraction','beta_density_mm2',controls)])))
  d$case_id <- factor(d$case_id)
  response_sd <- sd(d$beta_density_mm2)
  response_variable <- is.finite(response_sd) && response_sd>0
  d$response_z <- if(response_variable) as.numeric(scale(d$beta_density_mm2)) else rep(NA_real_,nrow(d))
  if(nrow(d)) {
    d$exposure_z <- within_z(d$immune_localization_fraction,d$case_id)
    for(v in controls) d[[paste0(v,'_z')]] <- within_z(d[[v]],d$case_id)
  } else {
    d$exposure_z <- numeric(0)
    for(v in controls) d[[paste0(v,'_z')]] <- numeric(0)
  }
  scales <- list(data.frame(case_id=NA_character_,variable='beta_density_mm2',
    scope='All beta-containing islets with at least one nearby cell of this subtype',
    n=nrow(d),mean=if(nrow(d))mean(d$beta_density_mm2)else NA_real_,sd=response_sd))
  for(id in levels(d$case_id)) for(v in c('immune_localization_fraction',controls)) {
    z <- d[as.character(d$case_id)==id,v]
    scales[[length(scales)+1L]] <- data.frame(case_id=id,variable=v,
      scope='Within donor among beta-containing islets with this subtype nearby',n=length(z),mean=mean(z),sd=sd(z))
  }
  all_scaling[[ti]] <- meta(do.call(rbind,scales),type,endpoints[1],'beta_positive')
  coefficients <- do.call(rbind,lapply(seq_len(nrow(cohort)),function(i) {
    id <- cohort$case_id[i];a <- droplevels(d[as.character(d$case_id)==id,]);n <- nrow(a)
    x_sd <- if(n>1) sd(a$immune_localization_fraction) else NA_real_
    rank <- if(n) qr(cbind(1,a$exposure_z))$rank else NA_integer_
    residual_df <- if(n) n-rank else NA_integer_
    estimable <- n>=3L && response_variable && is.finite(x_sd) && x_sd>1e-12 && rank==2L
    reason <- if(!n) 'No beta-containing islets with this subtype in core plus peri' else if(n<3L)
      'Fewer than three beta-containing islets with a defined subtype fraction' else if(!response_variable)
      'No variation in beta-cell density across the analyzable subtype subset' else if(!is.finite(x_sd) || x_sd<=1e-12 || rank!=2L)
      'No within-donor variation in subtype core fraction' else ''
    b <- rep(NA_real_,4);ci <- c(NA_real_,NA_real_);residual_sd <- NA_real_;warning <- ''
    direct_error <- NA_real_;raw_slope <- NA_real_
    if(estimable) {
      # Direct two-parameter OLS also handles constant within-donor response:
      # a zero slope is valid when the exposure varies; no donor-level p-value is needed.
      xx <- a$exposure_z-mean(a$exposure_z);yy <- a$response_z-mean(a$response_z)
      ssx <- sum(xx^2);b[1] <- sum(xx*yy)/ssx
      residual <- yy-b[1]*xx
      residual_sd <- sqrt(sum(residual^2)/(n-2L));b[2] <- residual_sd/sqrt(ssx)
      ci <- b[1]+c(-1,1)*qt(.975,n-2L)*b[2]
      fit <- lm(eq,data=a)
      direct_error <- abs(unname(coef(fit)['exposure_z'])-b[1])
      stopifnot(is.finite(direct_error),direct_error<1e-10)
      raw_slope <- b[1]*response_sd/x_sd
      stopifnot(all(is.finite(c(b[1:2],ci))))
    }
    bq <- q[q$case_id==id & q$beta_subset=='beta_positive',]
    data.frame(case_id=id,donor_status=cohort$donor_status[i],n_base_islets=nrow(bq),
      n_objects=n,n_islets=n,n_missing_fraction=nrow(bq)-n,standardized_beta=b[1],SE=b[2],
      lower=ci[1],upper=ci[2],residual_df=residual_df,model_rank=rank,
      model_parameters=2L,estimable=estimable,reason=reason,response_sd_raw=if(n>1)sd(a$beta_density_mm2)else NA_real_,
      residual_sd=residual_sd,raw_slope=raw_slope,direct_ols_error=direct_error,fit_warnings=warning,formula=deparse1(eq),row.names=NULL)
  }))
  all_coefficients[[ti]] <- meta(coefficients,type,endpoints[1],'beta_positive')
  model_status[[ti]] <- meta(data.frame(n_base_islets=866L,n_analyzable_islets=nrow(d),
    n_donors_available=sum(coefficients$n_objects>0),n_donors_estimable=sum(coefficients$estimable),
    n_islets_estimable=sum(coefficients$n_objects[coefficients$estimable]),
    response_mean=if(nrow(d))mean(d$beta_density_mm2)else NA_real_,response_sd=response_sd),type,endpoints[1],'beta_positive')

  for(endpoint in endpoints) {
    subset <- if(endpoint==endpoints[1])'beta_positive' else 'beta_absent'
    if(endpoint==endpoints[1]) {
      values <- data.frame(case_id=coefficients$case_id,donor_status=coefficients$donor_status,
        n_base_islets=coefficients$n_base_islets,n_islets=coefficients$n_objects,
        n_missing_fraction=coefficients$n_missing_fraction,
        value=coefficients$standardized_beta,available=coefficients$estimable,
        reason=coefficients$reason)
    } else {
      values <- do.call(rbind,lapply(seq_len(nrow(cohort)),function(i) {
        id <- cohort$case_id[i];a <- q[q$case_id==id & q$beta_subset=='beta_absent',]
        good <- is.finite(a[[endpoint]]);v <- a[[endpoint]][good];n <- length(v)
        data.frame(case_id=id,donor_status=cohort$donor_status[i],n_base_islets=nrow(a),
          n_islets=n,n_missing_fraction=sum(a$n_immune_nearby==0),value=if(n)mean(v)else NA_real_,
          available=n>0,reason=if(!nrow(a))'No beta-absent islets in the original cohort' else
            if(!n)'No nearby cells of this subtype; core fraction undefined' else '')
      }))
    }
    all_values[[length(all_values)+1L]] <- meta(values,type,endpoint,subset)
    valid <- values[values$available & is.finite(values$value),]
    valid$donor_status <- factor(valid$donor_status,levels=groups)
    by_group <- split(valid$value,valid$donor_status)
    gr <- do.call(rbind,lapply(groups,function(g) {
      x <- by_group[[g]];n <- length(x);a <- valid[valid$donor_status==g,]
      available <- values[values$donor_status==g,];s <- if(n>1)sd(x)else NA_real_
      se <- if(n>1)s/sqrt(n)else NA_real_;m <- if(n)mean(x)else NA_real_
      margin <- if(n>1)qt(.975,n-1)*se else NA_real_
      data.frame(donor_status=g,n_donors=n,n_islets=sum(a$n_islets),
        n_donors_available=sum(available$n_islets>0),n_islets_available=sum(available$n_islets),
        n_base_islets=sum(available$n_base_islets),mean=m,sd=s,SE=se,df=if(n) n-1 else NA_integer_,
        lower=m-margin,upper=m+margin,status=if(n>1)'mean and confidence interval'else if(n)'single donor; confidence interval unavailable'else'no estimable donor values')
    }))
    all_groups[[length(all_groups)+1L]] <- meta(gr,type,endpoint,subset)
    all_counts[[length(all_counts)+1L]] <- meta(do.call(rbind,lapply(groups,function(g) {
      a <- values[values$donor_status==g,]
      data.frame(donor_status=g,n_cohort_donors=nrow(a),n_base_islets=sum(a$n_base_islets),
        n_donors_available=sum(a$n_islets>0),n_islets_available=sum(a$n_islets),
        n_donors_analyzed=sum(a$available),n_islets_analyzed=sum(a$n_islets[a$available]),
        n_missing_fraction=sum(a$n_missing_fraction),n_unestimable_donors=sum(a$n_islets>0 & !a$available))
    })),type,endpoint,subset)

    enough <- all(lengths(by_group)>=2L)
    global_variable <- nrow(valid)>1 && is.finite(sd(valid$value)) && sd(valid$value)>0
    for(test in c('Welch one-way ANOVA','Kruskal-Wallis')) {
      row <- stats_base(test,'ND vs Aab+ vs T1D');row$n_donors <- nrow(valid);row$n_islets <- sum(valid$n_islets)
      allowed <- enough && global_variable
      reason <- if(!enough)'Fewer than two available donor values in a disease group' else if(!global_variable)'All available donor values are identical' else ''
      if(test=='Welch one-way ANOVA' && allowed && any(vapply(by_group,var,numeric(1))<=0)) {
        allowed <- FALSE;reason <- 'Zero donor variance in at least one disease group; Welch omnibus undefined'
      }
      if(allowed) {
        result <- capture(if(test=='Welch one-way ANOVA')oneway.test(value~donor_status,valid,var.equal=FALSE) else kruskal.test(value~donor_status,valid))
        row$warnings <- result$warnings
        if(!is.null(result$value) && is.finite(result$value$p.value)) {
          h <- result$value;row$statistic <- unname(h$statistic);row$p_value <- h$p.value;row$status <- 'estimated'
          if(test=='Welch one-way ANOVA'){row$df_num <- unname(h$parameter[1]);row$df_den <- unname(h$parameter[2])}else row$df <- unname(h$parameter)
        } else reason <- paste('Test unavailable',result$error)
      }
      row$reason <- reason;all_tests[[length(all_tests)+1L]] <- meta(row,type,endpoint,subset)
    }
    for(test in c('Welch t-test','Wilcoxon rank-sum')) for(pair in combn(groups,2,simplify=FALSE)) {
      x <- by_group[[pair[1]]];y <- by_group[[pair[2]]]
      row <- stats_base(test,paste(pair,collapse=' vs '));row$group_1 <- pair[1];row$group_2 <- pair[2]
      row$n_1 <- length(x);row$n_2 <- length(y);row$n_donors <- length(x)+length(y)
      row$n_islets <- sum(valid$n_islets[valid$donor_status %in% pair])
      available <- length(x)>1L && length(y)>1L
      variable <- available && is.finite(sd(c(x,y))) && sd(c(x,y))>0
      reason <- if(!available)'Fewer than two available donor values in either group' else if(!variable)'All donor values in this comparison are identical' else ''
      if(available)row$mean_difference <- mean(x)-mean(y)
      if(available && variable) {
        result <- capture(if(test=='Welch t-test')t.test(x,y,var.equal=FALSE,paired=FALSE,alternative='two.sided') else
          wilcox.test(x,y,exact=anyDuplicated(c(x,y))==0,correct=TRUE,alternative='two.sided'))
        row$warnings <- result$warnings
        if(!is.null(result$value) && is.finite(result$value$p.value)) {
          h <- result$value;row$statistic <- unname(h$statistic);row$p_value <- h$p.value;row$status <- 'estimated'
          if(test=='Welch t-test'){row$SE <- h$stderr;row$df <- unname(h$parameter);row$lower <- h$conf.int[1];row$upper <- h$conf.int[2]}
        } else reason <- paste('Test unavailable',result$error)
      }
      row$reason <- reason;all_tests[[length(all_tests)+1L]] <- meta(row,type,endpoint,subset)
    }
  }
  cat(type$subtype_id,':',nrow(d),'beta-containing islets;',sum(coefficients$estimable),'estimable donor slopes\n')
}

coefficients <- do.call(rbind,all_coefficients)
values <- do.call(rbind,all_values)
gm <- do.call(rbind,all_groups)
tests <- do.call(rbind,all_tests)
tests$p_BH_within_subtype <- NA_real_
tests$p_BH_across_subtypes <- NA_real_
tests$within_adjustment_family <- ''
tests$across_adjustment_family <- ''
tests$across_family_planned_tests <- NA_integer_
tests$across_family_estimable_tests <- NA_integer_
for(endpoint in endpoints) for(test in unique(tests$test)) {
  pairwise <- test %in% c('Welch t-test','Wilcoxon rank-sum')
  for(id in types$subtype_id) {
    ii <- which(tests$endpoint==endpoint & tests$test==test & tests$subtype_id==id)
    if(pairwise) {
      good <- ii[is.finite(tests$p_value[ii])]
      if(length(good))tests$p_BH_within_subtype[good] <- p.adjust(tests$p_value[good],'BH',n=3L)
      tests$within_adjustment_family[ii] <- 'Three planned disease pairs within this subtype, endpoint and test'
    } else tests$within_adjustment_family[ii] <- 'Omnibus p value; no within-subtype adjustment'
  }
  ii <- which(tests$endpoint==endpoint & tests$test==test & tests$subtype_id %in% leaf)
  planned <- if(pairwise)51L else 17L
  stopifnot(length(ii)==planned)
  good <- ii[is.finite(tests$p_value[ii])]
  if(length(good))tests$p_BH_across_subtypes[good] <- p.adjust(tests$p_value[good],'BH',n=planned)
  tests$across_family_planned_tests[ii] <- planned;tests$across_family_estimable_tests[ii] <- length(good)
  tests$across_adjustment_family[ii] <- paste(planned,'planned tests over 17 mutually exclusive subtypes, separately for this endpoint and test')
}
tests$p_for_figure <- ifelse(tests$subtype_id %in% leaf,tests$p_BH_across_subtypes,
  ifelse(tests$test %in% c('Welch t-test','Wilcoxon rank-sum'),tests$p_BH_within_subtype,tests$p_value))
tests$figure_p_definition <- ifelse(tests$subtype_id %in% leaf,'BH across 17 leaf subtypes and all planned disease comparisons',
  ifelse(tests$test %in% c('Welch t-test','Wilcoxon rank-sum'),'BH across three disease pairs within aggregate/reference','Unadjusted omnibus for aggregate/reference'))
# Archive complete computational accounting separately from the deliverable tables.
write.csv(coefficients,file.path(audit,'all_donor_coefficients.csv'),row.names=FALSE,na='')
write.csv(values,file.path(audit,'all_donor_values.csv'),row.names=FALSE,na='')
write.csv(gm,file.path(audit,'all_group_means.csv'),row.names=FALSE,na='')
write.csv(tests,file.path(audit,'all_planned_tests.csv'),row.names=FALSE,na='')

calculated <- tests[tests$status=='estimated' & is.finite(tests$p_value),]
stopifnot(all(is.finite(calculated$p_for_figure)))
# Eligibility is determined only by whether a Welch pairwise comparison can be calculated.
# No significance threshold is used to select panels or groups.
pairs <- calculated[calculated$test=='Welch t-test',]
eligibility <- do.call(rbind,lapply(seq_len(nrow(pairs)),function(i) {
  r <- pairs[i,]
  data.frame(subtype_id=r$subtype_id,subtype_label=r$subtype_label,
    subtype_family=r$subtype_family,beta_subset=r$beta_subset,endpoint=r$endpoint,
    group_1=r$group_1,group_2=r$group_2,comparison=r$comparison,
    n_1=r$n_1,n_2=r$n_2,p_value=r$p_value,p_for_figure=r$p_for_figure)
}))
eligible_groups <- unique(rbind(
  data.frame(subtype_id=pairs$subtype_id,endpoint=pairs$endpoint,donor_status=pairs$group_1),
  data.frame(subtype_id=pairs$subtype_id,endpoint=pairs$endpoint,donor_status=pairs$group_2)))
key <- function(d) paste(d$subtype_id,d$endpoint,d$donor_status,sep='|')
group_ok <- function(d) key(d) %in% key(eligible_groups)
public_values <- values[values$available & is.finite(values$value) & group_ok(values),]
public_gm <- gm[is.finite(gm$mean) & group_ok(gm),]
public_coefficients <- coefficients[coefficients$estimable & group_ok(coefficients),]
public_counts <- do.call(rbind,all_counts);public_counts <- public_counts[group_ok(public_counts),]
# Public tests contain only actual calculations. Omitted comparisons are never represented by NA rows.
save(public_coefficients,'donor_coefficients')
save(public_values,'donor_values');save(public_gm,'group_means');save(public_counts,'counts')
save(calculated,'combined_tests');save(eligibility,'plot_comparisons');save(eligible_groups,'plot_groups')
save(do.call(rbind,all_scaling),'scaling')
for(name in c('welch_omnibus','welch_pairwise','kruskal_wallis','wilcoxon_pairwise')) {
  test <- switch(name,welch_omnibus='Welch one-way ANOVA',welch_pairwise='Welch t-test',kruskal_wallis='Kruskal-Wallis',wilcoxon_pairwise='Wilcoxon rank-sum')
  save(calculated[calculated$test==test,],name)
}

# Every previously calculated beta-absent result must remain identical.
old <- read.csv('output/h1_immune_subtypes_20261105/statistics/combined_tests.csv')
old <- old[old$endpoint %in% endpoints[2:3] & old$status=='estimated' & is.finite(old$p_value),]
now <- calculated[calculated$endpoint %in% endpoints[2:3],]
test_key <- function(d) paste(d$subtype_id,d$endpoint,d$test,d$comparison,sep='|')
stopifnot(setequal(test_key(old),test_key(now)))
now <- now[match(test_key(old),test_key(now)),]
errors <- list()
for(field in c('p_value','p_BH_within_subtype','p_BH_across_subtypes','p_for_figure','statistic','mean_difference','SE','lower','upper')) {
  a <- old[[field]];b <- now[[field]]
  stopifnot(all(is.na(a)==is.na(b)))
  ii <- is.finite(a)&is.finite(b)
  err <- if(any(ii))max(abs(a[ii]-b[ii]))else 0
  stopifnot(err<1e-8);errors[[field]] <- err
}
# Each eligible figure group participates in at least one calculated comparison.
stopifnot(all(public_gm$n_donors>=2L),all(is.finite(public_gm$lower)),all(is.finite(public_gm$upper)),
          all(public_values$available),all(public_coefficients$estimable),
          all(public_coefficients$model_parameters==2L),all(public_coefficients$n_islets>=3L),
          all(calculated$status=='estimated'),all(is.finite(calculated$p_value)))
old_coefficients <- read.csv('output/h1_immune_subtypes_20261105/statistics/donor_coefficients.csv')
source_hash <- system2('sha256sum',input,stdout=TRUE)
validation <- list(status='passed',input=input,input_sha256=strsplit(source_hash,' ')[[1]][1],
  subtypes=nrow(types),leaf_subtypes=length(leaf),source_islets=1219L,beta_positive_islets=866L,beta_absent_islets=353L,
  model='Separate donor OLS: standardized beta density ~ intercept + within-donor standardized subtype core fraction',
  model_parameters=2L,minimum_islets=3L,
  previous_estimable_donor_slopes=sum(old_coefficients$estimable),estimable_donor_slopes=sum(coefficients$estimable),
  published_donor_slopes=nrow(public_coefficients),published_donor_values=nrow(public_values),
  published_group_means=nrow(public_gm),planned_tests=nrow(tests),calculated_tests=nrow(calculated),
  plot_pairwise_comparisons=nrow(eligibility),plot_groups=nrow(eligible_groups),
  maximum_ols_formula_error=max(coefficients$direct_ols_error,na.rm=TRUE),
  unchanged_beta_absent_test_max_errors=errors,prism_exports=0)
jsonlite::write_json(validation,file.path(out,'validation.json'),pretty=TRUE,auto_unbox=TRUE,na='null')
writeLines(c(
  'Immune-subtype analysis using simple linear regression, 5 November 2026.',
  paste('Input:',input),
  'The source cohort remains 1,219 eligible physical islets: 866 with beta cells and 353 without. Source cell labels, geometry and acquisition-edge exclusions are unchanged.',
  'The 17 mutually exclusive source subtypes are analyzed individually. All immune cells and pooled macrophages are additional reference/aggregate analyses outside the 17-subtype multiplicity family.',
  'Core subtype fraction equals subtype core count / subtype core-plus-peri count. A zero denominator is undefined, never replaced by zero. Region densities retain observed zeros.',
  'For beta-containing islets, each donor is fitted with ordinary simple linear regression: beta-cell density = intercept + slope * subtype core fraction. The four previous adjustment variables are removed.',
  'The beta-cell density response is standardized across all beta-containing islets with a defined fraction for that subtype, and fraction is standardized within donor. This retains the preceding scale while changing only model complexity. Slopes are standardized regression coefficients, not correlation coefficients.',
  'A donor regression requires at least three islets with a defined subtype fraction and a varying fraction. Constant within-donor beta-cell density yields a valid zero slope when the fraction varies. No within-donor hypothesis test is used to select donor slopes.',
  'Donors are the independent units for disease comparisons. Each contributing donor supplies one coefficient with equal weight. Thus islets are not treated as independent disease replicates.',
  'Beta-absent core-fraction comparisons average defined fractions per donor. Beta-absent core-density comparisons use all 353 beta-absent islets including zeros; these endpoints and their calculated statistics reproduce the previous subtype analysis.',
  'Group summaries are arithmetic means and individual 95% t confidence intervals. Welch one-way ANOVA and pairwise two-sided Welch t-tests are the primary disease comparisons. Kruskal-Wallis and Wilcoxon rank-sum are the established rank-based alternatives.',
  'Tests require at least two donor values per included disease group. Welch ANOVA requires positive within-group variance in each group; a valid pairwise Welch test can remain available when the omnibus is undefined.',
  'BH multiplicity adjustment retains 17 planned subtype omnibus tests or 51 planned disease pairs, separately by endpoint and test family. All-immune and pooled-macrophage pairwise tests retain their separate three-pair correction; their omnibus tests are unadjusted.',
  'Public tables contain only calculated tests. Plot groups are the union of groups in calculated Welch pairwise comparisons; subtype/endpoint panels with no calculated Welch pair are omitted. Selection depends on calculability only, never significance. Nonsignificant comparisons remain included.',
  'Uncalculated donor estimates and tests are retained solely in the internal audit directory, without NA placeholders in the review tables or figures.',
  'No biological interpretation, Prism export, new cell typing or data-pipeline rebuild is included.'
),file.path(out,'methods.txt'))
print(validation)
