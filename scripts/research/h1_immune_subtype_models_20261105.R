#!/usr/bin/env Rscript
# Repeat the approved H1 donor-slope and beta-absent immune-endpoint analyses by subtype.
options(warn = 1)
base <- 'output/h1_immune_subtypes_20261105'
input <- file.path(base, 'data/h1_subtype_objects.csv')
if (!file.exists(input)) input <- file.path(base, 'data/islet_subtype_measurements.csv')
out <- file.path(base, 'statistics')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
groups <- c('ND','Aab+','T1D')
controls <- c('log_area','log_area_ratio','log_nearby','log_field')
eq <- reformulate(c('exposure_z',paste0(controls,'_z')),response='response_z')
endpoints <- c('adjusted_beta_density_slope','immune_localization_fraction','immune_density_core_mm2')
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
    rank <- if(n)qr(cbind(1,as.matrix(a[,c('exposure_z',paste0(controls,'_z'))])))$rank else NA_integer_
    residual_df <- if(n)n-rank else NA_integer_
    estimable <- n>0 && response_variable && rank==6L && residual_df>0
    reason <- if(!n)'No beta-containing islets with this subtype in core plus peri' else if(!response_variable)
      'No variation in beta-cell density across the analyzable subtype subset' else
      paste(c(if(rank!=6L)'Rank-deficient six-parameter model',if(residual_df<=0)'No residual degrees of freedom'),collapse=' | ')
    b <- rep(NA_real_,4);ci <- c(NA_real_,NA_real_);residual_sd <- NA_real_;warning <- ''
    if(estimable) {
      result <- capture({fit <- lm(eq,data=a);list(fit=fit,bt=coef(summary(fit))['exposure_z',],ci=confint(fit,'exposure_z'))})
      warning <- result$warnings
      if(is.null(result$value) || !all(is.finite(result$value$bt[c(1,2)]))) {
        estimable <- FALSE;reason <- paste('Model fit unavailable',result$error)
      } else {
        b <- result$value$bt;ci <- as.numeric(result$value$ci);residual_sd <- sigma(result$value$fit)
      }
    }
    bq <- q[q$case_id==id & q$beta_subset=='beta_positive',]
    data.frame(case_id=id,donor_status=cohort$donor_status[i],n_base_islets=nrow(bq),
      n_objects=n,n_islets=n,n_missing_fraction=nrow(bq)-n,standardized_beta=b[1],SE=b[2],
      lower=ci[1],upper=ci[2],p_value=b[4],residual_df=residual_df,model_rank=rank,
      model_parameters=6L,estimable=estimable,reason=reason,response_sd_raw=if(n>1)sd(a$beta_density_mm2)else NA_real_,
      residual_sd=residual_sd,fit_warnings=warning,formula=deparse1(eq),row.names=NULL)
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
save(coefficients,'donor_coefficients');save(do.call(rbind,all_scaling),'scaling')
save(values,'donor_values');save(gm,'group_means');save(do.call(rbind,all_counts),'counts')
save(do.call(rbind,model_status),'model_estimation_status');save(tests,'combined_tests')
for(name in c('welch_omnibus','welch_pairwise','kruskal_wallis','wilcoxon_pairwise')) {
  test <- switch(name,welch_omnibus='Welch one-way ANOVA',welch_pairwise='Welch t-test',kruskal_wallis='Kruskal-Wallis',wilcoxon_pairwise='Wilcoxon rank-sum')
  save(tests[tests$test==test,],name)
}

# The all-immune reference must reproduce the preceding accepted analyses.
reference <- coefficients[coefficients$subtype_id=='all_immune',]
old <- read.csv('output/h1_beta_subsets_20261105/statistics/h1_donor_coefficients.csv',colClasses=c(case_id='character'))
old <- old[old$beta_subset=='beta_positive',]
comparison <- merge(reference,old,by='case_id',suffixes=c('_new','_old'))
stopifnot(nrow(comparison)==20L,all(comparison$estimable_new==comparison$estimable_old))
errors <- list()
for(field in c('standardized_beta','SE','lower','upper','p_value')) {
  a <- comparison[[paste0(field,'_new')]];b <- comparison[[paste0(field,'_old')]]
  stopifnot(all(is.na(a)==is.na(b)))
  errors[[field]] <- max(abs(a-b),na.rm=TRUE);stopifnot(errors[[field]]<1e-8)
}
sources <- c('h1_welch_omnibus.csv','h1_welch_pairwise.csv','h1_kruskal_wallis.csv','h1_wilcoxon_pairwise.csv')
test_names <- c('Welch one-way ANOVA','Welch t-test','Kruskal-Wallis','Wilcoxon rank-sum')
for(i in seq_along(sources)) {
  old <- read.csv(file.path('output/h1_beta_subsets_20261105/statistics',sources[i]))
  old <- old[old$beta_subset=='beta_positive',]
  now <- tests[tests$subtype_id=='all_immune' & tests$endpoint==endpoints[1] & tests$test==test_names[i],]
  if(nrow(old)>1) {
    old$key <- paste(old$group_1,old$group_2);now$key <- paste(now$group_1,now$group_2)
    now <- now[match(old$key,now$key),]
  }
  err <- max(abs(old$p_value-now$p_value));stopifnot(err<1e-8);errors[[sources[i]]] <- err
}
for(i in seq_along(sources)) {
  name <- sub('h1_','h1_immune_',sources[i],fixed=TRUE)
  old <- read.csv(file.path('output/h1_beta_absent_immune_20261105/statistics',name))
  now <- tests[tests$subtype_id=='all_immune' & tests$endpoint %in% endpoints[2:3] & tests$test==test_names[i],]
  old$key <- if('group_1' %in% names(old))paste(old$endpoint,old$group_1,old$group_2)else old$endpoint
  now$key <- if('group_1' %in% names(old))paste(now$endpoint,now$group_1,now$group_2)else now$endpoint
  now <- now[match(old$key,now$key),]
  err <- max(abs(old$p_value-now$p_value));stopifnot(err<1e-8);errors[[name]] <- err
}
validation <- list(status='passed',subtypes=nrow(types),leaf_subtypes=length(leaf),donor_coefficient_rows=nrow(coefficients),
  donor_value_rows=nrow(values),group_mean_rows=nrow(gm),planned_test_rows=nrow(tests),estimable_tests=sum(is.finite(tests$p_value)),
  all_immune_reference_max_errors=errors,prism_exports=0)
jsonlite::write_json(validation,file.path(out,'validation.json'),pretty=TRUE,auto_unbox=TRUE,na='null')
writeLines(c(
  'Immune-subtype repeat of the established H1 analysis, 5 November 2026.',
  paste('Input:',input),
  'The source cohort remains 1,219 eligible physical islets: 866 with beta cells and 353 without.',
  'The 17 leaf subtypes are mutually exclusive source immune labels. All immune cells and pooled macrophages are additional reference/aggregate analyses and do not enter the 17-subtype multiplicity family.',
  'For each subtype, core immune fraction is subtype core count divided by subtype core-plus-peri count. A zero denominator is undefined, never imputed as zero. Region densities retain observed zeros.',
  'Beta-containing association: retain islets with the subtype in core plus peri; standardize beta-cell density across these included islets and standardize exposure and controls within donor.',
  'The unchanged six-parameter donor model includes an intercept, subtype core fraction, log(core area), log(peri/core area ratio), log(1 + nearby subtype count), and log(1 + surrounding subtype density). Full rank and positive residual degrees of freedom are required. No covariates are dropped.',
  'Response scaling can differ between subtypes because the set of islets with a defined subtype fraction differs; comparisons are between disease states within each subtype.',
  'Beta-absent core-fraction comparisons average defined per-islet fractions within each donor. Beta-absent core-density comparisons retain all 353 islets, including zeros. Missing donor-subset combinations remain missing.',
  'Each available donor contributes one value with equal weight. Group summaries use arithmetic means and individual 95% t confidence intervals.',
  'Welch one-way ANOVA compares three disease states when each has at least two available donors and positive within-group variance. Pairwise two-sided Welch t-tests require at least two donors in each of the two compared states and an estimable standard error. A valid pairwise comparison remains available when the third disease state cannot be analyzed.',
  'Kruskal-Wallis and Wilcoxon rank-sum tests are retained as the established rank-based comparators. Wilcoxon uses exact p values without ties and tie/continuity corrections otherwise.',
  'Identical-value and undefined tests remain missing with an explicit reason; no p=1 values are manufactured for unavailable tests. Genuine computed p=1 results are retained.',
  'p_BH_within_subtype preserves BH adjustment across the three planned disease pairs for each subtype, endpoint and test. Omnibus values have no within-subtype adjustment.',
  'p_BH_across_subtypes uses BH across the 17 planned leaf-subtype omnibus tests, or all 51 planned leaf-subtype disease pairs, separately for each endpoint and test. Unestimable tests remain NA; the planned family size (17 or 51) is retained when adjusting the finite p values.',
  'For plots, leaf-subtype symbols use p_BH_across_subtypes. All-immune and pooled-macrophage pairwise symbols use the three-comparison p_BH_within_subtype; their omnibus symbols use raw p. All raw and adjusted values are supplied.',
  'The all-immune reference reproduces the preceding donor coefficients and positive/absent-subset tests within numerical tolerance. No biological interpretation, Prism export, new cell typing or data-pipeline rebuild is included.'
),file.path(out,'methods.txt'))
print(validation)
