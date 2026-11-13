#!/usr/bin/env Rscript
# Approved immune endpoint comparisons in physical islets with no accepted beta cells.
options(warn = 1)
input <- 'output/h1_beta_subsets_20261105/data/h1_beta_absent_objects.csv'
cohort_input <- 'output/h1_separated_20261105/data/h1_islet_objects.csv'
base <- 'output/h1_beta_absent_immune_20261105'
data_dir <- file.path(base, 'data')
stat_dir <- file.path(base, 'statistics')
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(stat_dir, recursive = TRUE, showWarnings = FALSE)
groups <- c('ND', 'Aab+', 'T1D')
endpoints <- c('immune_localization_fraction', 'immune_density_core_mm2')
d <- read.csv(input, colClasses = c(case_id = 'character'))
cohort <- unique(read.csv(cohort_input, colClasses = c(case_id = 'character'))[, c('case_id','donor_status')])
stopifnot(nrow(d) == 353L, !anyDuplicated(d$islet_id), all(d$object_class == 'Islet'),
          all(d$n_beta_core == 0), all(d$beta_density_mm2 == 0),
          all(d$n_immune_nearby > 0), all(d$core_area_um2 > 0),
          all(is.finite(as.matrix(d[, endpoints]))), nrow(cohort) == 20L,
          max(abs(d$immune_localization_fraction - d$n_immune_core / (d$n_immune_core+d$n_immune_peri))) < 1e-12,
          max(abs(d$immune_density_core_mm2 - d$n_immune_core * 1e6 / d$core_area_um2)) < 1e-7)
stopifnot(all(as.integer(table(factor(d$donor_status, levels=groups))) == c(14L,101L,238L)))
file.copy(input, file.path(data_dir, 'h1_beta_absent_objects.csv'), overwrite=TRUE)
save_table <- function(x, name, directory = stat_dir) {
  write.csv(x, file.path(directory, paste0('h1_immune_',name,'.csv')), row.names=FALSE, na='')
}

availability <- do.call(rbind, lapply(seq_len(nrow(cohort)), function(i) {
  q <- d[d$case_id == cohort$case_id[i],]
  data.frame(case_id=cohort$case_id[i], donor_status=cohort$donor_status[i], n_islets=nrow(q),
             included=nrow(q)>0,
             reason=if(nrow(q)>0) '' else 'No beta-cell-absent islets in the existing eligible H1 cohort')
}))
availability <- availability[order(match(availability$donor_status,groups), availability$case_id),]
save_table(availability,'donor_availability',data_dir)
counts <- do.call(rbind,lapply(groups,function(g) {
  q <- availability[availability$donor_status==g,]
  data.frame(donor_status=g,n_islets=sum(q$n_islets),n_donors=sum(q$included),
             cohort_donors=nrow(q),donors_without_subset=sum(!q$included))
}))
save_table(counts,'counts')

donor_rows <- list(); group_rows <- list(); global_rows <- list(); pair_rows <- list()
kw_rows <- list(); rank_rows <- list()
for(endpoint in endpoints) {
  ids <- availability$case_id[availability$included]
  a <- do.call(rbind,lapply(ids,function(id) {
    q <- d[d$case_id==id,]
    data.frame(endpoint=endpoint,case_id=id,donor_status=q$donor_status[1],
               n_islets=nrow(q),value=mean(q[[endpoint]]))
  }))
  a$donor_status <- factor(a$donor_status,levels=groups)
  stopifnot(nrow(a)==18L, all(as.integer(table(a$donor_status))==c(5L,7L,6L)),
            sum(a$n_islets)==353L)
  donor_rows[[endpoint]] <- a
  values <- split(a$value,a$donor_status)
  group_rows[[endpoint]] <- do.call(rbind,lapply(groups,function(g) {
    x <- values[[g]]; n <- length(x); se <- sd(x)/sqrt(n); margin <- qt(.975,n-1)*se
    data.frame(endpoint=endpoint,donor_status=g,n_donors=n,n_islets=sum(a$n_islets[a$donor_status==g]),
               mean=mean(x),sd=sd(x),SE=se,df=n-1,lower=mean(x)-margin,upper=mean(x)+margin)
  }))
  w <- oneway.test(value ~ donor_status,a,var.equal=FALSE)
  global_rows[[endpoint]] <- data.frame(endpoint=endpoint,test="Welch's one-way ANOVA",
    n_donors=nrow(a),n_islets=sum(a$n_islets),F=unname(w$statistic),
    df_num=unname(w$parameter[1]),df_den=unname(w$parameter[2]),p_value=w$p.value)
  pairs <- do.call(rbind,lapply(combn(groups,2,simplify=FALSE),function(pair) {
    x <- values[[pair[1]]]; y <- values[[pair[2]]]
    t <- t.test(x,y,var.equal=FALSE,paired=FALSE,alternative='two.sided',conf.level=.95)
    data.frame(endpoint=endpoint,group_1=pair[1],group_2=pair[2],n_1=length(x),n_2=length(y),
      mean_difference=mean(x)-mean(y),SE=t$stderr,df=unname(t$parameter),t=unname(t$statistic),
      lower=unname(t$conf.int[1]),upper=unname(t$conf.int[2]),p_value=t$p.value)
  }))
  pairs$p_BH <- p.adjust(pairs$p_value,'BH')
  pairs$adjustment_family <- 'Three disease comparisons separately within this immune endpoint'
  pair_rows[[endpoint]] <- pairs
  kw <- kruskal.test(value ~ donor_status,a)
  kw_rows[[endpoint]] <- data.frame(endpoint=endpoint,test='Kruskal-Wallis on donor means',
    n_donors=nrow(a),n_islets=sum(a$n_islets),statistic=unname(kw$statistic),df=unname(kw$parameter),p_value=kw$p.value)
  rank <- do.call(rbind,lapply(combn(groups,2,simplify=FALSE),function(pair) {
    x <- values[[pair[1]]]; y <- values[[pair[2]]]
    exact <- anyDuplicated(c(x,y))==0
    t <- wilcox.test(x,y,exact=exact,correct=TRUE,alternative='two.sided')
    data.frame(endpoint=endpoint,group_1=pair[1],group_2=pair[2],n_1=length(x),n_2=length(y),
      statistic=unname(t$statistic),p_value=t$p.value,
      method=if(exact) 'Exact Wilcoxon rank-sum' else 'Wilcoxon rank-sum with tie and continuity corrections')
  }))
  rank$p_BH <- p.adjust(rank$p_value,'BH')
  rank$adjustment_family <- 'Three disease comparisons separately within this immune endpoint'
  rank_rows[[endpoint]] <- rank
}
for(name in c('donor_rows','group_rows','global_rows','pair_rows','kw_rows','rank_rows')) {
  x <- do.call(rbind,get(name));rownames(x)<-NULL
  file_name <- switch(name,donor_rows='donor_means',group_rows='group_means',
    global_rows='welch_omnibus',pair_rows='welch_pairwise',kw_rows='kruskal_wallis',rank_rows='wilcoxon_pairwise')
  save_table(x,file_name)
}
writeLines(c(
  'Immune measurements in islets without beta cells, 2026-11-05.',
  paste('Input:',input),
  'The owner approved comparing both core/(core+peri) immune fraction and core immune-cell density across ND, Aab+, and T1D.',
  'All 353 existing eligible physical islets with n_beta_core == 0 are retained; no new threshold or eligibility exclusion is applied.',
  'Immune fraction is n_immune_core / (n_immune_core + n_immune_peri), stored as a fraction from 0 to 1.',
  'Core immune density is n_immune_core / core area in mm2, stored as cells/mm2.',
  'For each endpoint, each donor contributes the arithmetic mean of its per-islet values. These are not ratios of pooled counts or areas.',
  'Group means weight the available donors equally: ND 5 donors/14 islets, Aab+ 7/101, T1D 6/238.',
  'ND donors with no beta-cell-absent islets have no measurement in this subset and are not assigned zero.',
  'No slope model or covariate adjustment is used for these direct comparisons of immune endpoints.',
  'Welch one-way ANOVA compares all three disease groups. Omnibus p values are unadjusted and separate from the original ten-hypothesis family.',
  'Pairwise comparisons use two-sided Welch t tests with BH adjustment over the three disease comparisons separately for each endpoint.',
  'Group means and first-minus-second group differences have individual 95% t confidence intervals, not multiplicity-adjusted intervals.',
  'Kruskal-Wallis and pairwise Wilcoxon rank-sum tests are retained as rank-based comparators; tied samples use tie and continuity corrections.',
  'No biological interpretation or Prism export is included.'
),file.path(stat_dir,'methods.txt'))
print(do.call(rbind,global_rows));print(do.call(rbind,kw_rows));print(do.call(rbind,pair_rows))
