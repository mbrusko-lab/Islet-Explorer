#!/usr/bin/env Rscript
# Repeat the existing H1 donor-slope method for islets split by beta-cell presence.
options(warn = 1)
input <- 'output/h1_separated_20261105/data/h1_islet_objects.csv'
base <- 'output/h1_beta_subsets_20261105'
data_dir <- file.path(base, 'data')
stat_dir <- file.path(base, 'statistics')
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(stat_dir, recursive = TRUE, showWarnings = FALSE)
groups <- c('ND', 'Aab+', 'T1D')
subsets <- c('beta_positive', 'beta_absent')
controls <- c('log_area', 'log_area_ratio', 'log_nearby', 'log_field')
exposure <- 'immune_localization_fraction'
response <- 'beta_density_mm2'
raw <- read.csv(input, colClasses = c(case_id = 'character'))
stopifnot(nrow(raw) == 1219L, !anyDuplicated(raw$islet_id),
          all(raw$object_class == 'Islet'), length(unique(raw$case_id)) == 20L,
          all(complete.cases(raw[, c(exposure, response, controls, 'n_beta_core')])),
          all((raw$n_beta_core == 0) == (raw[[response]] == 0)))
raw$beta_subset <- ifelse(raw$n_beta_core >= 1, subsets[1], subsets[2])
cohort <- unique(raw[, c('case_id', 'donor_status')])
cohort <- cohort[order(cohort$case_id), ]
write_table <- function(x, name, directory = stat_dir) {
  write.csv(x, file.path(directory, paste0(name, '.csv')), row.names = FALSE, na = '')
}
within_z <- function(x, g) ave(x, g, FUN = function(z) {
  s <- sd(z)
  if (is.finite(s) && s > 1e-12) (z - mean(z))/s else rep(0, length(z))
})
donor_results <- list(); scale_results <- list(); group_results <- list()
welch_global <- list(); welch_pairwise <- list(); kw_global <- list()
rank_pairwise <- list(); conditional_results <- list(); counts <- list()
model_inputs <- list(); status_rows <- list()

for (subset in subsets) {
  slug <- subset
  d <- raw[raw$beta_subset == subset, ]
  write_table(d, paste0('h1_', slug, '_objects'), data_dir)
  d$donor_status <- factor(d$donor_status, levels = groups)
  d$case_id <- factor(d$case_id)
  response_sd <- sd(d[[response]])
  response_variable <- is.finite(response_sd) && response_sd > 0
  d$response_z <- if (response_variable) as.numeric(scale(d[[response]])) else NA_real_
  d$exposure_z <- within_z(d[[exposure]], d$case_id)
  for (v in controls) d[[paste0(v, '_z')]] <- within_z(d[[v]], d$case_id)
  model_inputs[[subset]] <- d
  scale_rows <- list(data.frame(beta_subset = subset, case_id = NA_character_, variable = response,
                               scope = 'All eligible islets within this beta-cell subset',
                               n = nrow(d), mean = mean(d[[response]]), sd = response_sd))
  eq <- reformulate(c('exposure_z', paste0(controls, '_z')), response = 'response_z')
  donor_rows <- lapply(seq_len(nrow(cohort)), function(i) {
    id <- cohort$case_id[i]
    a <- droplevels(d[as.character(d$case_id) == id, ])
    n <- nrow(a)
    rank <- if (n) qr(cbind(1, as.matrix(a[, c('exposure_z', paste0(controls, '_z'))])))$rank else NA_integer_
    residual_df <- if (n) n-rank else NA_integer_
    b <- rep(NA_real_, 4); ci <- c(NA_real_, NA_real_)
    fit_warnings <- character(); residual_sd <- NA_real_
    estimable <- n > 0 && response_variable && rank == 6L && residual_df > 0
    reason <- if (!n) 'No eligible islets in this beta-cell subset' else if (!response_variable)
      'Beta-cell density is identically zero throughout this subset; standardized response and association unavailable' else
      paste(c(if (rank != 6L) 'Rank-deficient six-parameter model',
              if (residual_df <= 0) 'No residual degrees of freedom'), collapse = ' | ')
    if (estimable) {
      capture_warning <- function(w) {
        fit_warnings <<- c(fit_warnings, conditionMessage(w))
        invokeRestart('muffleWarning')
      }
      fit <- lm(eq, data = a)
      bt <- withCallingHandlers(coef(summary(fit)), warning = capture_warning)
      stopifnot('exposure_z' %in% rownames(bt), fit$rank == 6L, df.residual(fit) > 0)
      b <- bt['exposure_z', ]
      ci <- withCallingHandlers(confint(fit, 'exposure_z'), warning = capture_warning)
      residual_sd <- sigma(fit)
    }
    data.frame(beta_subset = subset, case_id = id, donor_status = cohort$donor_status[i],
               n_objects = n, standardized_beta = b[1], SE = b[2], lower = ci[1], upper = ci[2],
               p_value = b[4], residual_df = residual_df, model_rank = rank, model_parameters = 6L,
               estimable = estimable, reason = reason, subset_response_variable = response_variable,
               response_sd_raw = if (n > 1L) sd(a[[response]]) else NA_real_,
               residual_sd = residual_sd, fit_warnings = paste(unique(fit_warnings), collapse = ' | '),
               formula = deparse1(eq))
  })
  donor <- do.call(rbind, donor_rows)
  stopifnot(nrow(donor) == 20L, !anyDuplicated(donor$case_id), sum(donor$n_objects) == nrow(d))
  donor_results[[subset]] <- donor
  for (id in levels(d$case_id)) for (v in c(exposure, controls)) {
    values <- d[as.character(d$case_id) == id, v]
    scale_rows[[length(scale_rows)+1L]] <- data.frame(beta_subset = subset, case_id = id,
      variable = v, scope = 'Within donor and beta-cell subset', n = length(values),
      mean = mean(values), sd = sd(values))
  }
  scale_results[[subset]] <- do.call(rbind, scale_rows)
  valid <- donor[donor$estimable & is.finite(donor$standardized_beta), ]
  valid$donor_status <- factor(valid$donor_status, levels = groups)
  counts[[subset]] <- do.call(rbind, lapply(groups, function(g) {
    z <- donor[donor$donor_status == g, ]
    data.frame(beta_subset = subset, donor_status = g, n_objects = sum(z$n_objects),
               n_cohort_donors = nrow(z), n_donors_present = sum(z$n_objects > 0),
               n_estimable_donors = sum(z$estimable), n_objects_estimable = sum(z$n_objects[z$estimable]),
               n_objects_unestimable = sum(z$n_objects[!z$estimable]))
  }))
  enough <- response_variable && all(table(valid$donor_status) >= 2L)
  status <- if (enough) 'estimated from estimable donor slopes' else 'not estimable'
  reason <- if (!response_variable) 'Identically zero beta-cell density; no response variation' else
    if (!enough) 'Fewer than two estimable donor slopes in a disease group' else ''
  status_rows[[subset]] <- data.frame(beta_subset = subset, n_objects = nrow(d),
    n_donors_present = sum(donor$n_objects > 0), n_estimable_donors = nrow(valid),
    n_objects_estimable = sum(valid$n_objects), response_mean = mean(d[[response]]),
    response_sd = response_sd, status = status, reason = reason)
  slopes <- split(valid$standardized_beta, valid$donor_status)
  group_results[[subset]] <- do.call(rbind, lapply(groups, function(g) {
    x <- slopes[[g]]; n <- length(x); z <- valid[valid$donor_status == g, ]
    estimate <- if (n) mean(x) else NA_real_
    se <- if (n > 1L) sd(x)/sqrt(n) else NA_real_
    margin <- if (n > 1L) qt(.975, n-1)*se else NA_real_
    data.frame(beta_subset = subset, donor_status = g, n_donors = n, n_objects = sum(z$n_objects),
      n_donors_available = sum(donor$donor_status == g & donor$n_objects > 0),
      n_objects_available = sum(donor$n_objects[donor$donor_status == g]), mean = estimate,
      sd = if (n > 1L) sd(x) else NA_real_, SE = se, df = if (n > 1L) n-1L else NA_integer_,
      lower = estimate-margin, upper = estimate+margin, status = if (n > 1L) 'estimated' else 'not estimable')
  }))
  w <- if (enough) oneway.test(standardized_beta ~ donor_status, valid, var.equal = FALSE) else NULL
  welch_global[[subset]] <- data.frame(beta_subset = subset, test = "Welch's one-way ANOVA",
    n_donors = nrow(valid), n_objects = sum(valid$n_objects), n_donors_available = sum(donor$n_objects > 0),
    n_objects_available = nrow(d), F = if (enough) unname(w$statistic) else NA_real_,
    df_num = if (enough) unname(w$parameter[1]) else NA_real_,
    df_den = if (enough) unname(w$parameter[2]) else NA_real_,
    p_value = if (enough) w$p.value else NA_real_, status = status, reason = reason)
  k <- if (enough) kruskal.test(standardized_beta ~ donor_status, valid) else NULL
  kw_global[[subset]] <- data.frame(beta_subset = subset,
    test = 'Kruskal-Wallis on individually adjusted donor coefficients', n_donors = nrow(valid),
    n_objects = sum(valid$n_objects), statistic = if (enough) unname(k$statistic) else NA_real_,
    df = if (enough) unname(k$parameter) else NA_real_, p_value = if (enough) k$p.value else NA_real_,
    status = status, reason = reason)
  pw <- do.call(rbind, lapply(combn(groups, 2, simplify = FALSE), function(pair) {
    x <- slopes[[pair[1]]]; y <- slopes[[pair[2]]]
    available <- length(x) > 1L && length(y) > 1L
    t <- if (available) t.test(x, y, var.equal = FALSE, paired = FALSE, alternative = 'two.sided') else NULL
    data.frame(beta_subset = subset, group_1 = pair[1], group_2 = pair[2], n_1 = length(x), n_2 = length(y),
      mean_difference = if (available) mean(x)-mean(y) else NA_real_,
      SE = if (available) t$stderr else NA_real_, df = if (available) unname(t$parameter) else NA_real_,
      t = if (available) unname(t$statistic) else NA_real_,
      lower = if (available) unname(t$conf.int[1]) else NA_real_,
      upper = if (available) unname(t$conf.int[2]) else NA_real_,
      p_value = if (available) t$p.value else NA_real_, status = if (available) 'estimated' else 'not estimable')
  }))
  pw$p_BH <- p.adjust(pw$p_value, 'BH')
  pw$adjustment_family <- 'Three disease comparisons within this beta-cell subset'
  welch_pairwise[[subset]] <- pw
  rp <- do.call(rbind, lapply(combn(groups, 2, simplify = FALSE), function(pair) {
    x <- slopes[[pair[1]]]; y <- slopes[[pair[2]]]
    available <- length(x) > 1L && length(y) > 1L
    w <- if (available) wilcox.test(x, y, exact = anyDuplicated(c(x,y)) == 0, correct = TRUE) else NULL
    data.frame(beta_subset = subset, group_1 = pair[1], group_2 = pair[2], n_1 = length(x), n_2 = length(y),
      statistic = if (available) unname(w$statistic) else NA_real_,
      p_value = if (available) w$p.value else NA_real_, status = if (available) 'estimated' else 'not estimable')
  }))
  rp$p_BH <- p.adjust(rp$p_value, 'BH')
  rp$adjustment_family <- 'Three disease comparisons within this beta-cell subset'
  rank_pairwise[[subset]] <- rp
  cr <- do.call(rbind, lapply(groups, function(g) {
    x <- slopes[[g]]; z <- valid[valid$donor_status == g, ]; available <- length(x) > 1L
    t <- if (available) t.test(x, mu = 0) else NULL
    data.frame(beta_subset = subset, donor_status = g, n_donors = length(x), n_objects = sum(z$n_objects),
      estimate = if (available) mean(x) else NA_real_, SE = if (available) sd(x)/sqrt(length(x)) else NA_real_,
      t = if (available) unname(t$statistic) else NA_real_, df = if (available) unname(t$parameter) else NA_real_,
      lower = if (available) unname(t$conf.int[1]) else NA_real_, upper = if (available) unname(t$conf.int[2]) else NA_real_,
      p_value = if (available) t$p.value else NA_real_, status = if (available) 'estimated' else 'not estimable',
      method = 'Equal-donor mean adjusted coefficient; one-sample t test')
  }))
  cr$p_BH <- p.adjust(cr$p_value, 'BH')
  cr$adjustment_family <- 'Three disease-specific one-sample tests within this beta-cell subset'
  conditional_results[[subset]] <- cr
}

for (name in c('donor_results', 'scale_results', 'group_results', 'welch_global', 'welch_pairwise',
               'kw_global', 'rank_pairwise', 'conditional_results', 'counts', 'status_rows')) {
  x <- do.call(rbind, get(name)); rownames(x) <- NULL
  out_name <- switch(name, donor_results = 'h1_donor_coefficients', scale_results = 'h1_scaling',
    group_results = 'h1_group_means', welch_global = 'h1_welch_omnibus', welch_pairwise = 'h1_welch_pairwise',
    kw_global = 'h1_kruskal_wallis', rank_pairwise = 'h1_wilcoxon_pairwise',
    conditional_results = 'h1_conditional_slopes', counts = 'h1_counts', status_rows = 'h1_estimation_status')
  write_table(x, out_name)
}
modeled <- do.call(rbind, model_inputs); rownames(modeled) <- NULL
stopifnot(nrow(modeled) == 1219L, !anyDuplicated(modeled$islet_id), setequal(modeled$islet_id, raw$islet_id))
write_table(modeled, 'h1_modeled_objects', data_dir)
write_table(do.call(rbind, donor_results)[, c('beta_subset','case_id','donor_status','n_objects','estimable','reason')],
            'h1_donor_availability')
writeLines(c(
  'H1 repeat by beta-cell presence among physical Islets only, 2026-11-05.',
  paste('Input:', input),
  'The 1,219 previously eligible Islets are partitioned into 866 with at least one beta cell and 353 with none.',
  'Original geometric, acquisition-edge and nearby-immune eligibility rules remain unchanged.',
  'Response is beta_density_mm2, standardized across included islets within each beta-cell subset when variance is nonzero.',
  'Exposure is immune_localization_fraction, standardized within donor and beta-cell subset.',
  'The existing controls are log_area, log_area_ratio, log_nearby and log_field, standardized within donor and subset.',
  'Every donor model retains the intercept, exposure and all four controls (six parameters).',
  'An adjusted donor slope requires a full-rank model and positive residual degrees of freedom, as in the previous analysis.',
  'All 20 cohort donors are represented in the availability table, including donors with no islets in a subset.',
  'In the beta-containing subset, donors 6550 and 6551 have four islets each and cannot support the six-parameter donor model; donor 6563 has no beta-containing islets.',
  'The beta-containing disease comparisons therefore use 7 ND, 7 Aab+ and 3 T1D donor slopes, representing 858 of 866 islets. All 866 remain in the raw measurement data and plots.',
  'All 353 beta-absent islets have beta_density_mm2 exactly zero. Standardized response, association slopes, and tests of those slopes are unavailable; they are not replaced with zero coefficients or p=1.',
  'Each estimable donor contributes one adjusted slope to its disease group, regardless of object count.',
  'Group and pairwise intervals are individual 95% t confidence intervals.',
  'Pairwise Welch and Wilcoxon p-values are BH-adjusted across the three disease comparisons within each subset.',
  'One-sample t-test p-values are BH-adjusted across the three disease states within each subset.',
  'Omnibus p-values are unadjusted and are not inserted into the original ten-hypothesis family.',
  'No alternative endpoint, reduced-covariate model, new trajectory fit or biological interpretation is introduced.',
  'No GraphPad Prism export is created; exports await approval of results.'
), file.path(stat_dir, 'methods.txt'))
print(do.call(rbind, status_rows))
print(do.call(rbind, welch_global))
print(do.call(rbind, kw_global))
print(do.call(rbind, welch_pairwise))
print(do.call(rbind, conditional_results))
