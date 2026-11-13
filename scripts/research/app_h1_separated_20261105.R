#!/usr/bin/env Rscript
# Repeat the accepted H1 donor-slope comparisons separately by physical object class.
# This reads the existing eligible H1 objects and does not modify app data or prior results.
options(warn = 1)
input <- 'output/app_hypotheses_20261104/h1_h4/data/h1_analysis_objects.csv'
base <- 'output/h1_separated_20261105'
data_dir <- file.path(base, 'data')
stat_dir <- file.path(base, 'statistics')
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(stat_dir, recursive = TRUE, showWarnings = FALSE)
groups <- c('ND', 'Aab+', 'T1D')
classes <- c('Islet', 'EndocrineCluster')
controls <- c('log_area', 'log_area_ratio', 'log_nearby', 'log_field')
exposure <- 'immune_localization_fraction'
response <- 'beta_density_mm2'
raw <- read.csv(input, colClasses = c(case_id = 'character'))
stopifnot(nrow(raw) == 3639L, !anyDuplicated(raw$islet_id),
          setequal(unique(raw$object_class), classes),
          sum(raw$object_class == 'Islet') == 1219L,
          sum(raw$object_class == 'EndocrineCluster') == 2420L,
          length(unique(raw$case_id)) == 20L,
          all(complete.cases(raw[, c(exposure, response, controls)])))
write_table <- function(x, name, directory = stat_dir) {
  write.csv(x, file.path(directory, paste0(name, '.csv')), row.names = FALSE, na = '')
}
within_z <- function(x, g) ave(x, g, FUN = function(z) {
  s <- sd(z)
  if (is.finite(s) && s > 1e-12) (z - mean(z))/s else rep(0, length(z))
})
donor_results <- list()
scale_results <- list()
group_results <- list()
welch_global <- list()
welch_pairwise <- list()
kw_global <- list()
rank_pairwise <- list()
conditional_results <- list()
counts <- list()
model_inputs <- list()

for (object_type in classes) {
  slug <- if (object_type == 'Islet') 'islet' else 'endocrine_cluster'
  d <- raw[raw$object_class == object_type, ]
  write_table(d, paste0('h1_', slug, '_objects'), data_dir)
  d$donor_status <- factor(d$donor_status, levels = groups)
  d$case_id <- factor(d$case_id)
  d$response_z <- as.numeric(scale(d[[response]]))
  d$exposure_z <- within_z(d[[exposure]], d$case_id)
  for (v in controls) d[[paste0(v, '_z')]] <- within_z(d[[v]], d$case_id)
  model_inputs[[object_type]] <- d
  scale_rows <- list(data.frame(object_class = object_type, case_id = NA_character_,
                                variable = response, scope = 'All eligible objects of this class',
                                n = nrow(d), mean = mean(d[[response]]), sd = sd(d[[response]])))
  donor_rows <- lapply(levels(d$case_id), function(id) {
    a <- droplevels(d[d$case_id == id, ])
    zvars <- paste0(controls, '_z')
    active_controls <- zvars[vapply(zvars, function(v) sd(a[[v]]) > 0, logical(1))]
    eq <- reformulate(c('exposure_z', active_controls), response = 'response_z')
    fit <- lm(eq, data = a)
    fit_warnings <- character()
    capture_warning <- function(w) {
      fit_warnings <<- c(fit_warnings, conditionMessage(w))
      invokeRestart('muffleWarning')
    }
    bt <- withCallingHandlers(coef(summary(fit)), warning = capture_warning)
    has_exposure <- 'exposure_z' %in% rownames(bt)
    estimable <- has_exposure && df.residual(fit) > 0 && fit$rank == ncol(model.matrix(fit))
    if (estimable) {
      b <- bt['exposure_z', ]
      ci <- withCallingHandlers(confint(fit, 'exposure_z'), warning = capture_warning)
      reason <- ''
    } else {
      b <- rep(NA_real_, 4)
      ci <- c(NA_real_, NA_real_)
      reason <- paste(c(if (!has_exposure) 'Exposure coefficient unavailable',
                        if (df.residual(fit) <= 0) 'No residual degrees of freedom',
                        if (fit$rank != ncol(model.matrix(fit))) 'Rank-deficient model'), collapse = ' | ')
    }
    data.frame(object_class = object_type, case_id = id,
               donor_status = as.character(a$donor_status[1]), n_objects = nrow(a),
               standardized_beta = b[1], SE = b[2], lower = ci[1], upper = ci[2],
               p_value = b[4], residual_df = df.residual(fit), model_rank = fit$rank,
               estimable = estimable, reason = reason,
               constant_response = sd(a[[response]]) == 0,
               response_sd_raw = sd(a[[response]]), residual_sd = sigma(fit),
               fit_warnings = paste(unique(fit_warnings), collapse = ' | '),
               formula = deparse1(eq))
  })
  donor <- do.call(rbind, donor_rows)
  stopifnot(nrow(donor) == 20L, !anyDuplicated(donor$case_id))
  donor_results[[object_type]] <- donor
  for (id in levels(d$case_id)) for (v in c(exposure, controls)) {
    values <- d[d$case_id == id, v]
    scale_rows[[length(scale_rows) + 1L]] <- data.frame(
      object_class = object_type, case_id = id, variable = v,
      scope = 'Within donor and object class', n = length(values),
      mean = mean(values), sd = sd(values))
  }
  scale_results[[object_type]] <- do.call(rbind, scale_rows)
  valid <- donor[donor$estimable & is.finite(donor$standardized_beta), ]
  valid$donor_status <- factor(valid$donor_status, levels = groups)
  stopifnot(all(table(valid$donor_status) >= 2))
  slopes <- split(valid$standardized_beta, valid$donor_status)
  group_results[[object_type]] <- do.call(rbind, lapply(groups, function(g) {
    x <- slopes[[g]]
    n <- length(x)
    se <- sd(x)/sqrt(n)
    margin <- qt(.975, n-1) * se
    z <- valid[valid$donor_status == g, ]
    data.frame(object_class = object_type, donor_status = g, n_donors = n,
               n_objects = sum(z$n_objects), mean = mean(x), sd = sd(x),
               SE = se, df = n-1, lower = mean(x)-margin, upper = mean(x)+margin)
  }))
  test <- oneway.test(standardized_beta ~ donor_status, data = valid, var.equal = FALSE)
  welch_global[[object_type]] <- data.frame(
    object_class = object_type, test = "Welch's one-way ANOVA",
    n_donors = nrow(valid), n_objects = sum(valid$n_objects), F = unname(test$statistic),
    df_num = unname(test$parameter[1]), df_den = unname(test$parameter[2]), p_value = test$p.value)
  pw <- do.call(rbind, lapply(combn(groups, 2, simplify = FALSE), function(pair) {
    x <- slopes[[pair[1]]]
    y <- slopes[[pair[2]]]
    fit <- t.test(x, y, alternative = 'two.sided', paired = FALSE, var.equal = FALSE)
    data.frame(object_class = object_type, group_1 = pair[1], group_2 = pair[2],
               n_1 = length(x), n_2 = length(y), mean_difference = mean(x)-mean(y),
               SE = fit$stderr, df = unname(fit$parameter), t = unname(fit$statistic),
               lower = unname(fit$conf.int[1]), upper = unname(fit$conf.int[2]),
               p_value = fit$p.value)
  }))
  pw$p_BH <- p.adjust(pw$p_value, 'BH')
  pw$adjustment_family <- 'Three disease comparisons within this physical object class'
  welch_pairwise[[object_type]] <- pw
  kw <- kruskal.test(standardized_beta ~ donor_status, data = valid)
  kw_global[[object_type]] <- data.frame(
    object_class = object_type, test = 'Kruskal-Wallis on individually adjusted donor coefficients',
    n_donors = nrow(valid), n_objects = sum(valid$n_objects), statistic = unname(kw$statistic),
    df = unname(kw$parameter), p_value = kw$p.value)
  rp <- do.call(rbind, lapply(combn(groups, 2, simplify = FALSE), function(pair) {
    x <- slopes[[pair[1]]]
    y <- slopes[[pair[2]]]
    fit <- wilcox.test(x, y, exact = anyDuplicated(c(x, y)) == 0, correct = TRUE)
    data.frame(object_class = object_type, group_1 = pair[1], group_2 = pair[2],
               n_1 = length(x), n_2 = length(y), statistic = unname(fit$statistic), p_value = fit$p.value)
  }))
  rp$p_BH <- p.adjust(rp$p_value, 'BH')
  rp$adjustment_family <- 'Three disease comparisons within this physical object class'
  rank_pairwise[[object_type]] <- rp
  cr <- do.call(rbind, lapply(groups, function(g) {
    x <- slopes[[g]]
    fit <- t.test(x, mu = 0)
    z <- valid[valid$donor_status == g, ]
    data.frame(object_class = object_type, donor_status = g, n_donors = length(x),
               n_objects = sum(z$n_objects), estimate = mean(x), SE = sd(x)/sqrt(length(x)),
               t = unname(fit$statistic), df = unname(fit$parameter),
               lower = unname(fit$conf.int[1]), upper = unname(fit$conf.int[2]),
               p_value = fit$p.value, method = 'Equal-donor mean adjusted coefficient; one-sample t test')
  }))
  cr$p_BH <- p.adjust(cr$p_value, 'BH')
  cr$adjustment_family <- 'Three disease-specific one-sample tests within this physical object class'
  conditional_results[[object_type]] <- cr
  counts[[object_type]] <- do.call(rbind, lapply(groups, function(g) {
    z <- donor[donor$donor_status == g, ]
    data.frame(object_class = object_type, donor_status = g, n_objects = sum(z$n_objects),
               n_donors = nrow(z), estimable_donors = sum(z$estimable),
               min_objects_per_donor = min(z$n_objects), max_objects_per_donor = max(z$n_objects))
  }))
}
for (name in c('donor_results', 'scale_results', 'group_results', 'welch_global',
               'welch_pairwise', 'kw_global', 'rank_pairwise', 'conditional_results', 'counts')) {
  x <- do.call(rbind, get(name))
  rownames(x) <- NULL
  out_name <- switch(name, donor_results = 'h1_donor_coefficients',
                     scale_results = 'h1_scaling', group_results = 'h1_group_means',
                     welch_global = 'h1_welch_omnibus', welch_pairwise = 'h1_welch_pairwise',
                     kw_global = 'h1_kruskal_wallis', rank_pairwise = 'h1_wilcoxon_pairwise',
                     conditional_results = 'h1_conditional_slopes', counts = 'h1_counts')
  write_table(x, out_name)
}
modeled <- do.call(rbind, model_inputs)
rownames(modeled) <- NULL
stopifnot(nrow(modeled) == nrow(raw), setequal(modeled$islet_id, raw$islet_id),
          !anyDuplicated(modeled$islet_id))
write_table(modeled, 'h1_modeled_objects', data_dir)
writeLines(c(
  'H1 repeat by physical object class, 2026-11-05.',
  paste('Input:', input),
  'Original eligible input rows are partitioned without additional exclusions.',
  'Response is beta_density_mm2, standardized across all included objects within each physical object class.',
  'Exposure is immune_localization_fraction, standardized within donor and physical object class.',
  'Controls are log_area, log_area_ratio, log_nearby and log_field, standardized within donor and class.',
  'Physical object class is constant within each fit and therefore omitted as a covariate.',
  'Each donor contributes one adjusted slope to its disease group, regardless of object count.',
  'Group intervals and pairwise confidence intervals are individual 95% t intervals.',
  'Welch and rank pairwise p-values are BH-adjusted across three disease comparisons separately within each physical class.',
  'One-sample t-test p-values are BH-adjusted across the three disease states separately within each physical class.',
  'Omnibus p-values are unadjusted and are not inserted into the original ten-hypothesis family.',
  'Standardization is repeated within class, so standardized slope magnitudes are relative to each class-specific scale.',
  'Donor 6563 has constant zero beta-cell density among its 46 eligible Islets. Its numerical slope is effectively zero and is retained under the existing full-rank, positive-residual-degrees-of-freedom rule. The constant response and essentially-perfect-fit warnings are recorded in the donor coefficient table.',
  'No test of an islet-versus-cluster difference is performed.'
), file.path(stat_dir, 'methods.txt'))
print(do.call(rbind, welch_global))
print(do.call(rbind, kw_global))
print(do.call(rbind, welch_pairwise))
print(do.call(rbind, conditional_results))
cat('Estimable donor models:', sum(do.call(rbind, donor_results)$estimable), 'of 40\n')
