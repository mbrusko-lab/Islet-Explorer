#!/usr/bin/env Rscript
# Additional H1 comparison of independent donor mean slopes by disease state.
statistics_dir <- "output/app_hypotheses_20261104/h1_h4/statistics"
input <- file.path(statistics_dir, "h1_primary_donor_coefficients.csv")
donors <- read.csv(input, colClasses = c(case_id = "character"))
groups <- c("ND", "Aab+", "T1D")
donors$donor_status <- factor(donors$donor_status, levels = groups)
stopifnot(nrow(donors) == 20L, !anyNA(donors$case_id),
          !anyDuplicated(donors$case_id), all(donors$estimable),
          all(is.finite(donors$standardized_beta)), !anyNA(donors$donor_status),
          all(as.integer(table(donors$donor_status)) == c(7L, 7L, 6L)))

# Every donor contributes one coefficient, regardless of its object count.
slopes <- split(donors$standardized_beta, donors$donor_status)
group_means <- do.call(rbind, lapply(groups, function(group) {
  values <- slopes[[group]]
  n <- length(values)
  estimate <- mean(values)
  sd_group <- sd(values)
  se <- sd_group / sqrt(n)
  df <- n - 1L
  margin <- qt(0.975, df) * se
  data.frame(donor_status = group, n_donors = n, mean = estimate,
             sd = sd_group, SE = se, df = df,
             lower = estimate - margin, upper = estimate + margin)
}))

global <- oneway.test(standardized_beta ~ donor_status, data = donors,
                      var.equal = FALSE)
omnibus <- data.frame(test = "Welch's one-way ANOVA", n_donors = nrow(donors),
                      F = unname(global$statistic),
                      df_num = unname(global$parameter[1]),
                      df_den = unname(global$parameter[2]), p_value = global$p.value)

pairwise <- do.call(rbind, lapply(combn(groups, 2, simplify = FALSE), function(pair) {
  x <- slopes[[pair[1]]]
  y <- slopes[[pair[2]]]
  comparison <- t.test(x, y, alternative = "two.sided", paired = FALSE,
                       var.equal = FALSE, conf.level = 0.95)
  data.frame(group_1 = pair[1], group_2 = pair[2], n_1 = length(x), n_2 = length(y),
             mean_difference = mean(x) - mean(y), SE = comparison$stderr,
             df = unname(comparison$parameter), t = unname(comparison$statistic),
             lower = unname(comparison$conf.int[1]), upper = unname(comparison$conf.int[2]),
             p_value = comparison$p.value)
}))
pairwise$p_BH <- p.adjust(pairwise$p_value, method = "BH")

for (name in c("omnibus", "pairwise", "group_means")) {
  write.csv(get(name), file.path(statistics_dir, paste0("h1_welch_", name, ".csv")),
            row.names = FALSE)
}
