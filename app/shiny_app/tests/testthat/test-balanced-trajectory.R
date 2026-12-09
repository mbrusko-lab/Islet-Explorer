# The registered balanced score on the Trajectory tab (R/balanced_trajectory.R) and the registered pseudotime and
# layout (R/paga_layout.R): donor-weighted bins, the fractions behind the registered feature tests, their labels,
# statistics text and provenance lines, on small synthetic tables. No data file is read.

.balanced_public_labels <- c(
  "Beta cell" = "Endocrine Beta", "Alpha cell" = "Endocrine Alpha", "Delta cell" = "Endocrine Delta",
  "CHGA+ hormone-negative" = "Endocrine CHGA⁺ hormone-negative", "CD8a Tcell" = "T Cell CD8a⁺",
  "CD4 Tcell" = "T Cell CD4⁺", "B cell" = "B Cell", "Macrophage_LGALS3+" = "Macrophage Gal3⁺",
  "Macrophage_LGALS3-" = "Macrophage Gal3⁻", "Acinar cell" = "Exocrine Acinar")

.balanced_env <- function() {
  env <- new.env(parent = globalenv())
  # phenotype_text() lives in 00_globals.R. This stand-in returns the public labels the tests name.
  env$phenotype_text <- function(x) {
    x <- as.character(x)
    known <- x %in% names(.balanced_public_labels)
    x[known] <- unname(.balanced_public_labels[x[known]])
    x
  }
  sys.source(.find_source("R/balanced_trajectory.R"), envir = env)
  env
}

.balanced_not_estimable <- "fewer than 10 subjects with at least 15 objects and 5 objects where the class is present"

# One registered feature result, as jsonlite reads a row of workbook_ready.json: a JSON null is a NULL element.
.balanced_feature <- function(feature, source_class, region, role, target, denominator, percent, n_donors, n_t1d,
                              r = NULL, same = NULL, p = NULL, q = NULL, reason = NULL) {
  list(feature = feature, source_class = source_class, region = region, role = role, target = target,
       denominator = denominator, percent_objects_present = percent, n_donors = n_donors, n_t1d_donors = n_t1d,
       estimable = is.null(reason), median_partial_r = r, n_donors_same_sign = same, p_value = p, q_value = q,
       reason_not_estimable = reason)
}

.balanced_ready <- function() {
  outside <- function(region) paste(region, "cells outside the five immune input classes")
  input <- function(source_class, column, half, direction) {
    list(source_class = source_class, column = column, half = half, direction = direction, reference_mean = 0)
  }
  list(
    method = "nd_reference_balanced_percentile", n_fitted = 2039L, n_donors = 20L,
    fitted_by_status = list(ND = 1167L, "Aab+" = 775L, T1D = 97L),
    reference = list(status = "ND", n_donors = 7L, n_objects = 1167L),
    inputs = list(input("Beta cell", "z_beta", "endocrine", -1L), input("Alpha cell", "z_alpha", "endocrine", 1L),
                  input("CD8a Tcell", "z_cd8a_t", "immune", 1L), input("B cell", "z_b", "immune", 1L)),
    feature_results = list(
      .balanced_feature("Acinar cell [intra]", "Acinar cell", "intra", "applicable", "score", outside("intra"),
                        29.671407552721924, 17L, 3L, 0.02681137799656176, 9L, 0.3778228759765625, 0.7265824538010818),
      .balanced_feature("Endothelium Lymphatic [intra]", "Endothelium Lymphatic", "intra", "applicable", "score",
                        outside("intra"), 0.5394801373222168, 0L, 0L, reason = .balanced_not_estimable),
      .balanced_feature("Acinar cell [peri]", "Acinar cell", "peri", "applicable", "score", outside("peri"),
                        98.92101029916626, 17L, 3L, -0.056162492254183384, 10L, 0.0983734130859375, 0.4536946614583333),
      .balanced_feature("Acinar cell [intra+peri]", "Acinar cell", "intra+peri", "applicable", "score",
                        outside("intra+peri"), 98.97008337420304, 17L, 3L, -0.10996371374931779, 11L, 0.023223876953125,
                        0.4536946614583333),
      .balanced_feature("Beta cell [input]", "Beta cell", "intra", "input", "score_immune", "typed intra endocrine cells",
                        100, 17L, 3L, 0.0016965070110956258, 9L, 1, 1),
      .balanced_feature("Alpha cell [input]", "Alpha cell", "intra", "input", "score_immune",
                        "typed intra endocrine cells", 50.07356547327121, 17L, 3L, -0.0032422296432798405, 10L,
                        0.8899688720703125, 1),
      .balanced_feature("CD8a Tcell [input]", "CD8a Tcell", "intra+peri", "input", "score_endocrine",
                        "all intra + peri cells", 22.314860225600786, 17L, 3L, -0.008858165659309608, 9L,
                        0.963226318359375, 1),
      .balanced_feature("B cell [input]", "B cell", "intra+peri", "input", "score_endocrine", "all intra + peri cells",
                        4.364884747425209, 5L, 2L, reason = .balanced_not_estimable)))
}

# Four objects of the served feature table. Object 3 has no typed intra endocrine cell and no peri cell, and all of
# its intra cells are immune input cells. All peri cells of object 4 are immune input cells.
.balanced_features_table <- function() {
  d <- data.frame(islet_id = c("6001_Islet_1", "6001_Cluster_2", "6002_Islet_3", "6002_Cluster_4"),
                  n_endocrine_core = c(10, 4, 0, 2), total_cells_core = c(20, 5, 3, 2),
                  total_cells_peri = c(30, 5, 0, 4), check.names = FALSE, stringsAsFactors = FALSE)
  counts <- list("Beta cell" = list(core = c(6, 1, 0, 2), peri = c(1, 0, 0, 0)),
                 "Acinar cell" = list(core = c(2, 0, 0, 0), peri = c(12, 2, 0, 0)),
                 "CD8a Tcell" = list(core = c(1, 0, 3, 0), peri = c(3, 0, 0, 2)),
                 "CD4 Tcell" = list(core = c(1, 0, 0, 0), peri = c(1, 1, 0, 1)),
                 "B cell" = list(core = c(0, 0, 0, 0), peri = c(1, 0, 0, 1)),
                 "Macrophage_LGALS3+" = list(core = c(1, 1, 0, 0), peri = c(2, 0, 0, 0)),
                 "Macrophage_LGALS3-" = list(core = c(1, 0, 0, 0), peri = c(3, 0, 0, 0)))
  for (class in names(counts)) {
    for (region in c("core", "peri")) d[[paste0("n_", region, "_", class)]] <- counts[[class]][[region]]
  }
  d
}

test_that("weighted shares give each subject the same influence and each group a row that sums to 1", {
  env <- .balanced_env()
  breaks <- seq(0, 1, length.out = 5)
  # ND: one donor has nine objects in the first bin, another has one object in the last bin. Each donor is half of
  # the ND weight. T1D: one donor with four objects in the two middle bins. No Aab+ object.
  pt <- c(rep(0.1, 9), 0.9, 0.3, 0.3, 0.6, 0.7)
  group <- c(rep("ND", 10), rep("T1D", 4))
  donor_weight <- c(rep(1 / 18, 9), 1 / 2, rep(1 / 4, 4))
  shares <- env$balanced_weighted_shares(pt, group, donor_weight, breaks, c("ND", "Aab+", "T1D"))
  expect_identical(dim(shares), c(3L, 4L))
  expect_identical(rownames(shares), c("ND", "Aab+", "T1D"))
  expect_equal(unname(shares["ND", ]), c(0.5, 0, 0, 0.5))
  expect_equal(unname(shares["T1D", ]), c(0, 0.5, 0.5, 0))
  expect_true(all(is.na(shares["Aab+", ])))
  expect_equal(unname(rowSums(shares[c("ND", "T1D"), ])), c(1, 1))
  # Counting objects gives the donor with nine objects nine times the influence of the other.
  expect_equal(unname(env$balanced_weighted_shares(pt, group, 1, breaks, "ND")["ND", ]), c(0.9, 0, 0, 0.1))
  # The bins are those of cut(include.lowest = TRUE): closed on the right, the lowest break in the first bin.
  edges <- env$balanced_weighted_shares(c(0, 0.25, 0.5, 1), rep("ND", 4), rep(1, 4), breaks, "ND")
  expect_equal(unname(edges["ND", ]), c(0.5, 0.25, 0, 0.25))
  # An object without a bin, a group or a weight is left out, and the row still sums to 1.
  partial <- env$balanced_weighted_shares(c(0.1, 0.9, NA, 2, 0.4, 0.4), c("ND", "ND", "ND", "ND", NA, "ND"),
                                          c(1, 3, 1, 1, 1, NA), breaks, "ND")
  expect_equal(unname(partial["ND", ]), c(0.25, 0, 0, 0.75))
})

test_that("weighted bin means weigh each object and leave a bin without weight missing", {
  env <- .balanced_env()
  breaks <- seq(0, 1, length.out = 5)
  pt <- c(0.1, 0.2, 0.6, 0.7, 0.7, 0.95)
  value <- c(1, 3, 10, 20, NA, 5)
  weight <- c(3, 1, 1, 1, 100, NA)
  means <- env$balanced_weighted_bin_means(pt, value, weight, breaks)
  expect_length(means, 4L)
  expect_null(names(means))
  expect_equal(means, c(1.5, NA, 15, NA))
  expect_identical(means[c(2, 4)], c(NA_real_, NA_real_))
  expect_equal(env$balanced_weighted_bin_means(pt, value, 1, breaks), c(2, NA, 15, 5))
})

test_that("feature values are the fractions of an input of each half and of an applicable class in each region", {
  env <- .balanced_env()
  ready <- .balanced_ready()
  features <- .balanced_features_table()
  expect_values <- function(id, numerator, denominator, value) {
    actual <- env$balanced_feature_values(id, ready, features)
    expect_identical(names(actual), c("islet_id", "value", "numerator", "denominator"))
    expect_identical(actual$islet_id, features$islet_id)
    expect_equal(actual$numerator, numerator)
    expect_equal(actual$denominator, denominator)
    expect_equal(actual$value, value)
    actual
  }
  # Endocrine input: intra count over the typed intra endocrine cells.
  beta <- expect_values("Beta cell [input]", c(6, 1, 0, 2), c(10, 4, 0, 2), c(60, 25, NA, 100))
  # Immune input: intra + peri count over all intra + peri cells.
  cd8 <- expect_values("CD8a Tcell [input]", c(4, 0, 3, 2), c(50, 10, 3, 6), 100 * c(4 / 50, 0, 1, 2 / 6))
  # Applicable class: its count in the region over the region's cells outside the five immune input classes.
  expect_values("Acinar cell [intra]", c(2, 0, 0, 0), c(16, 4, 0, 2), c(12.5, 0, NA, 0))
  expect_values("Acinar cell [peri]", c(12, 2, 0, 0), c(20, 4, 0, 0), c(60, 50, NA, NA))
  both <- expect_values("Acinar cell [intra+peri]", c(14, 2, 0, 0), c(36, 8, 0, 2), c(100 * 14 / 36, 25, NA, 0))
  expect_length(env$BALANCED_IMMUNE_INPUTS, 5L)

  # The half of an input is the registered one. Without the registered inputs it follows from the half-score the
  # input is tested against.
  no_inputs <- ready
  no_inputs$inputs <- NULL
  expect_identical(env$balanced_feature_values("Beta cell [input]", no_inputs, features), beta)
  expect_identical(env$balanced_feature_values("CD8a Tcell [input]", no_inputs, features), cd8)
  # The app serves the feature table as a data.table.
  if (requireNamespace("data.table", quietly = TRUE)) {
    expect_identical(env$balanced_feature_values("Acinar cell [intra+peri]", ready, data.table::as.data.table(features)),
                     both)
  }
  expect_null(env$balanced_feature_values("Stromal [peri]", ready, features))
  expect_null(env$balanced_feature_values(NA_character_, ready, features))
  expect_null(env$balanced_feature_values("Beta cell [input]", ready, NULL))
  expect_error(env$balanced_feature_values("Acinar cell [peri]", ready, features[names(features) != "n_peri_B cell"]),
               "n_peri_B cell", fixed = TRUE)
})

test_that("feature choices are grouped by role and region, keep the features that are not estimable and open on the beta input", {
  env <- .balanced_env()
  ready <- .balanced_ready()
  choices <- env$balanced_feature_choices(ready)
  expect_identical(names(choices), c("Inputs of the score", "Intra", "Peri (0–20 µm)", "Intra + peri (0–20 µm)"))
  expect_identical(choices[["Inputs of the score"]],
                   c("Endocrine Beta" = "Beta cell [input]", "Endocrine Alpha" = "Alpha cell [input]",
                     "T Cell CD8a⁺" = "CD8a Tcell [input]", "B Cell" = "B cell [input]"))
  expect_identical(choices[["Intra"]], c("Exocrine Acinar" = "Acinar cell [intra]",
                                         "Endothelium Lymphatic" = "Endothelium Lymphatic [intra]"))
  expect_identical(choices[["Peri (0–20 µm)"]], c("Exocrine Acinar" = "Acinar cell [peri]"))
  expect_identical(choices[["Intra + peri (0–20 µm)"]], c("Exocrine Acinar" = "Acinar cell [intra+peri]"))
  expect_setequal(unlist(choices, use.names = FALSE), vapply(ready$feature_results, `[[`, "", "feature"))
  expect_identical(env$balanced_feature_default(ready), "Beta cell [input]")
  # A heading with one feature is still an option group of a selectInput.
  if (requireNamespace("shiny", quietly = TRUE)) {
    html <- as.character(shiny::selectInput("feature", NULL, choices = choices,
                                            selected = env$balanced_feature_default(ready), selectize = FALSE))
    html <- gsub(">\\s+<", "><", html)
    expect_match(html, fixed = TRUE, paste0("<optgroup label=\"Peri (0–20 µm)\"><option value=\"Acinar cell [peri]\">",
                                            "Exocrine Acinar</option></optgroup>"))
    expect_match(html, "<option value=\"Beta cell [input]\" selected>Endocrine Beta</option>", fixed = TRUE)
  }

  # The beta input is the default wherever it stands among the choices. Without it the first choice is.
  alpha_first <- ready
  alpha_first$feature_results <- ready$feature_results[c(6, 1:5, 7:8)]
  expect_identical(unlist(env$balanced_feature_choices(alpha_first), use.names = FALSE)[1], "Alpha cell [input]")
  expect_identical(env$balanced_feature_default(alpha_first), "Beta cell [input]")
  without_beta <- ready
  without_beta$feature_results <- ready$feature_results[-5]
  expect_identical(env$balanced_feature_default(without_beta), "Alpha cell [input]")
  applicable <- ready
  applicable$feature_results <- ready$feature_results[1:4]
  expect_identical(names(env$balanced_feature_choices(applicable)), c("Intra", "Peri (0–20 µm)", "Intra + peri (0–20 µm)"))
  expect_identical(env$balanced_feature_default(applicable), "Acinar cell [intra]")
  expect_identical(env$balanced_feature_choices(list()), list())
  expect_null(env$balanced_feature_default(list()))

  expect_identical(env$balanced_feature_row("Acinar cell [peri]", ready), ready$feature_results[[3]])
  expect_null(env$balanced_feature_row("Acinar cell", ready))
  expect_null(env$balanced_feature_row(NULL, ready))
})

test_that("axis labels name the public class and its denominator in the public region words", {
  env <- .balanced_env()
  ready <- .balanced_ready()
  expect_identical(env$balanced_feature_axis_label("Acinar cell [peri]", ready),
                   "Exocrine Acinar (% of peri (0–20 µm) cells outside the five immune input classes)")
  expect_identical(env$balanced_feature_axis_label("Beta cell [input]", ready),
                   "Endocrine Beta (% of typed intra endocrine cells)")
  expect_identical(env$balanced_feature_axis_label("CD8a Tcell [input]", ready),
                   "T Cell CD8a⁺ (% of all intra + peri (0–20 µm) cells)")
  expect_identical(env$balanced_feature_axis_label("Acinar cell [intra]", ready),
                   "Exocrine Acinar (% of intra cells outside the five immune input classes)")
  expect_identical(env$balanced_feature_axis_label("Acinar cell [intra+peri]", ready),
                   "Exocrine Acinar (% of intra + peri (0–20 µm) cells outside the five immune input classes)")
  expect_null(env$balanced_feature_axis_label("Stromal [peri]", ready))
})

test_that("the statistics line gives the registered numbers of an applicable class, an input and a feature that is not estimable", {
  env <- .balanced_env()
  ready <- .balanced_ready()
  expect_identical(env$balanced_feature_statistics("Acinar cell [intra]", ready), paste0(
    "Within-subject partial correlation with the score, holding log cell count and log intra area: ",
    "median r = 0.03 over 17 subjects (3 T1D); same sign in 9; Wilcoxon signed-rank p = 0.38; ",
    "Benjamini–Hochberg q = 0.73. Present in 29.7% of objects."))
  expect_identical(env$balanced_feature_statistics("Beta cell [input]", ready), paste0(
    "Input of the score (endocrine half). Its trend along pseudotime is built in. ",
    "Against the immune half-score only: median r = 0.00 over 17 subjects (3 T1D); same sign in 9; ",
    "Wilcoxon signed-rank p = 1.0; Benjamini–Hochberg q = 1.0. Present in 100.0% of objects."))
  expect_identical(env$balanced_feature_statistics("CD8a Tcell [input]", ready), paste0(
    "Input of the score (immune half). Its trend along pseudotime is built in. ",
    "Against the endocrine half-score only: median r = -0.01 over 17 subjects (3 T1D); same sign in 9; ",
    "Wilcoxon signed-rank p = 0.96; Benjamini–Hochberg q = 1.0. Present in 22.3% of objects."))
  expect_identical(env$balanced_feature_statistics("Endothelium Lymphatic [intra]", ready), paste0(
    "Not estimable: ", .balanced_not_estimable, ". Present in 0.5% of objects."))
  expect_identical(env$balanced_feature_statistics("B cell [input]", ready), paste0(
    "Input of the score (immune half). Its trend along pseudotime is built in. ",
    "The test uses the endocrine half-score only. Not estimable: ", .balanced_not_estimable,
    ". Present in 4.4% of objects."))
  # A correlation that rounds to zero carries no sign. A p value keeps two significant figures down to 0.001.
  expect_match(env$balanced_feature_statistics("Alpha cell [input]", ready), "median r = 0.00 over", fixed = TRUE)
  expect_match(env$balanced_feature_statistics("Acinar cell [intra+peri]", ready), fixed = TRUE, paste0(
    "median r = -0.11 over 17 subjects (3 T1D); same sign in 11; Wilcoxon signed-rank p = 0.023; ",
    "Benjamini–Hochberg q = 0.45. Present in 99.0% of objects."))
  small <- ready
  small$feature_results[[1]]$p_value <- 2e-5
  small$feature_results[[1]]$q_value <- 6e-4
  expect_match(env$balanced_feature_statistics("Acinar cell [intra]", small),
               "Wilcoxon signed-rank p < 0.001; Benjamini–Hochberg q < 0.001.", fixed = TRUE)
  expect_identical(env$balanced_feature_statistics("Stromal [peri]", ready), "")
})

test_that("the feature table lists every registered result with the public label of its class", {
  env <- .balanced_env()
  ready <- .balanced_ready()
  table <- env$balanced_feature_table(ready)
  columns <- c("feature", "class", "region", "role", "target", "denominator", "percent_objects_present", "n_donors",
               "n_t1d_donors", "estimable", "median_partial_r", "n_donors_same_sign", "p_value", "q_value",
               "reason_not_estimable")
  expect_identical(names(table), columns)
  expect_identical(nrow(table), length(ready$feature_results))
  expect_identical(table$feature, vapply(ready$feature_results, `[[`, "", "feature"))
  expect_identical(table$class, c("Exocrine Acinar", "Endothelium Lymphatic", "Exocrine Acinar", "Exocrine Acinar",
                                  "Endocrine Beta", "Endocrine Alpha", "T Cell CD8a⁺", "B Cell"))
  expect_identical(table$region, c("intra", "intra", "peri (0–20 µm)", "intra + peri (0–20 µm)", "intra", "intra",
                                   "intra + peri (0–20 µm)", "intra + peri (0–20 µm)"))
  expect_identical(table$role, rep(c("applicable", "input"), each = 4))
  expect_identical(table$target, c(rep("score", 4), "score_immune", "score_immune", "score_endocrine", "score_endocrine"))
  expect_identical(table$denominator[c(3, 5, 7)], c("peri (0–20 µm) cells outside the five immune input classes",
                                                    "typed intra endocrine cells", "all intra + peri (0–20 µm) cells"))
  expect_identical(env$.balanced_public_regions(c("intra+peri cells outside the five immune input classes",
                                                  "intra cells", "peri", "intra + peri")),
                   c("intra + peri (0–20 µm) cells outside the five immune input classes", "intra cells",
                     "peri (0–20 µm)", "intra + peri (0–20 µm)"))
  expect_equal(table$percent_objects_present[c(1, 5)], c(29.671407552721924, 100))
  expect_identical(table$n_donors, c(17L, 0L, 17L, 17L, 17L, 17L, 17L, 5L))
  expect_identical(table$n_t1d_donors, c(3L, 0L, 3L, 3L, 3L, 3L, 3L, 2L))
  expect_identical(table$estimable, c(TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_equal(table$median_partial_r[1:2], c(0.02681137799656176, NA))
  expect_identical(table$n_donors_same_sign[1:2], c(9L, NA_integer_))
  expect_equal(table$p_value[c(1, 8)], c(0.3778228759765625, NA))
  expect_equal(table$q_value[c(1, 8)], c(0.7265824538010818, NA))
  expect_identical(table$reason_not_estimable[1:2], c(NA_character_, .balanced_not_estimable))
  empty <- env$balanced_feature_table(list())
  expect_identical(names(empty), columns)
  expect_identical(nrow(empty), 0L)

  # A reader that simplifies the JSON gives a data frame of results. The same choices, text and table follow.
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    simplified <- ready
    simplified$feature_results <- jsonlite::fromJSON(jsonlite::toJSON(ready$feature_results, auto_unbox = TRUE,
                                                                       null = "null", digits = NA))
    expect_true(is.data.frame(simplified$feature_results))
    expect_identical(env$balanced_feature_choices(simplified), env$balanced_feature_choices(ready))
    expect_equal(env$balanced_feature_table(simplified), table)
    for (id in table$feature) {
      expect_identical(env$balanced_feature_statistics(id, simplified), env$balanced_feature_statistics(id, ready))
      expect_identical(env$balanced_feature_axis_label(id, simplified), env$balanced_feature_axis_label(id, ready))
    }
  }
})

test_that("flag lines list the largest one-cell shift and the two flags of each object", {
  env <- .balanced_env()
  expect_identical(
    env$balanced_flag_lines(c(TRUE, FALSE, FALSE, TRUE), c(FALSE, TRUE, FALSE, TRUE), c(0.2189, NA, NaN, 0)),
    c("<br>Largest one-cell shift: 0.22<br>1–2 intra endocrine cells",
      "<br>Outside the ND size range",
      "",
      "<br>Largest one-cell shift: 0.00<br>1–2 intra endocrine cells<br>Outside the ND size range"))
  # The registered files write booleans as True / False.
  expect_identical(env$balanced_flag_lines(c("True", "False"), c("False", "True"), c("0.5", "")),
                   c("<br>Largest one-cell shift: 0.50<br>1–2 intra endocrine cells", "<br>Outside the ND size range"))
  expect_identical(env$balanced_flag_lines(NA, NA, NA), "")
  expect_identical(env$balanced_flag_lines(logical(), logical(), numeric()), character())
})

test_that("provenance lines state the method, the objects, the reference, the inputs and the limits of the ordering", {
  env <- .balanced_env()
  expect_identical(env$BALANCED_METHOD, "nd_reference_balanced_percentile")
  expect_identical(env$BALANCED_PT_SCALES, c("Subject-balanced percentile" = "percentile", "Score" = "score"))
  lines <- env$balanced_provenance(.balanced_ready())
  expect_identical(lines, c(
    "Method: nd_reference_balanced_percentile",
    "Objects: 2,039 with at least one typed intra β cell from 20 subjects (ND 1,167; Aab+ 775; T1D 97)",
    "Reference: 7 ND subjects (1,167 objects), equal weight per subject; an ND object is compared with the other ND subjects",
    paste0("Inputs: endocrine half, % of typed intra endocrine cells: Endocrine Beta (−1), Endocrine Alpha (+1); ",
           "immune half, % of all intra + peri (0–20 µm) cells: T Cell CD8a⁺ (+1), B Cell (+1); ",
           "at +1 a higher ND-referenced percentile raises the score, at −1 it lowers it"),
    "Pseudotime: subject-balanced percentile of the score; every subject is 1/20 of the axis; score 0 is the ND mean",
    "No root object. Cross-sectional ordering; chronology is unknown."))
  # A line whose counts are not registered is left out. The method and the limits are always stated.
  expect_identical(env$balanced_provenance(list()),
                   c("Method: nd_reference_balanced_percentile",
                     "No root object. Cross-sectional ordering; chronology is unknown."))
})

test_that("a data root without a registered analysis, or an empty selection, gives empty results and no error", {
  env <- .balanced_env()
  features <- .balanced_features_table()
  expect_identical(env$balanced_feature_choices(NULL), list())
  expect_null(env$balanced_feature_default(NULL))
  expect_null(env$balanced_feature_row("Beta cell [input]", NULL))
  expect_null(env$balanced_feature_values("Beta cell [input]", NULL, features))
  expect_null(env$balanced_feature_axis_label("Beta cell [input]", NULL))
  expect_identical(env$balanced_feature_statistics("Beta cell [input]", NULL), "")
  expect_identical(nrow(env$balanced_feature_table(NULL)), 0L)
  expect_identical(env$balanced_provenance(NULL), env$balanced_provenance(list()))
  ready <- .balanced_ready()
  for (id in list("", NA_character_, NULL, c("Beta cell [input]", "Alpha cell [input]"))) {
    expect_null(env$balanced_feature_row(id, ready))
    expect_null(env$balanced_feature_values(id, ready, features))
    expect_null(env$balanced_feature_axis_label(id, ready))
    expect_identical(env$balanced_feature_statistics(id, ready), "")
  }
})

# ---- The registered pseudotime and layout (R/paga_layout.R) ----

# workbook_default_graph() of the loader, as its contract describes it: one row per fitted object, and the display
# graph's clusters and positions when the layout is asked for. Three objects share a registered position.
.registered_graph <- function(layout) {
  d <- data.frame(islet_id = c("6001_Islet_1", "6001_Cluster_2", "6002_Islet_3", "6003_Islet_4", "6003_Islet_5"),
                  object_uuid = paste0("uuid-", 1:5), case_id = c("6001", "6001", "6002", "6003", "6003"),
                  donor_status = c("ND", "ND", "Aab+", "T1D", "T1D"), pseudotime = c(0.1, 0.4, 0.5, 0.8, 0.95),
                  score = c(-1, -0.2, 0, 0.7, 1.9), score_endocrine = c(-1.2, 0, 0.2, 0.9, 2),
                  score_immune = c(-0.8, -0.4, -0.2, 0.5, 1.8),
                  donor_weight = c(1 / 6, 1 / 6, 1 / 3, 1 / 6, 1 / 6), one_cell_shift = c(0.2, 0.1, 0, 0.3, 0.05),
                  few_endocrine_cells = c(TRUE, FALSE, FALSE, FALSE, TRUE),
                  outside_nd_size_range = c(FALSE, FALSE, FALSE, TRUE, FALSE), stringsAsFactors = FALSE)
  attributes <- list(method = "nd_reference_balanced_percentile", engine = "registered ND-referenced balanced score",
                     n_fitted = 5L, n_donors = 3L, registered_graph = TRUE)
  if (layout) {
    d$leiden <- c("0", "0", "1", "2", "2")
    d$fa_1 <- c(0, 0, 0, 5, 10)
    d$fa_2 <- c(2, 2, 2, 3, 5)
    d$total_cells_core <- c(12L, 3L, 40L, 7L, 2L)
    attributes <- c(attributes, list(n_clusters = 3L, layout_key = "X_draw_graph_fa", min_cells = 1, max_cells = Inf))
  }
  for (name in names(attributes)) attr(d, name) <- attributes[[name]]
  d
}

# R/paga_layout.R with a stand-in for the loader. A fit or a call across the python bridge stops the test.
.registered_env <- function(registered) {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/paga_layout.R"), envir = env)
  env$calls <- list()
  env$workbook_default_graph <- function(min_cells, max_cells, object_classes, layout = FALSE) {
    env$calls[[length(env$calls) + 1L]] <- list(min_cells = min_cells, max_cells = max_cells,
                                                object_classes = object_classes, layout = layout)
    registered(layout)
  }
  for (name in c("compute_scanpy_pseudotime", "compute_paga_layout", "paga_available", ".paga_module")) {
    assign(name, function(...) stop("the live engine must not run"), envir = env)
  }
  env
}

test_that("the registered pseudotime and layout are read without a fit, and no row of the layout is pinned", {
  env <- .registered_env(.registered_graph)
  axis <- env$trajectory_registered()
  expect_identical(axis, .registered_graph(FALSE))
  expect_identical(env$calls[[1]], list(min_cells = 1, max_cells = Inf, object_classes = NULL, layout = FALSE))
  registered <- .registered_graph(TRUE)
  expect_identical(env$trajectory_registered(layout = TRUE), registered)
  expect_identical(env$calls[[2]], list(min_cells = 1, max_cells = Inf, object_classes = NULL, layout = TRUE))

  expect_length(formals(env$paga_result), 0L)
  shown <- env$paga_result()
  expect_length(env$calls, 3L)
  expect_identical(names(shown), c(names(registered), "base_fa_1", "base_fa_2"))
  expect_identical(shown$islet_id, axis$islet_id)
  expect_identical(shown$pseudotime, axis$pseudotime)
  expect_identical(shown$base_fa_1, registered$fa_1)
  expect_identical(shown$base_fa_2, registered$fa_2)
  for (column in setdiff(names(registered), c("fa_1", "fa_2"))) expect_identical(shown[[column]], registered[[column]])
  for (name in c("method", "engine", "n_fitted", "n_donors", "registered_graph", "n_clusters", "layout_key",
                 "min_cells", "max_cells")) {
    expect_identical(attr(shown, name), attr(registered, name))
  }
  # fa_1 / fa_2 are the display positions. The three objects that share a registered position all move, the first
  # row included; the two isolated objects stay where they are registered.
  spread <- env$paga_display_positions(registered)
  expect_identical(shown$fa_1, spread$display_fa_1)
  expect_identical(shown$fa_2, spread$display_fa_2)
  move <- sqrt((shown$fa_1 - shown$base_fa_1)^2 + (shown$fa_2 - shown$base_fa_2)^2)
  expect_true(all(move[1:3] > 0))
  expect_equal(move[4:5], c(0, 0))
  expect_lte(max(move), 0.02 * diff(range(registered$fa_1)) + 1e-10)
  expect_false(anyDuplicated(shown[c("fa_1", "fa_2")]) > 0L)
})

test_that("the registered trajectory is NULL when no registered analysis is served", {
  env <- .registered_env(function(layout) NULL)
  expect_null(env$trajectory_registered())
  expect_null(env$trajectory_registered(layout = TRUE))
  expect_null(env$paga_result())
  expect_length(env$calls, 3L)
  # Without the loader there is nothing to read, and nothing is fitted in its place.
  rm("workbook_default_graph", envir = env)
  expect_false(exists("workbook_default_graph", envir = env, mode = "function"))
  expect_null(env$trajectory_registered())
  expect_null(env$trajectory_registered(layout = TRUE))
  expect_null(env$paga_result())
})

test_that("the registered accessors do not reach the live engine, which stays defined without a registered shortcut", {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/paga_layout.R"), envir = env)
  engine <- c("compute_scanpy_pseudotime", "compute_paga_layout", "paga_available", ".paga_module")
  for (name in c("trajectory_registered", "paga_result", "paga_display_positions")) {
    expect_false(any(engine %in% all.names(body(env[[name]]))))
  }
  for (name in c("compute_scanpy_pseudotime", "compute_paga_layout")) {
    expect_true(is.function(env[[name]]))
    expect_false(any(c("workbook_default_graph", "trajectory_registered") %in% all.names(body(env[[name]]))))
  }
  expect_false(exists("paga_gutter_callout", envir = env, inherits = FALSE))
})
