workbook_test_env <- function() {
  env <- new.env(parent=globalenv())
  sys.source(.find_source("R/workbook_analysis.R"),env)
  # The theme and font helpers the subject plots draw with.
  for (expr in parse(.find_source("R/00_globals.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        as.character(expr[[2]]) %in% c("ISLET_FONT_SIZES", "ISLET_THEME_PALETTE", "islet_theme_mode",
                                       "islet_ink", "plotly_islet_fonts")) eval(expr, env)
  }
  env$trajectory_link_key <- function(a,b) paste(a,b,sep="|")
  env
}

WORKBOOK_TEST_INPUTS <- c(
  "z_beta", "z_alpha", "z_delta", "z_chga", "z_cd8a_t", "z_cd4_t", "z_b", "z_macrophage_gal3_pos",
  "z_macrophage_gal3_neg"
)

# The tables and provenance record of a small workbook that follows the registered method: four donors, twelve
# fitted objects and four objects without a typed intra β cell. Donor 999 sorts after 6100 as text and before it
# as a number. Three objects of two donors share one score and two objects of two donors share another.
workbook_fixture <- function() {
  size <- c(5L, 4L, 4L, 3L)
  case <- rep(c("6100", "999", "6002", "6003"), size)
  state <- rep(c("ND", "ND", "Aab+", "T1D"), size)
  beta <- c(1, 0, 2, 3, 4, 2, 1, 0, 4, 0, 3, 1, 2, 1, 0, 4)
  fitted <- beta > 0
  i <- seq_along(case)
  objects <- data.frame(
    object_uuid = sprintf("00000000-0000-4000-8000-%012d", i), case_id = case, donor_status = state,
    object_key = paste0(ifelse(i %% 2L == 1L, "Islet_", "Cluster_"), i),
    object_class = ifelse(i %% 2L == 1L, "Islet", "Cluster"), area_um2 = 400 + 25 * i,
    total_cells_core = 4L + i, total_cells_peri = 10L + i, n_typed_intra_endocrine = 4L,
    n_intra_beta = as.integer(beta), fitted = ifelse(fitted, "True", "False"),
    frac_alpha = (4 - beta) / 4, frac_beta = beta / 4, frac_delta = 0, frac_chga = 0,
    leiden_cluster = i %% 3L, umap1 = i / 2, umap2 = 8 - i / 4, stringsAsFactors = FALSE
  )

  k <- seq_len(sum(fitted))
  donor <- case[fitted]
  endocrine <- c(-0.9000000004, -0.4, 0.1, 0.6, -0.7, -0.2, 0.3, 0.2, 0.7, 1.2, 0.9, 1.5)
  immune <- c(-0.5, 0, -0.3, 0.4, -0.1, 0.2, 0.5, 0.6, 0.1, 0.8, 1.1, 0.7)
  score <- round((endocrine + immune) / 2, 9)
  weight <- 1 / (length(unique(donor)) * as.numeric(table(donor)[donor]))
  # The definition of the percentile, one object at a time.
  percentile <- vapply(k, function(j) {
    sum(weight[score < score[j]]) + sum(weight[score == score[j]]) / 2
  }, numeric(1))
  values <- data.frame(
    pseudotime_raw = score, pseudotime_rank = percentile, paga_x = 10 * k - 50, paga_y = (k - 6)^2,
    paga_cluster = k %% 3L, score_endocrine = endocrine, score_immune = immune, donor_weight = weight,
    one_cell_shift = k / 40
  )
  for (j in seq_along(WORKBOOK_TEST_INPUTS)) values[[WORKBOOK_TEST_INPUTS[j]]] <- (k - j) / 10
  values$few_endocrine_cells <- ifelse(k %% 4L == 0L, "True", "False")
  values$outside_nd_size_range <- ifelse(k == 2L, "True", "False")
  for (name in names(values)) {
    objects[[name]] <- NA
    objects[[name]][fitted] <- values[[name]]
  }

  ids <- c("6002", "6003", "6100", "999")
  donors <- do.call(rbind, lapply(ids, function(id) {
    on_axis <- percentile[donor == id]
    data.frame(
      case_id = id, donor_status = state[match(id, case)], n_objects = length(on_axis),
      median_score = stats::median(score[donor == id]), median_pseudotime = stats::median(on_axis),
      q25_pseudotime = unname(stats::quantile(on_axis, 0.25)),
      q75_pseudotime = unname(stats::quantile(on_axis, 0.75)),
      n_composition_objects = sum(case == id), retained_share = length(on_axis) / sum(case == id),
      stringsAsFactors = FALSE
    )
  }))
  donors$age_years <- c(31, 12.5, 24, 47)
  donors$sex <- c("F", "M", "F", "M")

  tables <- list(
    object_scores = objects, donor_scores = donors,
    model = data.frame(
      term = "donor_statusT1D", estimate = 0.2, ci_low = -0.1, ci_high = 0.5, p_value = 0.2, omitted_donor = NA
    ),
    leiden_stability = data.frame(
      resolution = c(0.5, 0.8), perturbation = "subsample", replicate = 1L, ari = c(0.7, 0.9), n_shared = 16L,
      n_clusters = c(2L, 3L), selected = c("False", "True"), stringsAsFactors = FALSE
    ),
    endpoints = data.frame(
      case_id = ids, donor_status = donors$donor_status, endpoint = "unclassified", numerator = 1:4,
      denominator = 100L, percent = 1:4, stringsAsFactors = FALSE
    ),
    contrasts = data.frame(
      endpoint = "unclassified", group_a = "T1D", group_b = "ND", estimate_pp = 1, ci_low_pp = -1, ci_high_pp = 3,
      p_adj = 0.4, stringsAsFactors = FALSE
    ),
    cluster_composition = data.frame(
      leiden_cluster = 0:2, phenotype = "Beta cell", source_phenotype = "Beta cell", percent = c(50, 30, 20),
      n_donors = 4L, n_donors_total = 4L, numerator = c(5L, 3L, 2L), denominator = 10L,
      endocrine_denominator = 10L, percent_of_typed_endocrine = c(50, 30, 20), stringsAsFactors = FALSE
    ),
    marker_profiles = data.frame(
      phenotype = "Beta cell", source_phenotype = "Beta cell", marker = "INS", positive = 9L, callable = 10L,
      percent = 90, stringsAsFactors = FALSE
    )
  )
  ready <- list(
    method = "nd_reference_balanced_percentile", guards_passed = TRUE,
    guards = list(
      donor_totals_equal = list(value = 0, rule = "at most 1e-12", passed = TRUE),
      reference_is_nd = list(value = "ND", rule = "ND", passed = TRUE)
    ),
    inputs = lapply(seq_along(WORKBOOK_TEST_INPUTS), function(j) {
      list(column = WORKBOOK_TEST_INPUTS[j], half = if (j <= 4L) "endocrine" else "immune")
    }),
    n_composition_objects = length(case), n_fitted = length(k), n_donors = length(unique(donor)),
    fitted_by_status = as.list(table(state[fitted])),
    reference = list(status = "ND", n_donors = 2L, n_objects = sum(state[fitted] == "ND")),
    selected_resolution = 0.8, layout_key = "X_draw_graph_fa"
  )
  list(tables = tables, ready = ready)
}

# Write a workbook into a new directory with the checksums of a registered release. The provenance record lists
# the checksums of the tables unless it already carries a list.
workbook_fixture_write <- function(w) {
  dir <- tempfile("workbook-registry")
  dir.create(dir)
  sha <- function(name) digest::digest(file = file.path(dir, name), algo = "sha256", serialize = FALSE)
  files <- paste0("workbook_", names(w$tables), ".csv")
  for (j in seq_along(files)) {
    utils::write.csv(w$tables[[j]], file.path(dir, files[j]), row.names = FALSE, na = "")
  }
  ready <- w$ready
  if (is.null(ready[["files"]])) ready$files <- as.list(vapply(files, sha, character(1)))
  jsonlite::write_json(ready, file.path(dir, "workbook_ready.json"), auto_unbox = TRUE, digits = NA)
  registered <- c(files, "workbook_ready.json")
  artifacts <- lapply(registered, function(name) list(relative_path = name, sha256 = sha(name)))
  names(artifacts) <- sub("\\.(csv|json)$", "", registered)
  jsonlite::write_json(list(artifacts = artifacts), file.path(dir, "manifest.json"), auto_unbox = TRUE)
  dir
}

# The loader must stop with `message` when `edit` has changed one property of the workbook.
expect_workbook_error <- function(env, edit, message) {
  dir <- workbook_fixture_write(edit(workbook_fixture()))
  on.exit(unlink(dir, recursive = TRUE))
  expect_error(env$workbook_analysis(dir), message, fixed = TRUE)
}

# Edits of one property. In the object table rows 1 and 3 are fitted objects of donor 6100, row 2 is that donor's
# object without a typed intra β cell and row 16 is the fitted object with the highest score. A NULL value removes
# a field of the provenance record.
set_ready <- function(field, value) {
  function(w) {
    w$ready[[field]] <- value
    w
  }
}

set_object <- function(row, column, value) {
  function(w) {
    w$tables$object_scores[[column]][row] <- value
    w
  }
}

set_donor <- function(id, column, value) {
  function(w) {
    w$tables$donor_scores[[column]][w$tables$donor_scores$case_id == id] <- value
    w
  }
}

# The donor-weighted percentile of the twelve fitted objects, worked by hand. One object is 6/96 of the axis in
# donor 6100, 8/96 in donors 999 and 6002 and 12/96 in donor 6003.
WORKBOOK_TEST_PERCENTILE <- c(3, 17, 23, 61, 10, 30, 46, 46, 46, 74, 74, 90) / 96

test_that("registered object keys, endocrine units and chosen Leiden resolution survive filtering", {
  env <- workbook_test_env()
  obj <- data.frame(object_uuid=c("a","b"),case_id=c("112","6521"),object_key="Cluster_1",
    leiden_cluster=c("10","2"), umap1=c(2,4),umap2=c(3,5),area_um2=c(110,52),
    frac_alpha=c(.25,.6),frac_beta=c(.5,.4),frac_delta=c(.25,0),frac_chga=c(0,0))
  w <- list(object_scores=obj,selected_resolution=.8)
  comp <- data.frame("Case ID"=c("6521","112","112"),islet_key=c("Cluster_1","Cluster_1","Islet_2"),
    qupath_object_id=c("b","a","unfitted"),check.names=FALSE)
  shown <- env$workbook_umap_data(comp,w)
  expect_identical(shown$workbook_leiden,c("2","10",NA_character_))
  expect_equal(shown$frac_beta,c(.4,.5,NA))
  expect_equal(shown$area_um2,c(52,110,NA))
  comp$qupath_object_id[1] <- "a"
  expect_error(env$workbook_umap_data(comp,w),"UUID")
  expect_equal(env$workbook_default_resolution(c("leiden_0.3","leiden_0.5","leiden_0.8","leiden_1.0"),w),"leiden_0.8")
})

test_that("partially registered workbook fails without silently falling back", {
  env <- workbook_test_env()
  dir <- tempfile("analysis-registry");dir.create(dir);on.exit(unlink(dir,recursive=TRUE))
  expect_null(env$workbook_analysis(dir))
  writeLines('{"artifacts":{"workbook_ready":{}}}',file.path(dir,"manifest.json"))
  expect_error(env$workbook_analysis(dir),"incomplete")
})

test_that("a workbook that follows the registered method is accepted", {
  env <- workbook_test_env()
  fixture <- workbook_fixture()
  objects <- fixture$tables$object_scores
  fitted <- objects$fitted == "True"
  dir <- workbook_fixture_write(fixture)
  on.exit(unlink(dir, recursive = TRUE))
  w <- env$workbook_analysis(dir)

  expect_setequal(names(w), c(names(env$WORKBOOK_COLUMNS), "trajectory_scores", "selected_resolution", "ready"))
  expect_false("is_dpt_root" %in% env$WORKBOOK_COLUMNS$object_scores)
  expect_identical(w$selected_resolution, 0.8)
  expect_identical(w$ready$method, "nd_reference_balanced_percentile")
  expect_identical(w$ready$n_donors, 4L)

  # The object table is returned as it is registered, with its unfitted rows and the spelling of its flags.
  expect_identical(nrow(w$object_scores), 16L)
  expect_identical(w$object_scores$case_id, objects$case_id)
  expect_identical(w$object_scores$few_endocrine_cells, objects$few_endocrine_cells)
  expect_true(all(is.na(w$object_scores$pseudotime_rank[!fitted])))

  # The fitted rows keep the file order and carry the two flags as logical values.
  scores <- w$trajectory_scores
  expect_identical(scores$object_uuid, objects$object_uuid[fitted])
  expect_identical(scores$few_endocrine_cells, objects$few_endocrine_cells[fitted] == "True")
  expect_identical(scores$outside_nd_size_range, objects$outside_nd_size_range[fitted] == "True")
  expect_identical(sum(scores$few_endocrine_cells), 3L)
  expect_equal(scores$pseudotime_raw, c(-0.7, -0.2, -0.1, 0.5, -0.4, 0, 0.4, 0.4, 0.4, 1, 1, 1.1))
  expect_equal(scores$pseudotime_rank, WORKBOOK_TEST_PERCENTILE)
  expect_equal(as.numeric(tapply(scores$donor_weight, scores$case_id, sum)), rep(0.25, 4))
  expect_equal(env$workbook_weighted_percentile(scores$pseudotime_raw, scores$donor_weight), WORKBOOK_TEST_PERCENTILE)

  # A second read of the same manifest returns the checked tables.
  expect_identical(env$workbook_analysis(dir), w)
})

test_that("object flags are read from either spelling and nothing else", {
  env <- workbook_test_env()
  expect_identical(env$workbook_flag(c("True", "False", NA, "TRUE", "false")), c(TRUE, FALSE, NA, TRUE, FALSE))
  expect_identical(env$workbook_flag(c(TRUE, NA, FALSE)), c(TRUE, NA, FALSE))
  expect_error(env$workbook_flag(c("True", "Yes")), "A registered object flag is not True or False.", fixed = TRUE)
  expect_workbook_error(env, set_object(1L, "few_endocrine_cells", "Yes"),
    "A registered object flag is not True or False.")
})

test_that("the registered method, its guards and the absence of a root are required", {
  env <- workbook_test_env()
  method <- "The registered pseudotime method is not nd_reference_balanced_percentile."
  expect_workbook_error(env, set_ready("method", "dpt_nd_root"), method)
  expect_workbook_error(env, set_ready("method", NULL), method)

  guards <- "The registered pseudotime guards did not all pass"
  expect_workbook_error(env, function(w) {
    w$ready$guards$reference_is_nd$passed <- FALSE
    w
  }, paste0(guards, ": reference_is_nd."))
  expect_workbook_error(env, set_ready("guards_passed", FALSE), paste0(guards, "."))
  expect_workbook_error(env, set_ready("guards_passed", NULL), paste0(guards, "."))
  expect_workbook_error(env, set_ready("guards", list()), paste0(guards, "."))
  expect_workbook_error(env, function(w) {
    w$ready$guards$donor_totals_equal$passed <- NULL
    w
  }, paste0(guards, ": donor_totals_equal."))

  retired <- "The registered record carries a retired root field: "
  for (field in c("root_uuid", "root_islet_id", "root_policy", "root_method", "geometric_reference_uuid",
                  "nd_comparator_uuid")) {
    expect_workbook_error(env, set_ready(field, "00000000-0000-4000-8000-000000000001"),
      paste0(retired, field, "."))
  }
})

test_that("the nine registered inputs must be columns of the object table", {
  env <- workbook_test_env()
  inputs <- "The registered record does not name nine input columns of the object table."
  expect_workbook_error(env, function(w) {
    w$ready$inputs <- w$ready$inputs[-9L]
    w
  }, inputs)
  expect_workbook_error(env, function(w) {
    w$ready$inputs[[9L]]$column <- "z_acinar"
    w
  }, inputs)
  expect_workbook_error(env, function(w) {
    w$ready$inputs[[9L]]$column <- "z_beta"
    w
  }, inputs)
  expect_workbook_error(env, set_ready("inputs", NULL), inputs)
  expect_workbook_error(env, function(w) {
    w$tables$object_scores$z_b <- NULL
    w
  }, inputs)
})

test_that("only fitted objects carry trajectory values and each fitted object carries all of them", {
  env <- workbook_test_env()
  excluded <- "An excluded object has registered trajectory values."
  expect_workbook_error(env, set_object(2L, "pseudotime_rank", 0.5), excluded)
  expect_workbook_error(env, set_object(2L, "pseudotime_raw", 0), excluded)
  expect_workbook_error(env, set_object(2L, "paga_cluster", 1L), excluded)
  expect_workbook_error(env, set_object(2L, "donor_weight", 0.05), excluded)
  expect_workbook_error(env, set_object(2L, "z_macrophage_gal3_neg", 0.1), excluded)
  expect_workbook_error(env, set_object(2L, "one_cell_shift", 0.1), excluded)
  expect_workbook_error(env, set_object(2L, "few_endocrine_cells", "False"), excluded)
  expect_workbook_error(env, set_object(2L, "outside_nd_size_range", "True"), excluded)

  missing <- "A fitted object has a missing or non-finite trajectory value."
  for (column in c("pseudotime_raw", "pseudotime_rank", "paga_x", "paga_y", "paga_cluster", "score_endocrine",
                   "score_immune", "donor_weight", "z_cd4_t", "one_cell_shift", "few_endocrine_cells",
                   "outside_nd_size_range")) {
    expect_workbook_error(env, set_object(1L, column, NA), missing)
  }
  expect_workbook_error(env, set_object(1L, "one_cell_shift", Inf), missing)
  expect_workbook_error(env, function(w) {
    w$tables$object_scores$paga_x[1L] <- "left"
    w
  }, missing)
  expect_workbook_error(env, function(w) {
    w$tables$object_scores <- w$tables$object_scores[w$tables$object_scores$fitted == "False", ]
    w$ready$n_composition_objects <- nrow(w$tables$object_scores)
    w
  }, "The registered object table has no fitted object.")

  # The roster rule that precedes these checks: an object is fitted when it has a typed intra β cell.
  expect_workbook_error(env, set_object(2L, "fitted", "True"), "eligibility is inconsistent.")
  expect_workbook_error(env, function(w) {
    w$tables$object_scores$score_immune <- NULL
    w
  }, "workbook_object_scores.csv is missing score_immune")
  expect_workbook_error(env, function(w) {
    w$tables$donor_scores$retained_share <- NULL
    w
  }, "workbook_donor_scores.csv is missing retained_share")
})

test_that("the registered census must match the object table", {
  env <- workbook_test_env()
  expect_workbook_error(env, set_ready("n_fitted", 13L),
    "The registered count of fitted objects differs from the object table.")
  expect_workbook_error(env, set_ready("n_fitted", NULL),
    "The registered count of fitted objects differs from the object table.")
  expect_workbook_error(env, set_ready("n_donors", 20L),
    "The registered count of subjects differs from the fitted objects.")

  by_state <- "The registered counts of fitted objects by disease state differ from the object table."
  expect_workbook_error(env, function(w) {
    w$ready$fitted_by_status$ND <- 6L
    w
  }, by_state)
  expect_workbook_error(env, function(w) {
    w$ready$fitted_by_status$T1D <- NULL
    w
  }, by_state)
  expect_workbook_error(env, set_ready("fitted_by_status", NULL), by_state)

  reference <- "The registered reference is not the fitted ND objects."
  expect_workbook_error(env, function(w) {
    w$ready$reference$status <- "Aab+"
    w
  }, reference)
  expect_workbook_error(env, function(w) {
    w$ready$reference$n_objects <- 12L
    w
  }, reference)
  expect_workbook_error(env, function(w) {
    w$ready$reference$n_donors <- 4L
    w
  }, reference)
  expect_workbook_error(env, set_ready("reference", NULL), reference)

  resolution <- "The registered Leiden resolution differs from the selected resolution."
  expect_workbook_error(env, set_ready("selected_resolution", 0.5), resolution)
  expect_workbook_error(env, set_ready("selected_resolution", NULL), resolution)

  expect_workbook_error(env, set_ready("n_composition_objects", 15L), "eligibility is inconsistent.")
  expect_workbook_error(env, set_ready("files", list("workbook_object_scores.csv" = "0")),
    "The cohort tables are drawn from different analyses.")
})

test_that("subject weights, the score and the percentile must follow the method", {
  env <- workbook_test_env()
  weights <- "The registered subject weights do not give each subject one value and the same total."
  # Donor 6003 counted twice: one value within the donor, an unequal donor total.
  expect_workbook_error(env, function(w) {
    rows <- which(w$tables$object_scores$case_id == "6003" & w$tables$object_scores$fitted == "True")
    w$tables$object_scores$donor_weight[rows] <- 2 * w$tables$object_scores$donor_weight[rows]
    w
  }, weights)
  # Equal donor totals with two values within donor 6100.
  expect_workbook_error(env, function(w) {
    w$tables$object_scores$donor_weight[c(1L, 3L)] <- w$tables$object_scores$donor_weight[c(1L, 3L)] + c(0.01, -0.01)
    w
  }, weights)
  # One weight for every object: donors with more objects would count for more.
  expect_workbook_error(env, function(w) {
    fitted <- w$tables$object_scores$fitted == "True"
    w$tables$object_scores$donor_weight[fitted] <- 1 / sum(fitted)
    w
  }, weights)

  halves <- "The registered score is not the mean of its two half-scores."
  expect_workbook_error(env, set_object(1L, "score_endocrine", -0.88), halves)
  expect_workbook_error(env, set_object(4L, "score_immune", 0.45), halves)
  expect_workbook_error(env, set_object(1L, "pseudotime_raw", -0.700001), halves)

  percentile <- "The registered pseudotime is not the subject-weighted percentile of the score."
  # The percentile that gives every object the same weight.
  expect_workbook_error(env, function(w) {
    fitted <- w$tables$object_scores$fitted == "True"
    score <- w$tables$object_scores$pseudotime_raw[fitted]
    w$tables$object_scores$pseudotime_rank[fitted] <- (rank(score) - 0.5) / length(score)
    w
  }, percentile)
  # The rank of the score scaled to 0 and 1.
  expect_workbook_error(env, function(w) {
    fitted <- w$tables$object_scores$fitted == "True"
    score <- w$tables$object_scores$pseudotime_raw[fitted]
    w$tables$object_scores$pseudotime_rank[fitted] <- (rank(score) - 1) / (length(score) - 1)
    w
  }, percentile)
  expect_workbook_error(env, set_object(1L, "pseudotime_rank", 3 / 96 + 1e-6), percentile)
  expect_workbook_error(env, set_object(1L, "pseudotime_rank", -0.01), percentile)
  expect_workbook_error(env, set_object(16L, "pseudotime_rank", 1.01), percentile)
})

test_that("registered values are compared within 1e-9, and the retained share within 1e-12", {
  env <- workbook_test_env()
  accepted <- function(edit) {
    dir <- workbook_fixture_write(edit(workbook_fixture()))
    on.exit(unlink(dir, recursive = TRUE))
    is.list(env$workbook_analysis(dir))
  }
  # Donor 6003 has two fitted objects, so its total moves by twice the change of one weight.
  shift_weights <- function(by) {
    function(w) {
      rows <- which(w$tables$object_scores$case_id == "6003" & w$tables$object_scores$fitted == "True")
      w$tables$object_scores$donor_weight[rows] <- 1 / 8 + by
      w
    }
  }
  expect_true(accepted(shift_weights(2.5e-10)))
  expect_workbook_error(env, shift_weights(1e-9),
    "The registered subject weights do not give each subject one value and the same total.")

  # Row 4 is the fitted object with the score -0.1; its neighbors in score are -0.2 and 0.
  expect_true(accepted(set_object(4L, "pseudotime_raw", -0.1 + 1e-9)))
  expect_workbook_error(env, set_object(4L, "pseudotime_raw", -0.1 + 2e-9),
    "The registered score is not the mean of its two half-scores.")

  expect_true(accepted(set_object(1L, "pseudotime_rank", 3 / 96 + 5e-10)))
  expect_workbook_error(env, set_object(1L, "pseudotime_rank", 3 / 96 + 2e-9),
    "The registered pseudotime is not the subject-weighted percentile of the score.")

  expect_true(accepted(set_donor("6100", "median_pseudotime", 20 / 96 + 5e-10)))
  expect_workbook_error(env, set_donor("6100", "median_pseudotime", 20 / 96 + 2e-9),
    "A subject's median pseudotime differs from its fitted objects.")

  expect_true(accepted(set_donor("6003", "retained_share", 2 / 3 + 1e-13)))
  expect_workbook_error(env, set_donor("6003", "retained_share", 2 / 3 + 1e-11),
    "A subject's retained share is not its fitted objects divided by its eligible objects.")
})

test_that("the subject table must summarize the fitted objects of each subject", {
  env <- workbook_test_env()
  expect_workbook_error(env, set_donor("6100", "median_pseudotime", 0.25),
    "A subject's median pseudotime differs from its fitted objects.")
  expect_workbook_error(env, set_donor("6002", "median_pseudotime", NA),
    "A subject's median pseudotime differs from its fitted objects.")
  expect_workbook_error(env, set_donor("6003", "retained_share", 0.5),
    "A subject's retained share is not its fitted objects divided by its eligible objects.")
  expect_workbook_error(env, set_donor("999", "n_objects", 4L),
    "A subject's object count differs from its fitted objects.")
  expect_workbook_error(env, set_donor("999", "n_composition_objects", 3L),
    "A subject's count of eligible objects differs from the object table.")
  expect_workbook_error(env, set_donor("6002", "donor_status", "T1D"),
    "A subject's disease state differs between the subject table and its eligible objects.")

  roster <- "The subject table does not list each subject with eligible objects once."
  expect_workbook_error(env, function(w) {
    w$tables$donor_scores <- w$tables$donor_scores[-1L, ]
    w
  }, roster)
  expect_workbook_error(env, function(w) {
    w$tables$donor_scores <- w$tables$donor_scores[c(1L, 1:4), ]
    w
  }, roster)
  expect_workbook_error(env, set_donor("6003", "case_id", "6004"), roster)
})

test_that("a donor with no fitted objects keeps its denominator but has no trajectory summaries", {
  env <- workbook_test_env()
  add_donor <- function(w) {
    objects <- w$tables$object_scores
    object <- objects[2L, ]
    object$case_id <- "6004"
    object$donor_status <- "T1D"
    object$object_uuid <- "00000000-0000-4000-8000-000000000017"
    w$tables$object_scores <- rbind(objects, object)
    donors <- w$tables$donor_scores
    donor <- donors[donors$case_id == "6003", ]
    donor$case_id <- "6004"
    donor$n_objects <- 0L
    donor$n_composition_objects <- 1L
    donor$retained_share <- 0
    donor[c("median_score", "median_pseudotime", "q25_pseudotime", "q75_pseudotime")] <- NA_real_
    w$tables$donor_scores <- rbind(donors, donor)
    w$ready$n_composition_objects <- nrow(w$tables$object_scores)
    w
  }
  dir <- workbook_fixture_write(add_donor(workbook_fixture()))
  on.exit(unlink(dir, recursive = TRUE))
  w <- env$workbook_analysis(dir)
  expect_equal(nrow(w$trajectory_scores), 12L)
  donor <- w$donor_scores[w$donor_scores$case_id == "6004", ]
  expect_equal(donor$n_composition_objects, 1L)
  expect_equal(donor$retained_share, 0)
  expect_true(is.na(donor$median_pseudotime))
  env$plotly_islet_config <- function(p, ...) p
  colors <- c(ND = "#123456", "Aab+" = "#654321", T1D = "#456789")
  p <- plotly::plotly_build(env$workbook_donor_pseudotime_plot(w$donor_scores, w$trajectory_scores, colors))$x
  expect_true("6004<br>0%" %in% p$layout$xaxis$ticktext)
  expect_false(any(vapply(p$data, function(trace) "6004" %in% trace$x, logical(1))))
  expect_equal(p$layout$xaxis$range, c(-0.5, 4.5))
  expect_workbook_error(env, function(w) set_donor("6004", "median_pseudotime", 0)(add_donor(w)),
    "A subject without fitted objects has registered trajectory summaries.")
})

test_that("published full graph is reused only at its registered settings", {
  env <- workbook_test_env()
  fixture <- workbook_fixture()
  objects <- fixture$tables$object_scores
  fitted <- objects$fitted == "True"
  dir <- workbook_fixture_write(fixture)
  on.exit(unlink(dir, recursive = TRUE))
  env$data_path <- function(...) file.path(dir, ...)

  columns <- c("islet_id", "object_uuid", "case_id", "donor_status", "pseudotime", "score", "score_endocrine",
    "score_immune", "donor_weight", "one_cell_shift", "few_endocrine_cells", "outside_nd_size_range")
  attributes_of <- function(x) setdiff(names(attributes(x)), c("names", "class", "row.names"))
  pts <- env$workbook_default_graph(1, Inf, NULL)
  expect_s3_class(pts, "data.frame")
  expect_identical(names(pts), columns)
  expect_identical(pts$islet_id, paste(objects$case_id, objects$object_key, sep = "_")[fitted])
  expect_identical(pts$object_uuid, objects$object_uuid[fitted])
  expect_identical(pts$case_id, objects$case_id[fitted])
  expect_identical(pts$donor_status, objects$donor_status[fitted])
  expect_equal(pts$pseudotime, WORKBOOK_TEST_PERCENTILE)
  expect_equal(pts$score, objects$pseudotime_raw[fitted])
  expect_equal(pts$score_endocrine, objects$score_endocrine[fitted])
  expect_equal(pts$score_immune, objects$score_immune[fitted])
  expect_equal(pts$donor_weight, objects$donor_weight[fitted])
  expect_equal(pts$one_cell_shift, objects$one_cell_shift[fitted])
  expect_identical(pts$few_endocrine_cells, objects$few_endocrine_cells[fitted] == "True")
  expect_identical(pts$outside_nd_size_range, objects$outside_nd_size_range[fitted] == "True")
  expect_setequal(attributes_of(pts), c("method", "engine", "n_fitted", "n_donors", "registered_graph"))
  expect_identical(attr(pts, "method"), "nd_reference_balanced_percentile")
  expect_identical(attr(pts, "engine"), "registered ND-referenced balanced score")
  expect_identical(attr(pts, "n_fitted"), 12L)
  expect_identical(attr(pts, "n_donors"), 4L)
  expect_true(attr(pts, "registered_graph"))

  layout <- env$workbook_default_graph(1, Inf, NULL, layout = TRUE)
  expect_identical(names(layout), c(columns, "leiden", "fa_1", "fa_2", "total_cells_core"))
  expect_identical(as.list(layout[columns]), as.list(pts[columns]))
  expect_identical(layout$leiden, as.character(objects$paga_cluster[fitted]))
  expect_equal(layout$fa_1, objects$paga_x[fitted])
  expect_equal(layout$fa_2, objects$paga_y[fitted])
  expect_identical(layout$total_cells_core, objects$total_cells_core[fitted])
  expect_setequal(attributes_of(layout), c("method", "engine", "n_fitted", "n_donors", "registered_graph",
    "n_clusters", "layout_key", "min_cells", "max_cells"))
  expect_identical(attr(layout, "n_clusters"), 3L)
  expect_identical(attr(layout, "layout_key"), "X_draw_graph_fa")
  expect_identical(attr(layout, "min_cells"), 1)
  expect_identical(attr(layout, "max_cells"), Inf)
  expect_true(attr(layout, "registered_graph"))

  # No root object is part of the registered method.
  expect_false(any(grepl("root", c(names(layout), attributes_of(layout)))))

  # A lower limit of at most one cell and an empty choice of classes are the full cohort.
  full <- env$workbook_default_graph(0, Inf, character(), layout = TRUE)
  expect_identical(attr(full, "min_cells"), 0)
  attr(full, "min_cells") <- 1
  expect_identical(full, layout)
  expect_null(env$workbook_default_graph(1,Inf,"Islet"))
  expect_null(env$workbook_default_graph(10,Inf,NULL))
  expect_null(env$workbook_default_graph(2,Inf,NULL,layout=TRUE))
  expect_null(env$workbook_default_graph(1,10,NULL))
  expect_null(env$workbook_default_graph(NA,Inf,NULL))
  # An upper limit that is missing or not infinite is not the full cohort.
  expect_null(env$workbook_default_graph(1, NA_real_, NULL))
  expect_null(env$workbook_default_graph(1, -Inf, NULL, layout = TRUE))

  # Without a registered workbook there is no graph.
  empty <- tempfile("no-registry");dir.create(empty);on.exit(unlink(empty,recursive=TRUE),add=TRUE)
  env$data_path <- function(...) file.path(empty, ...)
  expect_null(env$workbook_default_graph(1,Inf,NULL))
  expect_null(env$workbook_default_graph(1,Inf,NULL,layout=TRUE))
})

test_that("only Plot and Trajectory have workbook cards", {
  env <- workbook_test_env()
  env$workbook_analysis <- function() list(ready = list(n_donors = 7L))
  expect_null(env$workbook_view_ui("workbook", "spatial"))
  card <- gsub("&#39;", "'", as.character(env$workbook_view_ui("workbook", "trajectory")), fixed = TRUE)
  expect_match(card, "<h4>Pseudotime by subject</h4>", fixed = TRUE)
  expect_match(card, paste(
    "Each box is one subject's objects on the axis and the marker is the subject median.",
    "Every subject is 1/7 of the axis.",
    "The percentage under each subject is the share of that subject's eligible objects that contain a typed intra",
    "β cell and are on the axis."
  ), fixed = TRUE)
  for (id in c("donors", "download_object_scores", "download_donor_scores")) {
    expect_match(card, paste0('id="workbook-', id, '"'), fixed = TRUE)
  }
  expect_false(grepl("diffusion|root|DPT", card, ignore.case = TRUE))
  panel <- as.character(env$workbook_view_ui("workbook", "plot"))
  expect_match(panel, "Unclassified and CHGA⁺ hormone-negative cells by subject", fixed = TRUE)
  for (id in c("donor_unclassified", "donor_chga_hormone_negative", "download_endpoints", "download_contrasts")) {
    expect_match(panel, paste0('id="workbook-', id, '"'), fixed = TRUE)
  }
  expect_false(grepl("<select|<table|Disease-group contrasts are in", panel))
  expect_true(all(c("marker_profiles", "cluster_composition") %in% names(env$WORKBOOK_COLUMNS)))
  env$workbook_analysis <- function() NULL
  expect_null(env$workbook_view_ui("workbook", "trajectory"))
})

test_that("the subject card has one box per subject over its registered pseudotime", {
  env <- workbook_test_env()
  download_name <- NULL
  env$plotly_islet_config <- function(p, name, ...) {
    download_name <<- name
    p
  }
  dir <- workbook_fixture_write(workbook_fixture())
  on.exit(unlink(dir, recursive = TRUE))
  w <- env$workbook_analysis(dir)
  colors <- c(ND = "#123456", "Aab+" = "#654321", T1D = "#456789")
  donors <- w$donor_scores
  donors[donors$case_id == "6002", c("n_objects", "n_composition_objects", "retained_share")] <- list(1234L, 2000L, 0.617)
  p <- plotly::plotly_build(env$workbook_donor_pseudotime_plot(donors, w$trajectory_scores, colors))$x
  title <- function(axis) if (is.list(axis$title)) axis$title$text else axis$title

  # Donors are ordered ND, Aab+, T1D and then by donor ID as a number.
  order <- c("999", "6100", "6002", "6003")
  expect_identical(as.character(p$layout$xaxis$categoryarray), order)
  expect_identical(as.character(p$layout$xaxis$tickvals), order)
  expect_identical(as.character(p$layout$xaxis$ticktext), c("999<br>75%", "6100<br>80%", "6002<br>62%", "6003<br>67%"))
  expect_identical(p$layout$xaxis$type, "category")
  # Two-line labels stay horizontal at every width.
  expect_equal(p$layout$xaxis$tickangle, 0)
  expect_identical(title(p$layout$xaxis), "Subject ID (% of the subject's eligible objects on the axis)")
  expect_identical(title(p$layout$yaxis), "Pseudotime (subject-balanced percentile)")
  expect_equal(p$layout$yaxis$range, c(0, 1))
  expect_identical(download_name, "shared_score_by_donor")

  expect_identical(vapply(p$data, function(t) t$type, character(1)), rep(c("box", "scatter"), 3L))
  boxes <- p$data[c(1L, 3L, 5L)]
  markers <- p$data[c(2L, 4L, 6L)]
  expect_identical(vapply(boxes, function(t) t$name, character(1)), names(colors))
  expect_identical(vapply(boxes, function(t) t$line$color, character(1)), unname(colors))
  expect_identical(vapply(markers, function(t) t$marker$color, character(1)), unname(colors))
  expect_identical(unique(unlist(lapply(boxes, function(t) as.character(t$hoverinfo)))), "y+name")
  expect_identical(unique(unlist(lapply(markers, function(t) as.character(t$hoverinfo)))), "text")
  scores <- w$trajectory_scores
  for (i in seq_along(boxes)) {
    rows <- scores$donor_status == names(colors)[i]
    expect_identical(as.character(boxes[[i]]$x), scores$case_id[rows])
    expect_equal(as.numeric(boxes[[i]]$y), scores$pseudotime_rank[rows])
  }

  # The marker is the registered donor median and its label states the donor's counts.
  expect_identical(as.character(markers[[1L]]$x), c("999", "6100"))
  expect_equal(as.numeric(markers[[1L]]$y), c(30, 20) / 96)
  expect_equal(as.numeric(markers[[2L]]$y), 46 / 96)
  expect_equal(as.numeric(markers[[3L]]$y), 82 / 96)
  expect_identical(as.character(markers[[1L]]$text)[2L], paste0(
    "Subject 6100 (ND)<br>On the axis: 4 of 5 eligible objects (80%)",
    "<br>Median pseudotime: 0.208<br>Median score: -0.150"
  ))
  expect_identical(as.character(markers[[2L]]$text), paste0(
    "Subject 6002 (Aab+)<br>On the axis: 1,234 of 2,000 eligible objects (62%)",
    "<br>Median pseudotime: 0.479<br>Median score: 0.400"
  ))
  expect_identical(as.character(markers[[3L]]$text), paste0(
    "Subject 6003 (T1D)<br>On the axis: 2 of 3 eligible objects (67%)",
    "<br>Median pseudotime: 0.854<br>Median score: 1.050"
  ))

  # A disease state without fitted objects has no box and no marker.
  nd <- plotly::plotly_build(env$workbook_donor_pseudotime_plot(
    donors[donors$donor_status == "ND", ], scores[scores$donor_status == "ND", ], colors
  ))$x
  expect_identical(vapply(nd$data, function(t) t$type, character(1)), c("box", "scatter"))
  expect_identical(as.character(nd$layout$xaxis$categoryarray), c("999", "6100"))
})

test_that("the trajectory card draws the registered subjects and serves the registered files", {
  env <- workbook_test_env()
  env$plotly_islet_config <- function(p, ...) p
  fixture <- workbook_fixture()
  fitted <- fixture$tables$object_scores$fitted == "True"
  dir <- workbook_fixture_write(fixture)
  on.exit(unlink(dir, recursive = TRUE))
  env$data_path <- function(...) file.path(dir, ...)
  colors <- c(ND = "#123456", "Aab+" = "#654321", T1D = "#456789")
  bytes <- function(path) readBin(path, "raw", file.size(path))
  shiny::testServer(env$workbook_view_server,
    args = list(section = "trajectory", donor_colors = shiny::reactive(colors)), {
      plot <- jsonlite::fromJSON(output$donors, simplifyVector = FALSE)$x
      expect_identical(vapply(plot$data, function(t) t$type, character(1)), rep(c("box", "scatter"), 3L))
      expect_identical(unlist(plot$layout$xaxis$categoryarray), c("999", "6100", "6002", "6003"))
      expect_equal(unlist(plot$data[[6L]]$y), 82 / 96)

      # Fitted objects: the header and the fitted rows of the registered file, byte for byte.
      registered <- readLines(file.path(dir, "workbook_object_scores.csv"))
      served <- output$download_object_scores
      expect_identical(readLines(served), registered[c(TRUE, fitted)])
      expect_identical(rawToChar(bytes(served)), paste0(registered[c(TRUE, fitted)], "\n", collapse = ""))

      # Donor summaries: the registered file.
      served <- output$download_donor_scores
      expect_identical(bytes(served), bytes(file.path(dir, "workbook_donor_scores.csv")))
    })
})

test_that("the fitted rows of a registered table are copied only from a table with one line per object", {
  env <- workbook_test_env()
  path <- tempfile(fileext = ".csv");on.exit(unlink(path))
  writeLines(c("object_uuid,fitted", "a,True", "b,False", "c,True"), path)
  expect_identical(env$workbook_fitted_lines(path, c(TRUE, FALSE, TRUE)), c("object_uuid,fitted", "a,True", "c,True"))
  expect_error(env$workbook_fitted_lines(path, c(TRUE, FALSE)), "not one line per object")
})

test_that("subject coloring generates a single legend entry per subject across filters", {
  env <- workbook_test_env()
  ids <- as.character(6001:6020)
  env$workbook_analysis <- function() list(donor_scores=data.frame(case_id=ids))
  pal <- env$workbook_donor_palette(rep(ids,length.out=5005))
  expect_identical(names(pal),ids)
  expect_identical(env$workbook_donor_palette(rep(rev(ids[1:4]),8)),pal[rev(ids[1:4])])
})

test_that("both subject plots retain counts, separate scales, matched subject positions and palette colors", {
  env <- workbook_test_env()
  env$plotly_islet_config <- function(p, ...) p
  d <- data.frame(case_id = rep(c("112", "6505", "6521", "6533"), 2),
    donor_status = rep(c("ND", "Aab+", "Aab+", "T1D"), 2),
    endpoint = rep(c("unclassified", "chga_hormone_negative"), each = 4),
    numerator = c(0, 1, 2, 8, 5, 2, 1, 3), denominator = 100L)
  d$percent <- d$numerator / d$denominator * 100
  colors <- c(ND = "#123456", "Aab+" = "#654321", T1D = "#456789")
  plots <- lapply(unique(d$endpoint), function(k) {
    plotly::plotly_build(env$workbook_donor_endpoint_plot(d, k, colors))$x
  })
  points <- function(p) Filter(function(t) identical(t$mode, "markers"), p$data)
  coordinates <- function(p, axis) {
    vals <- unlist(lapply(points(p), function(t) as.numeric(t[[axis]])), use.names = FALSE)
    names(vals) <- unlist(lapply(points(p), function(t) as.character(t$key)), use.names = FALSE)
    vals
  }
  expect_identical(coordinates(plots[[1]], "x"), coordinates(plots[[2]], "x"))
  expect_length(unique(coordinates(plots[[1]], "x")), 4L)
  expect_equal(unname(coordinates(plots[[1]], "y")), d$percent[1:4])
  expect_equal(unname(coordinates(plots[[2]], "y")), d$percent[5:8])
  expect_equal(plots[[1]]$layout$yaxis$range, c(0, 8))
  expect_equal(plots[[2]]$layout$yaxis$range, c(0, 5))
  expect_match(plots[[1]]$data[[1]]$text, "0 / 100 cells", fixed = TRUE)
  expect_identical(vapply(points(plots[[1]]), function(t) t$marker$color, character(1)), unname(colors))
  # One mean bar per disease group, at the mean of its subjects' values.
  means <- Filter(function(t) identical(t$mode, "lines"), plots[[1]]$data)
  expect_equal(vapply(means, function(t) as.numeric(t$y)[1], numeric(1)), c(0, 1.5, 8))
  expect_match(means[[2]]$text, "Aab+ mean of 2 subjects: 1.5%", fixed = TRUE)
  for (p in plots) expect_identical(as.character(p$layout$xaxis$ticktext), c("ND", "Aab+", "T1D"))
})

test_that("empty and zero subject panels have finite positive percentage spans", {
  env <- workbook_test_env()
  env$plotly_islet_config <- function(p, ...) p
  colors <- c(ND = "#123456", "Aab+" = "#654321", T1D = "#456789")
  d <- data.frame(case_id = "112", donor_status = "ND", endpoint = "unclassified",
    percent = 0, denominator = 100L, numerator = 0L)
  build <- function(d) plotly::plotly_build(env$workbook_donor_endpoint_plot(d, "unclassified", colors))$x
  zero <- build(d)
  expect_equal(as.numeric(zero$data[[1]]$y), 0)
  expect_equal(zero$layout$yaxis$range, c(0, 1))
  d$percent <- NA_real_
  for (empty in list(d, d[FALSE, ])) {
    p <- build(empty)
    expect_equal(p$layout$yaxis$range, c(0, 1))
    expect_equal(p$layout$annotations[[1L]]$text, "No measured subject values")
  }
})

test_that("subject comparisons and their joint adjustment follow the displayed definitions", {
  env <- workbook_test_env()
  d <- data.frame(endpoint = "unclassified", donor_status = rep(c("ND", "Aab+", "T1D"), each = 3),
                  percent = c(2, 6, 3, 10, 6, 9, 1, 3, 2))
  template <- data.frame(endpoint = rep(c("chga_hormone_negative", "unclassified"), each = 3),
    group_a = rep(c("Aab+", "T1D", "T1D"), 2), group_b = rep(c("ND", "ND", "Aab+"), 2),
    p_value = c(.2, .3, .5, 1, 1, 1))
  result <- env$workbook_public_contrasts(template, d)
  expected <- t.test(c(10, 6, 9), c(2, 6, 3))
  expect_equal(result$estimate_pp[4], mean(c(10, 6, 9)) - mean(c(2, 6, 3)))
  expect_equal(result$p_value[4], expected$p.value)
  expect_equal(c(result$ci_low_pp[4], result$ci_high_pp[4]), as.vector(expected$conf.int))
  expect_equal(result$p_value[1:3], template$p_value[1:3])
  expect_equal(result$p_adj, p.adjust(result$p_value, method = "BH"))
})
