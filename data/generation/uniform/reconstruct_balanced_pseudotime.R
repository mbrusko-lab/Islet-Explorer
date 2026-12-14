#!/usr/bin/env Rscript
# Independent reconstruction of the ND-referenced balanced pseudotime
# (method id nd_reference_balanced_percentile).
#
# The score is recomputed from the feature table with the written method and
# compared with the registered tables by object UUID and by donor. This file
# shares no code with the producer, data/generation/uniform/balanced_pseudotime.py.
# Base R and jsonlite only.
#
# Compared: the fitted objects, the nine normal scores, their ND means, the
# two half scales, the half-scores, the score, the pseudotime, the donor
# weights, the two flags, the donor table, the one-cell shift, the feature
# tests, the measurements and guards of the ready file that follow from the
# fit without random draws, and with --model the donor-level model table.
# Not compared: the display graph, the composition embedding, the unchanged
# tables, the donor metadata, and the measurements that rest on random draws
# or on other settings. The receipt lists them.
#
# Usage:
#   Rscript data/generation/uniform/reconstruct_balanced_pseudotime.R \
#     --features barlow_islet_features.csv \
#     --objects workbook_object_scores.csv \
#     --donors workbook_donor_scores.csv \
#     --ready workbook_ready.json \
#     --out receipt.json [--model workbook_model.csv]
#
# Exit status: 0 when every comparison passes, 1 when one fails or the method
# cannot be applied, 2 on a usage error. The receipt is written in the first
# two cases.

TOLERANCE <- 1e-9
METHOD <- "nd_reference_balanced_percentile"
REFERENCE_STATUS <- "ND"
STATES <- c("ND", "Aab+", "T1D")
NEIGHBOURS <- 200L
EXACT_COUNTS <- 1:3
EXACT_MINIMUM <- 30L
PERCENTILE_LIMITS <- c(0.001, 0.999)
NORMAL_SCORE_LIMIT <- 3
SCORE_DECIMALS <- 9L

ENDOCRINE_CLASSES <- c("Beta cell", "Alpha cell", "Delta cell",
                       "CHGA+ hormone-negative")
IMMUNE_CLASSES <- c("CD8a Tcell", "CD4 Tcell", "B cell",
                    "Macrophage_LGALS3+", "Macrophage_LGALS3-")
INPUT_CLASSES <- c(ENDOCRINE_CLASSES, IMMUNE_CLASSES)
INPUT_HALF <- rep(c("endocrine", "immune"),
                  c(length(ENDOCRINE_CLASSES), length(IMMUNE_CLASSES)))
INPUT_DIRECTION <- ifelse(INPUT_CLASSES == "Beta cell", -1, 1)

APPLICABLE_CLASSES <- c("Acinar cell", "Ductal cell",
                        "Endothelium Blood Vessel", "Endothelium Lymphatic",
                        "Fibroblast", "Neural", "Stromal")
REGIONS <- list(intra = "core", peri = "peri", "intra+peri" = c("core", "peri"))
MIN_OBJECTS_PER_DONOR <- 15L
# The size association inside donors lists each donor with 10 or more objects
# on the axis (the written method; the feature tests use 15).
MIN_OBJECTS_SIZE_ASSOCIATION <- 10L
MIN_PRESENT_PER_DONOR <- 5L
MIN_DONORS <- 10L

# Fields that exist only for fitted objects. The nine normal-score columns are
# added from the ready file.
TRAJECTORY_FIELDS <- c("pseudotime_raw", "pseudotime_rank", "paga_cluster",
                       "paga_x", "paga_y", "score_endocrine", "score_immune",
                       "donor_weight", "one_cell_shift", "few_endocrine_cells",
                       "outside_nd_size_range")

# Columns of the object table that repeat a column of the feature table.
COPIED_COLUMNS <- c(area_um2 = "core_area_um2",
                    n_intra_physical = "total_cells_core",
                    n_peri_physical = "total_cells_peri",
                    n_typed_intra_endocrine = "n_endocrine_core",
                    total_cells_core = "total_cells_core",
                    total_cells_peri = "total_cells_peri",
                    n_intra_beta = "n_core_Beta cell")
FRACTION_COLUMNS <- c(frac_beta = "Beta cell", frac_alpha = "Alpha cell",
                      frac_delta = "Delta cell",
                      frac_chga = "CHGA+ hormone-negative")

NOT_COMPARED <- list(
  list(quantity = "paga_x, paga_y, paga_cluster and the display_graph record",
       reason = paste("The display graph is built with scanpy, Leiden and",
                      "ForceAtlas2. It does not enter the score or the",
                      "pseudotime.")),
  list(quantity = "leiden_cluster, umap1, umap2",
       reason = "Composition embedding, not produced by this method."),
  list(quantity = paste("workbook_leiden_stability.csv,",
                        "workbook_endpoints.csv, workbook_contrasts.csv,",
                        "workbook_cluster_composition.csv,",
                        "workbook_marker_profiles.csv"),
       reason = "Not produced by this method."),
  list(quantity = "age_years, sex",
       reason = "Donor metadata. Their source is not an input of this script."),
  list(quantity = paste("measurements.setting_variants and the guard",
                        "variant_min_spearman"),
       reason = "Scores under other settings than the registered method."),
  list(quantity = paste("measurements.no_effect_simulation, the draws of",
                        "measurements.relabelling_test and the five",
                        "no_effect guards"),
       reason = "They rest on random draws of the producer."))

# ---- command line and files ------------------------------------------------

usage <- function() {
  paste("usage: Rscript reconstruct_balanced_pseudotime.R --features <csv>",
        "--objects <csv> --donors <csv> --ready <json> --out <json>",
        "[--model <csv>]")
}

parse_args <- function(argv) {
  required <- c("features", "objects", "donors", "ready", "out")
  keys <- c(required, "model")
  values <- list()
  i <- 1L
  while (i <= length(argv)) {
    arg <- argv[[i]]
    if (!startsWith(arg, "--")) stop("unexpected argument: ", arg)
    if (grepl("=", arg, fixed = TRUE)) {
      key <- sub("^--([^=]*)=.*$", "\\1", arg)
      value <- sub("^--[^=]*=", "", arg)
    } else {
      key <- substring(arg, 3L)
      if (i == length(argv)) stop("missing value for --", key)
      i <- i + 1L
      value <- argv[[i]]
    }
    if (!key %in% keys) stop("unknown option: --", key)
    values[[key]] <- value
    i <- i + 1L
  }
  missing <- setdiff(required, names(values))
  if (length(missing)) {
    stop("missing option: ", paste0("--", missing, collapse = ", "))
  }
  for (key in setdiff(names(values), "out")) {
    if (!file.exists(values[[key]])) stop("file not found: ", values[[key]])
  }
  values
}

sha256_file <- function(path) {
  if (exists("sha256sum", envir = asNamespace("tools"), inherits = FALSE)) {
    return(unname(tools::sha256sum(path)))
  }
  for (command in list("sha256sum", c("shasum", "-a", "256"))) {
    exe <- Sys.which(command[[1L]])
    if (nzchar(exe)) {
      out <- system2(exe, c(command[-1L], shQuote(path)), stdout = TRUE)
      return(sub("\\s.*$", "", out[[1L]]))
    }
  }
  stop("no SHA-256 tool: R 4.5 or a sha256sum command is needed")
}

script_path <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) sub("^--file=", "", file_arg[[1L]]) else NA_character_
}

# Tables are read as text so that an empty field stays distinct from a value.
read_text_table <- function(path) {
  read.csv(path, check.names = FALSE, colClasses = "character",
           na.strings = character(0), stringsAsFactors = FALSE)
}

need_columns <- function(table, columns, what) {
  absent <- setdiff(columns, names(table))
  if (length(absent)) stop(what, " lacks: ", paste(absent, collapse = ", "))
}

as_flag <- function(x, what) {
  out <- rep(NA, length(x))
  out[x %in% c("True", "TRUE", "true", "1")] <- TRUE
  out[x %in% c("False", "FALSE", "false", "0")] <- FALSE
  if (anyNA(out[nzchar(x)])) stop(what, ": value that is not True or False")
  out
}

as_number <- function(x, what) {
  out <- suppressWarnings(as.numeric(x))
  if (anyNA(out[nzchar(x)])) stop(what, ": value that is not a number")
  out
}

read_features <- function(path) {
  text <- read_text_table(path)
  labels <- c("qupath_object_id", "islet_id", "case_id", "donor_status",
              "object_class", "core_complete")
  numbers <- c("n_endocrine_core", "total_cells_core", "total_cells_peri",
               "core_area_um2",
               paste0("n_core_", c(INPUT_CLASSES, APPLICABLE_CLASSES)),
               paste0("n_peri_", c(INPUT_CLASSES, APPLICABLE_CLASSES)))
  need_columns(text, c(labels, "eligible_pair_current", numbers),
               "feature table")
  out <- text[, labels]
  out$eligible_pair_current <-
    as_flag(text$eligible_pair_current, "eligible_pair_current")
  for (column in numbers) out[[column]] <- as_number(text[[column]], column)
  if (anyNA(out)) stop("feature table: empty value in a column of the method")
  if (anyDuplicated(out$qupath_object_id)) {
    stop("feature table: repeated qupath_object_id")
  }
  out
}

# ---- the written method, steps 1 to 12 --------------------------------------

standardize <- function(x) {
  centred <- x - mean(x)
  centred / sqrt(mean(centred^2))
}

size_plane <- function(count, area) {
  cbind(standardize(log(count)), standardize(log(area)))
}

# Step 5. Reference objects of other donors, nearest first, ties in UUID order.
# Objects are held in UUID byte order, so a lower index is an earlier UUID.
comparison_sets <- function(plane, is_reference, case_id, exact_count = NULL) {
  reference <- which(is_reference)
  reference_case <- case_id[reference]
  lapply(seq_len(nrow(plane)), function(i) {
    candidates <- reference[reference_case != case_id[[i]]]
    if (!is.null(exact_count) && exact_count[[i]] %in% EXACT_COUNTS) {
      same <- candidates[exact_count[candidates] == exact_count[[i]]]
      if (length(same) >= EXACT_MINIMUM) return(same)
    }
    distance <- (plane[candidates, 1L] - plane[i, 1L])^2 +
      (plane[candidates, 2L] - plane[i, 2L])^2
    nearest <- candidates[order(distance, candidates)]
    nearest[seq_len(min(NEIGHBOURS, length(nearest)))]
  })
}

# Step 6. Weighted mid-rank share of the comparison set below the value.
percentile <- function(value, set_values, set_weights) {
  (sum(set_weights[set_values < value]) +
     0.5 * sum(set_weights[set_values == value])) / sum(set_weights)
}

# Step 7.
normal_score <- function(p) {
  p <- pmin(pmax(p, PERCENTILE_LIMITS[[1L]]), PERCENTILE_LIMITS[[2L]])
  pmin(pmax(qnorm(p), -NORMAL_SCORE_LIMIT), NORMAL_SCORE_LIMIT)
}

ranked_normal_score <- function(values, sets, reference_weight) {
  p <- vapply(seq_along(values), function(i) {
    members <- sets[[i]]
    percentile(values[[i]], values[members], reference_weight[members])
  }, numeric(1L))
  normal_score(p)
}

# Step 10. Donor-weighted standard deviation.
weighted_sd <- function(x, weight) {
  sqrt(sum(weight * (x - sum(weight * x))^2))
}

# Step 12. Donor-weighted mid-rank of every score.
weighted_midrank <- function(score, weight) {
  vapply(seq_along(score), function(i) {
    sum(weight[score < score[[i]]]) + 0.5 * sum(weight[score == score[[i]]])
  }, numeric(1L))
}

reconstruct <- function(features) {
  # Step 1.
  keep <- features$eligible_pair_current & features[["n_core_Beta cell"]] > 0
  fit <- features[keep, , drop = FALSE]
  fit <- fit[order(fit$qupath_object_id, method = "radix"), , drop = FALSE]
  n <- nrow(fit)
  if (n == 0L) stop("no object passes step 1")
  case_id <- fit$case_id
  n_endocrine <- fit$n_endocrine_core
  n_all <- fit$total_cells_core + fit$total_cells_peri
  area <- fit$core_area_um2
  if (any(n_endocrine < 1) || any(n_all < 1) || any(area <= 0)) {
    stop("a fitted object has no typed intra endocrine cell, no cell or no ",
         "area; the size planes need positive values")
  }

  # Step 2.
  fraction <- matrix(NA_real_, n, length(INPUT_CLASSES),
                     dimnames = list(NULL, INPUT_CLASSES))
  for (class in ENDOCRINE_CLASSES) {
    fraction[, class] <- fit[[paste0("n_core_", class)]] / n_endocrine
  }
  for (class in IMMUNE_CLASSES) {
    fraction[, class] <- (fit[[paste0("n_core_", class)]] +
                            fit[[paste0("n_peri_", class)]]) / n_all
  }

  # Step 3.
  is_reference <- fit$donor_status == REFERENCE_STATUS
  if (!any(is_reference)) stop("no reference object")
  objects_of_donor <- as.numeric(table(case_id)[case_id])
  reference_weight <- ifelse(is_reference, 1 / objects_of_donor, 0)
  reference_weight <- reference_weight / sum(reference_weight)
  donor_weight <- 1 / objects_of_donor
  donor_weight <- donor_weight / sum(donor_weight)

  # Steps 4 and 5.
  sets <- list(
    endocrine = comparison_sets(size_plane(n_endocrine, area), is_reference,
                                case_id, exact_count = n_endocrine),
    immune = comparison_sets(size_plane(n_all, area), is_reference, case_id))

  # Steps 6 and 7.
  z <- fraction
  for (j in seq_along(INPUT_CLASSES)) {
    z[, j] <- ranked_normal_score(fraction[, j], sets[[INPUT_HALF[[j]]]],
                                  reference_weight)
  }

  # Steps 8 and 9.
  centre <- colSums(reference_weight * z)
  signed <- sweep(sweep(z, 2L, centre, "-"), 2L, INPUT_DIRECTION, "*")

  # Step 10.
  half_sum <- cbind(
    endocrine = rowSums(signed[, INPUT_HALF == "endocrine", drop = FALSE]),
    immune = rowSums(signed[, INPUT_HALF == "immune", drop = FALSE]))
  half_scale <- apply(half_sum, 2L, weighted_sd, weight = donor_weight)
  half_score <- sweep(half_sum, 2L, half_scale, "/")

  # Steps 11 and 12.
  score_unrounded <- rowMeans(half_score)
  score <- round(score_unrounded, SCORE_DECIMALS)
  pseudotime <- weighted_midrank(score, donor_weight)

  nd_endocrine <- range(n_endocrine[is_reference])
  nd_all <- range(n_all[is_reference])
  list(
    fit = fit, n = n, uuid = fit$qupath_object_id, case_id = case_id,
    donor_status = fit$donor_status, is_reference = is_reference,
    n_endocrine = n_endocrine, n_all = n_all, area = area,
    fraction = fraction, reference_weight = reference_weight,
    donor_weight = donor_weight, sets = sets, z = z, centre = centre,
    signed = signed, half_sum = half_sum, half_scale = half_scale,
    half_score = half_score, score_unrounded = score_unrounded,
    score = score, pseudotime = pseudotime,
    few_endocrine_cells = n_endocrine <= 2,
    outside_endocrine = n_endocrine < nd_endocrine[[1L]] |
      n_endocrine > nd_endocrine[[2L]],
    outside_all = n_all < nd_all[[1L]] | n_all > nd_all[[2L]],
    nd_endocrine_range = nd_endocrine, nd_all_range = nd_all)
}

# ---- one-cell shift ----------------------------------------------------------

# Change of an object's pseudotime when one of its cells is added, removed or
# called another input class. Its comparison sets, the reference fractions, the
# centres, the scales and every other object stay fixed. Sixteen kinds of
# change: one cell of an immune input class added or removed, which moves the
# cell total and so all five immune fractions; one Beta cell called Alpha,
# Delta or CHGA+ hormone-negative when the object has two or more Beta cells;
# one cell of those three classes called Beta cell. The changed score is
# ranked among the unchanged scores of the other objects. One column per kind
# of change, NA where the change is not allowed. The shift is the largest
# absolute change of the object.
one_cell_changes <- function(rec) {
  fit <- rec$fit
  n <- rec$n
  columns <- list(endocrine = which(INPUT_HALF == "endocrine"),
                  immune = which(INPUT_HALF == "immune"))
  endocrine_count <- sapply(ENDOCRINE_CLASSES, function(class) {
    fit[[paste0("n_core_", class)]]
  })
  immune_count <- sapply(IMMUNE_CLASSES, function(class) {
    fit[[paste0("n_core_", class)]] + fit[[paste0("n_peri_", class)]]
  })

  changed_pseudotime <- function(i, half, new_fraction) {
    inputs <- columns[[half]]
    members <- rec$sets[[half]][[i]]
    weights <- rec$reference_weight[members]
    p <- vapply(seq_along(inputs), function(k) {
      percentile(new_fraction[[k]], rec$fraction[members, inputs[[k]]],
                 weights)
    }, numeric(1L))
    sums <- rec$half_sum[i, ]
    sums[[half]] <- sum((normal_score(p) - rec$centre[inputs]) *
                          INPUT_DIRECTION[inputs])
    new_score <- round(mean(sums / rec$half_scale), SCORE_DECIMALS)
    other_score <- rec$score[-i]
    other_weight <- rec$donor_weight[-i]
    sum(other_weight[other_score < new_score]) +
      0.5 * sum(other_weight[other_score == new_score]) +
      0.5 * rec$donor_weight[[i]]
  }

  changes <- list()
  add_change <- function(name, allowed, half, fraction_of) {
    change <- rep(NA_real_, n)
    for (i in which(allowed)) {
      change[[i]] <- changed_pseudotime(i, half, fraction_of(i)) -
        rec$pseudotime[[i]]
    }
    changes[[name]] <<- change
  }
  for (k in seq_along(IMMUNE_CLASSES)) {
    class <- IMMUNE_CLASSES[[k]]
    add_change(paste("one", class, "added"), rep(TRUE, n), "immune",
               function(i) {
                 count <- immune_count[i, ]
                 count[[k]] <- count[[k]] + 1
                 count / (rec$n_all[[i]] + 1)
               })
    add_change(paste("one", class, "removed"),
               immune_count[, k] >= 1 & rec$n_all - 1 >= 1, "immune",
               function(i) {
                 count <- immune_count[i, ]
                 count[[k]] <- count[[k]] - 1
                 count / (rec$n_all[[i]] - 1)
               })
  }
  beta <- match("Beta cell", ENDOCRINE_CLASSES)
  for (class in setdiff(ENDOCRINE_CLASSES, "Beta cell")) {
    k <- match(class, ENDOCRINE_CLASSES)
    add_change(paste("one Beta cell called", class),
               endocrine_count[, beta] >= 2, "endocrine",
               function(i) {
                 count <- endocrine_count[i, ]
                 count[[beta]] <- count[[beta]] - 1
                 count[[k]] <- count[[k]] + 1
                 count / rec$n_endocrine[[i]]
               })
    add_change(paste("one", class, "called Beta cell"),
               endocrine_count[, k] >= 1, "endocrine",
               function(i) {
                 count <- endocrine_count[i, ]
                 count[[beta]] <- count[[beta]] + 1
                 count[[k]] <- count[[k]] - 1
                 count / rec$n_endocrine[[i]]
               })
  }
  change <- do.call(cbind, changes)
  list(change = change,
       shift = apply(abs(change), 1L, max, na.rm = TRUE))
}

# ---- feature tests -----------------------------------------------------------

# Correlation of two variables, both residualized by least squares on an
# intercept and the covariates.
partial_correlation <- function(x, y, covariates) {
  design <- qr(cbind(1, covariates))
  suppressWarnings(cor(qr.resid(design, x), qr.resid(design, y)))
}

# Two-sided exact Wilcoxon signed-rank test of the donor coefficients.
signed_rank_p <- function(r, feature) {
  if (any(r == 0) || anyDuplicated(abs(r))) {
    stop(feature, ": zero or tied donor coefficients; the written method ",
         "gives the exact signed-rank test only")
  }
  wilcox.test(r, exact = TRUE)$p.value
}

# The 30 feature tests. An applicable class is ranked in the plane of its own
# denominator, standardized over all fitted objects, against the 200 nearest
# reference objects of other donors, with no exact matching. The covariates are
# fitted inside each donor. The q values cover every estimable row together.
feature_tests <- function(rec) {
  fit <- rec$fit
  covariates <- cbind(log(rec$n_all), log(rec$area))
  donors <- sort(unique(rec$case_id))
  status_of <- rec$donor_status[match(donors, rec$case_id)]

  test_feature <- function(feature, normal, present, target) {
    r <- rep(NA_real_, length(donors))
    for (d in seq_along(donors)) {
      rows <- which(rec$case_id == donors[[d]])
      if (length(rows) < MIN_OBJECTS_PER_DONOR ||
            sum(present[rows]) < MIN_PRESENT_PER_DONOR) next
      r[[d]] <- partial_correlation(normal[rows], target[rows],
                                    covariates[rows, , drop = FALSE])
      if (is.na(r[[d]])) {
        stop(feature, ": no partial correlation in donor ", donors[[d]])
      }
    }
    used <- !is.na(r)
    out <- list(percent_objects_present = 100 * mean(present),
                n_donors = sum(used),
                n_t1d_donors = sum(used & status_of == "T1D"),
                estimable = sum(used) >= MIN_DONORS,
                median_partial_r = NA_real_, n_donors_same_sign = NA_real_,
                p_value = NA_real_)
    if (out$estimable) {
      values <- r[used]
      out$median_partial_r <- median(values)
      out$n_donors_same_sign <-
        sum(sign(values) == sign(out$median_partial_r))
      out$p_value <- signed_rank_p(values, feature)
    }
    out
  }

  immune_in <- function(part) {
    Reduce(`+`, lapply(IMMUNE_CLASSES, function(class) {
      fit[[paste0("n_", part, "_", class)]]
    }))
  }
  results <- list()
  for (region in names(REGIONS)) {
    parts <- REGIONS[[region]]
    denominator <- Reduce(`+`, lapply(parts, function(part) {
      fit[[paste0("total_cells_", part)]] - immune_in(part)
    }))
    if (any(denominator < 1)) {
      stop("feature tests, ", region, ": an object has no cell outside the ",
           "five immune input classes; the written method leaves this open")
    }
    sets <- comparison_sets(size_plane(denominator, rec$area),
                            rec$is_reference, rec$case_id)
    for (class in APPLICABLE_CLASSES) {
      count <- Reduce(`+`, lapply(parts, function(part) {
        fit[[paste0("n_", part, "_", class)]]
      }))
      feature <- paste0(class, " [", region, "]")
      normal <- ranked_normal_score(count / denominator, sets,
                                    rec$reference_weight)
      results[[feature]] <- test_feature(feature, normal, count > 0, rec$score)
    }
  }
  for (j in seq_along(INPUT_CLASSES)) {
    feature <- paste0(INPUT_CLASSES[[j]], " [input]")
    other_half <- setdiff(colnames(rec$half_score), INPUT_HALF[[j]])
    results[[feature]] <- test_feature(feature, rec$z[, j],
                                       rec$fraction[, j] > 0,
                                       rec$half_score[, other_half])
  }

  p <- vapply(results, function(x) x$p_value, numeric(1L))
  q <- rep(NA_real_, length(p))
  q[!is.na(p)] <- p.adjust(p[!is.na(p)], method = "BH")
  for (k in seq_along(results)) results[[k]]$q_value <- q[[k]]
  results
}

# ---- measurements of the ready file ------------------------------------------

weighted_covariance <- function(x, y, weight) {
  sum(weight * (x - sum(weight * x)) * (y - sum(weight * y)))
}

spearman <- function(x, y) suppressWarnings(cor(x, y, method = "spearman"))

# Rank statistics between donors use the donor medians at the precision of the
# registered score (SCORE_DECIMALS), so that values equal in exact arithmetic
# rank as ties in either implementation.
ranked <- function(values) round(values, SCORE_DECIMALS)

kruskal_h <- function(values, groups) {
  unname(kruskal.test(ranked(values), factor(groups))$statistic)
}

donor_median <- function(rec, values) {
  donors <- sort(unique(rec$case_id))
  vapply(donors, function(d) median(values[rec$case_id == d]), numeric(1L))
}

# The measurements that follow from the fit without random draws, as one named
# vector. A name is the path of the value in the measurements record, joined
# with dots, as flatten_numbers() writes it.
measurement_values <- function(rec, one_cell, features) {
  values <- numeric(0)
  put <- function(key, value) {
    value <- as.numeric(value)
    names(value) <- if (length(value) == 1L) key else
      paste(key, seq_along(value), sep = ".")
    values <<- c(values, value)
  }
  weight <- rec$donor_weight
  donors <- sort(unique(rec$case_id))
  status_of <- rec$donor_status[match(donors, rec$case_id)]

  put("flags.few_endocrine_cells", sum(rec$few_endocrine_cells))
  put("flags.outside_nd_size_range",
      sum(rec$outside_endocrine | rec$outside_all))
  put("flags.outside_nd_endocrine_count_range", sum(rec$outside_endocrine))
  put("flags.outside_nd_all_cell_range", sum(rec$outside_all))
  put("flags.nd_endocrine_count_range", rec$nd_endocrine_range)
  put("flags.nd_all_cell_range", rec$nd_all_range)
  put("flags.median_one_cell_shift", median(one_cell$shift))

  # Signed change of the pseudotime per kind of change, over the objects where
  # the change is allowed. Re-calls are also given by endocrine cell count.
  size_class <- cut(rec$n_endocrine, c(1, 2, 5, 10, 30, Inf),
                    labels = c("2", "3-5", "6-10", "11-30", ">30"))
  put_change <- function(key, change) {
    put(paste0(key, ".n_objects"), length(change))
    put(paste0(key, ".median_change"), median(change))
    put(paste0(key, ".percent_moving_over_0_10"),
        100 * mean(abs(change) > 0.10))
  }
  for (name in colnames(one_cell$change)) {
    change <- one_cell$change[, name]
    allowed <- !is.na(change)
    key <- paste0("one_cell_changes.", name)
    put_change(key, change[allowed])
    if (grepl(" called ", name, fixed = TRUE)) {
      for (level in levels(size_class)) {
        put_change(paste0(key, ".by_endocrine_count.", level),
                   change[allowed & size_class %in% level])
      }
    }
  }

  endocrine <- rec$half_score[, "endocrine"]
  immune <- rec$half_score[, "immune"]
  put("donor_weighted_correlation_between_halves",
      weighted_covariance(endocrine, immune, weight) /
        sqrt(weighted_covariance(endocrine, endocrine, weight) *
               weighted_covariance(immune, immune, weight)))

  # Share of the donor-weighted variance of the score that each input's part
  # of the score carries.
  part <- sweep(rec$signed, 2L, 2 * rec$half_scale[INPUT_HALF], "/")
  total <- rowSums(part)
  for (j in seq_along(INPUT_CLASSES)) {
    put(paste0("input_share_of_score_variance.", INPUT_CLASSES[[j]]),
        weighted_covariance(part[, j], total, weight) /
          weighted_covariance(total, total, weight))
  }

  # Rank agreement of the score with the score that lacks one input. The half
  # that loses the input gets a new scale.
  for (j in seq_along(INPUT_CLASSES)) {
    kept <- INPUT_HALF == INPUT_HALF[[j]] & seq_along(INPUT_CLASSES) != j
    reduced <- rowSums(rec$signed[, kept, drop = FALSE])
    other_half <- setdiff(colnames(rec$half_score), INPUT_HALF[[j]])
    reduced_score <- (reduced / weighted_sd(reduced, weight) +
                        rec$half_score[, other_half]) / 2
    put(paste0("leave_one_input_out_spearman.", INPUT_CLASSES[[j]]),
        spearman(rec$score, reduced_score))
  }

  # The method applied without one donor. The change of an object is measured
  # from the full-fit scores ranked among the remaining objects.
  for (donor in donors) {
    refit <- reconstruct(features[features$case_id != donor, , drop = FALSE])
    at <- match(refit$uuid, rec$uuid)
    before <- weighted_midrank(rec$score[at], refit$donor_weight)
    change <- abs(refit$pseudotime - before)
    key <- paste0("leave_one_donor_out.", donor)
    put(paste0(key, ".n_remaining"), refit$n)
    put(paste0(key, ".spearman"), spearman(rec$score[at], refit$score))
    put(paste0(key, ".max_object_change"), max(change))
    put(paste0(key, ".p95_object_change"), quantile(change, 0.95, type = 7))
    put(paste0(key, ".objects_moved_over_0_05"), sum(change > 0.05))
    put(paste0(key, ".objects_moved_over_0_10"), sum(change > 0.10))
  }

  # Donors with fewer objects than the feature tests need are not listed.
  for (donor in donors) {
    rows <- rec$case_id == donor
    if (sum(rows) < MIN_OBJECTS_SIZE_ASSOCIATION) next
    key <- paste0("size_association_within_donor.", donor)
    put(paste0(key, ".n_objects"), sum(rows))
    put(paste0(key, ".spearman_endocrine_count"),
        spearman(rec$score[rows], rec$n_endocrine[rows]))
    put(paste0(key, ".spearman_total_cells"),
        spearman(rec$score[rows], rec$n_all[rows]))
    put(paste0(key, ".spearman_area"),
        spearman(rec$score[rows], rec$area[rows]))
  }

  tails <- list(highest_5_percent = rec$pseudotime >= 0.95,
                lowest_5_percent = rec$pseudotime <= 0.05)
  for (name in names(tails)) {
    in_tail <- tails[[name]]
    by_donor <- tapply(weight[in_tail], rec$case_id[in_tail], sum)
    put(paste0("tails.", name, ".n_objects"), sum(in_tail))
    put(paste0("tails.", name, ".n_donors"), length(by_donor))
    put(paste0("tails.", name, ".largest_donor_share"),
        max(by_donor) / sum(by_donor))
  }

  median_pseudotime <- donor_median(rec, rec$pseudotime)
  for (state in STATES) {
    of_state <- median_pseudotime[status_of == state]
    key <- paste0("disease_states.donor_median_by_status.", state)
    put(paste0(key, ".median"), median(of_state))
    put(paste0(key, ".minimum"), min(of_state))
    put(paste0(key, ".maximum"), max(of_state))
    put(paste0(key, ".n_donors"), length(of_state))
    put(paste0("disease_states.percent_objects_below_half.", state),
        100 * mean(rec$pseudotime[rec$donor_status == state] < 0.5))
  }
  kruskal <- kruskal.test(ranked(median_pseudotime), factor(status_of))
  put("disease_states.kruskal_wallis_h", kruskal$statistic)
  put("disease_states.kruskal_wallis_asymptotic_p", kruskal$p.value)
  pairs <- list(STATES[c(1L, 2L)], STATES[c(1L, 3L)], STATES[c(2L, 3L)])
  pair_p <- vapply(pairs, function(pair) {
    wilcox.test(ranked(median_pseudotime)[status_of == pair[[1L]]],
                ranked(median_pseudotime)[status_of == pair[[2L]]],
                exact = TRUE)$p.value
  }, numeric(1L))
  pair_holm <- p.adjust(pair_p, method = "holm")
  for (k in seq_along(pairs)) {
    key <- paste0("disease_states.pairwise_exact_mann_whitney.",
                  paste(pairs[[k]], collapse = " vs "))
    put(paste0(key, ".p_value"), pair_p[[k]])
    put(paste0(key, ".p_holm"), pair_holm[[k]])
  }

  put("relabelling_test.kruskal_wallis_h.observed", kruskal$statistic)
  put("relabelling_test.status_order_spearman.observed",
      spearman(ranked(median_pseudotime), match(status_of, STATES)))
  put("relabelling_test.kruskal_wallis_h_endocrine_half.observed",
      kruskal_h(donor_median(rec, endocrine), status_of))
  put("relabelling_test.kruskal_wallis_h_immune_half.observed",
      kruskal_h(donor_median(rec, immune), status_of))

  beta <- rec$fraction[, "Beta cell"]
  large <- rec$n_endocrine >= 10
  put("beta_share.spearman_all_objects", spearman(rec$pseudotime, beta))
  put("beta_share.spearman_ten_or_more_endocrine_cells",
      spearman(rec$pseudotime[large], beta[large]))
  tenth <- cut(rec$pseudotime[large],
               quantile(rec$pseudotime[large], seq(0, 1, 0.1), type = 7),
               include.lowest = TRUE)
  put("beta_share.median_by_pseudotime_decile_ten_or_more_endocrine_cells",
      tapply(beta[large], tenth, median))
  values
}

# The guards that follow from those measurements.
guard_values <- function(measured, reference_donors) {
  pick <- function(pattern) measured[grepl(pattern, names(measured))]
  nd_size <- measured[paste0("size_association_within_donor.", reference_donors,
                             ".spearman_endocrine_count")]
  c(leave_one_donor_out_min_spearman =
      min(pick("^leave_one_donor_out\\..*\\.spearman$")),
    leave_one_donor_out_max_object_change =
      max(pick("^leave_one_donor_out\\..*\\.max_object_change$")),
    leave_one_donor_out_max_p95_change =
      max(pick("^leave_one_donor_out\\..*\\.p95_object_change$")),
    leave_one_input_out_min_spearman =
      min(pick("^leave_one_input_out_spearman\\.")),
    largest_input_share = max(pick("^input_share_of_score_variance\\.")),
    reference_donor_size_spearman_abs_mean = abs(mean(nd_size)),
    tail_min_donors = min(pick("^tails\\..*\\.n_donors$")),
    tail_max_donor_share = max(pick("^tails\\..*\\.largest_donor_share$")))
}

# A nested record of the ready file as one named numeric vector. Names are
# joined with dots. A record of an array is named by its donor or its pair of
# groups, another array element by its position. Text is left out.
flatten_numbers <- function(x, key = NULL) {
  if (is.null(x)) return(setNames(NA_real_, key))
  if (!is.list(x)) {
    if (is.character(x)) return(NULL)
    return(setNames(as.numeric(x), key))
  }
  item_names <- names(x)
  if (is.null(item_names)) {
    item_names <- vapply(seq_along(x), function(k) {
      item <- x[[k]]
      if (is.list(item)) {
        for (id in c("omitted_donor", "case_id")) {
          if (!is.null(item[[id]])) return(as.character(item[[id]]))
        }
        if (!is.null(item$group_a)) {
          return(paste(item$group_a, "vs", item$group_b))
        }
      }
      as.character(k)
    }, character(1L))
  }
  unlist(lapply(seq_along(x), function(k) {
    flatten_numbers(x[[k]], paste(c(key, item_names[[k]]), collapse = "."))
  }))
}

guard_holds <- function(value, rule) {
  parts <- strsplit(rule, " ", fixed = TRUE)[[1L]]
  limit <- as.numeric(parts[[2L]])
  switch(parts[[1L]], ">=" = value >= limit, "<=" = value <= limit, NA)
}

# ---- donor-level model table -------------------------------------------------

# Ordinary least squares with the HC3 covariance and a 95% t interval.
ols_hc3 <- function(y, design) {
  cross_inverse <- solve(crossprod(design))
  estimate <- drop(cross_inverse %*% crossprod(design, y))
  residual <- drop(y - design %*% estimate)
  leverage <- rowSums((design %*% cross_inverse) * design)
  meat <- crossprod(design * (residual / (1 - leverage)))
  se <- sqrt(diag(cross_inverse %*% meat %*% cross_inverse))
  df <- nrow(design) - ncol(design)
  data.frame(term_code = colnames(design), estimate = estimate,
             ci_low = estimate - qt(0.975, df) * se,
             ci_high = estimate + qt(0.975, df) * se,
             p_value = 2 * pt(-abs(estimate / se), df),
             n_donors = nrow(design), residual_df = df,
             stringsAsFactors = FALSE)
}

# Donor median score on disease state, age and sex: all donors, then each
# donor left out in turn.
donor_model <- function(median_score, status, age, male, donor_id) {
  design <- cbind(const = 1, group_AAb = as.numeric(status == "Aab+"),
                  group_T1D = as.numeric(status == "T1D"), age_years = age,
                  male = as.numeric(male))
  fits <- lapply(c("", donor_id), function(omitted) {
    keep <- donor_id != omitted
    fit <- ols_hc3(median_score[keep], design[keep, , drop = FALSE])
    cbind(omitted_donor = omitted, fit, stringsAsFactors = FALSE)
  })
  do.call(rbind, fits)
}

# ---- comparison log ----------------------------------------------------------

new_log <- function() {
  rows <- list()
  add <- function(section, quantity, passed, text, ...) {
    rows[[length(rows) + 1L]] <<- c(
      list(section = section, quantity = quantity, passed = isTRUE(passed)),
      list(...))
    cat(sprintf("[%s] %-44s %s\n", if (isTRUE(passed)) "pass" else "FAIL",
                quantity, text))
  }
  # Largest absolute difference of a numeric quantity and where it occurs.
  # A value that is missing on both sides agrees.
  numeric <- function(section, quantity, mine, registered, id,
                      label = "UUID") {
    difference <- abs(as.numeric(mine) - as.numeric(registered))
    difference[is.na(mine) & is.na(registered)] <- 0
    unmatched <- sum(is.na(difference))
    worst <- if (all(is.na(difference))) NA_integer_ else which.max(difference)
    largest <- if (is.na(worst)) NA_real_ else difference[[worst]]
    where <- if (is.na(worst)) NA_character_ else as.character(id[[worst]])
    passed <- length(difference) > 0L && unmatched == 0L &&
      !is.na(largest) && largest <= TOLERANCE
    text <- sprintf("max |diff| = %.3e at %s %s (n = %d)", largest, label,
                    where, length(difference))
    if (unmatched) {
      text <- paste0(text, sprintf("; %d without a value on one side",
                                   unmatched))
    }
    add(section, quantity, passed, text, n = length(difference),
        max_abs_diff = largest, at = where, tolerance = TOLERANCE,
        n_unmatched = unmatched)
  }
  # A quantity that must be identical: flags, labels, counts.
  identical_values <- function(section, quantity, mine, registered, id,
                               label = "UUID") {
    differs <- is.na(mine) | is.na(registered) | mine != registered
    first <- if (any(differs)) as.character(id[[which(differs)[[1L]]]]) else
      NA_character_
    text <- sprintf("%d of %d differ", sum(differs), length(differs))
    if (any(differs)) {
      text <- paste0(text, sprintf("; first at %s %s", label, first))
    }
    add(section, quantity, length(differs) > 0L && !any(differs), text,
        n = length(differs), n_different = sum(differs), at = first)
  }
  section_passed <- function(section = NULL) {
    keep <- vapply(rows, function(r) {
      is.null(section) || r$section %in% section
    }, logical(1L))
    if (!any(keep)) return(NULL)
    all(vapply(rows[keep], function(r) r$passed, logical(1L)))
  }
  list(add = add, numeric = numeric, identical = identical_values,
       rows = function() rows, passed = section_passed)
}

# ---- comparisons -------------------------------------------------------------

compare_registration <- function(log, rec, ctx) {
  section <- "registration"
  ready <- ctx$ready
  registered_hash <- list(
    features = ready$input_sha256$trajectory_features,
    objects = ready$files[["workbook_object_scores.csv"]],
    donors = ready$files[["workbook_donor_scores.csv"]],
    model = ready$files[["workbook_model.csv"]])
  for (key in intersect(names(registered_hash), names(ctx$hashes))) {
    same <- identical(ctx$hashes[[key]], registered_hash[[key]])
    log$add(section, paste("sha256", key), same,
            if (same) "equals the hash in the ready file" else
              "differs from the hash in the ready file",
            sha256 = ctx$hashes[[key]])
  }
  log$add(section, "method id", identical(ready$method, METHOD),
          sprintf("ready file: %s", ready$method))
  settings <- ready$settings
  settings_same <- identical(as.integer(settings$neighbours), NEIGHBOURS) &&
    identical(as.integer(settings$exact_endocrine_count_up_to),
              max(EXACT_COUNTS)) &&
    identical(as.integer(settings$exact_minimum_reference), EXACT_MINIMUM) &&
    identical(as.numeric(unlist(settings$percentile_limits)),
              PERCENTILE_LIMITS) &&
    identical(as.numeric(settings$normal_score_limit), NORMAL_SCORE_LIMIT) &&
    identical(as.integer(settings$score_decimals), SCORE_DECIMALS) &&
    identical(settings$reference_status, REFERENCE_STATUS)
  log$add(section, "settings", settings_same,
          "neighbours, exact matching, limits, decimals, reference status")
  inputs <- ready$inputs
  inputs_same <- identical(vapply(inputs, function(x) x$source_class, ""),
                           INPUT_CLASSES) &&
    identical(vapply(inputs, function(x) x$half, ""), INPUT_HALF) &&
    all(vapply(inputs, function(x) as.numeric(x$direction), 0) ==
          INPUT_DIRECTION)
  log$add(section, "inputs", inputs_same,
          "nine classes, their halves and directions")
  if (!inputs_same) {
    stop("the ready file lists other inputs than the written method")
  }
  mine <- c(ctx$counts$n_objects, ctx$counts$n_composition_objects,
            ctx$counts$n_fitted, ctx$counts$n_donors,
            unlist(ctx$counts$fitted_by_status), ctx$counts$reference_donors,
            ctx$counts$reference_objects)
  by_status <- vapply(STATES, function(state) {
    value <- ready$fitted_by_status[[state]]
    if (is.null(value)) NA_real_ else as.numeric(value)
  }, numeric(1L))
  registered <- c(ready$n_objects, ready$n_composition_objects, ready$n_fitted,
                  ready$n_donors, by_status, ready$reference$n_donors,
                  ready$reference$n_objects)
  log$identical(section, "counts in the ready file", as.numeric(mine),
                as.numeric(registered),
                c("n_objects", "n_composition_objects", "n_fitted", "n_donors",
                  paste("fitted", STATES), "reference n_donors",
                  "reference n_objects"), label = "count")
}

compare_objects <- function(log, rec, ctx) {
  section <- "objects"
  objects <- ctx$objects
  features <- ctx$features
  ready <- ctx$ready
  composition <- features[features$eligible_pair_current, , drop = FALSE]

  log$add(section, "composition objects",
          setequal(objects$object_uuid, composition$qupath_object_id),
          sprintf("%d rows in the table, %d eligible feature rows",
                  nrow(objects), nrow(composition)),
          n_table = nrow(objects), n_features = nrow(composition))
  source <- features[match(objects$object_uuid, features$qupath_object_id), ]
  uuid <- objects$object_uuid
  log$identical(section, "case_id", source$case_id, objects$case_id, uuid)
  log$identical(section, "donor_status", source$donor_status,
                objects$donor_status, uuid)
  log$identical(section, "islet_id = case_id _ object_key", source$islet_id,
                paste0(objects$case_id, "_", objects$object_key), uuid)
  log$identical(section, "object_class", source$object_class,
                objects$object_class, uuid)
  log$identical(section, "core_complete", source$core_complete,
                objects$core_complete, uuid)
  for (column in names(COPIED_COLUMNS)) {
    log$numeric(section, column, source[[COPIED_COLUMNS[[column]]]],
                as_number(objects[[column]], column), uuid)
  }
  for (column in names(FRACTION_COLUMNS)) {
    class <- FRACTION_COLUMNS[[column]]
    log$numeric(section, column,
                source[[paste0("n_core_", class)]] / source$n_endocrine_core,
                as_number(objects[[column]], column), uuid)
  }

  fitted <- as_flag(objects$fitted, "fitted")
  marked <- uuid[which(fitted)]
  in_one_only <- length(setdiff(marked, rec$uuid)) +
    length(setdiff(rec$uuid, marked))
  log$add(section, "fitted objects", !anyNA(fitted) && in_one_only == 0L,
          sprintf("%d marked fitted, %d selected by step 1, %d in one only",
                  length(marked), rec$n, in_one_only),
          n_registered = length(marked), n_selected = rec$n,
          n_different = in_one_only)
  reason <- ifelse(uuid %in% rec$uuid, "Fitted", "No typed intra beta cell")
  log$identical(section, "reason", reason, objects$reason, uuid)
  filled <- as.matrix(objects[, ctx$trajectory_fields]) != ""
  rows_unfitted <- which(!fitted)
  rows_fitted <- which(fitted)
  unfitted_filled <- sum(rowSums(filled[rows_unfitted, , drop = FALSE]) > 0)
  log$add(section, "unfitted rows are empty", unfitted_filled == 0L,
          sprintf("%d of %d unfitted rows hold a trajectory field",
                  unfitted_filled, length(rows_unfitted)),
          n = length(rows_unfitted), n_different = unfitted_filled)
  fitted_empty <- sum(rowSums(!filled[rows_fitted, , drop = FALSE]) > 0)
  log$add(section, "fitted rows are complete", fitted_empty == 0L,
          sprintf("%d of %d fitted rows lack a trajectory field",
                  fitted_empty, length(rows_fitted)),
          n = length(rows_fitted), n_different = fitted_empty)

  for (j in seq_along(INPUT_CLASSES)) {
    log$numeric(section, ctx$z_column[[j]], rec$z[, j],
                ctx$registered(ctx$z_column[[j]]), rec$uuid)
  }
  for (j in seq_along(INPUT_CLASSES)) {
    log$numeric(section, paste("reference mean", ctx$z_column[[j]]),
                rec$centre[[j]], as.numeric(ready$inputs[[j]]$reference_mean),
                INPUT_CLASSES[[j]], label = "input")
  }
  for (half in c("endocrine", "immune")) {
    log$numeric(section, paste("half scale", half), rec$half_scale[[half]],
                as.numeric(ready$half_scales[[half]]), half, label = "half")
  }
  log$numeric(section, "score_endocrine", rec$half_score[, "endocrine"],
              ctx$registered("score_endocrine"), rec$uuid)
  log$numeric(section, "score_immune", rec$half_score[, "immune"],
              ctx$registered("score_immune"), rec$uuid)
  log$numeric(section, "pseudotime_raw (score)", rec$score,
              ctx$registered("pseudotime_raw"), rec$uuid)
  log$numeric(section, "score before rounding to 9 decimals",
              rec$score_unrounded, ctx$registered("pseudotime_raw"), rec$uuid)
  log$numeric(section, "pseudotime_rank (pseudotime)", rec$pseudotime,
              ctx$registered("pseudotime_rank"), rec$uuid)
  log$numeric(section, "donor_weight", rec$donor_weight,
              ctx$registered("donor_weight"), rec$uuid)
  at <- match(rec$uuid, objects$object_uuid)
  log$identical(section, "few_endocrine_cells", rec$few_endocrine_cells,
                as_flag(objects$few_endocrine_cells[at], "few_endocrine_cells"),
                rec$uuid)
  log$identical(section, "outside_nd_size_range",
                rec$outside_endocrine | rec$outside_all,
                as_flag(objects$outside_nd_size_range[at],
                        "outside_nd_size_range"), rec$uuid)
}

# Returns the reconstructed donor table.
compare_donors <- function(log, rec, ctx) {
  section <- "donors"
  donors <- ctx$donors
  composition <- ctx$features[ctx$features$eligible_pair_current, ,
                              drop = FALSE]
  donor_id <- sort(unique(composition$case_id))
  fitted_count <- function(d) sum(rec$case_id == d)
  per_donor <- function(values, summary) {
    vapply(donor_id, function(d) {
      x <- values[rec$case_id == d]
      if (length(x)) summary(x) else NA_real_
    }, numeric(1L))
  }
  quartile <- function(p) function(x) unname(quantile(x, p, type = 7))
  n_fitted <- vapply(donor_id, fitted_count, integer(1L))
  n_composition <- vapply(donor_id, function(d) {
    sum(composition$case_id == d)
  }, numeric(1L))
  values <- list(
    n_objects = n_fitted,
    median_score = per_donor(rec$score, median),
    q25 = per_donor(rec$score, quartile(0.25)),
    q75 = per_donor(rec$score, quartile(0.75)),
    min_score = per_donor(rec$score, min),
    max_score = per_donor(rec$score, max),
    median_pseudotime = per_donor(rec$pseudotime, median),
    q25_pseudotime = per_donor(rec$pseudotime, quartile(0.25)),
    q75_pseudotime = per_donor(rec$pseudotime, quartile(0.75)),
    median_score_endocrine = per_donor(rec$half_score[, "endocrine"], median),
    median_score_immune = per_donor(rec$half_score[, "immune"], median),
    n_composition_objects = n_composition,
    retained_share = n_fitted / n_composition)
  need_columns(donors, c("case_id", "donor_status", names(values)),
               "donor table")
  log$add(section, "donors", setequal(donors$case_id, donor_id) &&
            !anyDuplicated(donors$case_id),
          sprintf("%d rows in the table, %d donors with eligible objects", nrow(donors),
                  length(donor_id)))
  row <- match(donor_id, donors$case_id)
  status <- composition$donor_status[match(donor_id, composition$case_id)]
  log$identical(section, "donor_status (donor table)", status,
                donors$donor_status[row], donor_id, label = "donor")
  for (column in names(values)) {
    log$numeric(section, paste(column, "(donor table)"), values[[column]],
                as_number(donors[[column]][row], column), donor_id,
                label = "donor")
  }
  shares <- ctx$ready$retained_share_by_donor
  if (!is.null(shares)) {
    from_ready <- function(name) {
      vapply(donor_id, function(d) {
        value <- shares[[d]][[name]]
        if (is.null(value)) NA_real_ else as.numeric(value)
      }, numeric(1L))
    }
    log$numeric(section, "retained_share_by_donor (ready file)",
                c(n_fitted, n_composition, values$retained_share),
                c(from_ready("n_fitted"), from_ready("n_composition_objects"),
                  from_ready("retained_share")),
                rep(donor_id, 3L), label = "donor")
  }
  c(list(case_id = donor_id, donor_status = status, row = row), values)
}

compare_one_cell <- function(log, rec, ctx, one_cell) {
  log$numeric("one_cell_shift", "one_cell_shift", one_cell$shift,
              ctx$registered("one_cell_shift"), rec$uuid)
}

compare_feature_tests <- function(log, rec, ctx) {
  section <- "feature_tests"
  tests <- feature_tests(rec)
  registered <- ctx$ready$feature_results
  names(registered) <- vapply(registered, function(x) x$feature, "")
  log$add(section, "features", setequal(names(tests), names(registered)),
          sprintf("%d reconstructed, %d registered", length(tests),
                  length(registered)))
  feature <- intersect(names(tests), names(registered))
  field <- function(results, name) {
    vapply(results[feature], function(x) {
      value <- x[[name]]
      if (is.null(value)) NA_real_ else as.numeric(value)
    }, numeric(1L))
  }
  for (name in c("estimable", "n_donors", "n_t1d_donors")) {
    log$identical(section, paste(name, "(feature tests)"), field(tests, name),
                  field(registered, name), feature, label = "feature")
  }
  for (name in c("percent_objects_present", "median_partial_r",
                 "n_donors_same_sign", "p_value", "q_value")) {
    log$numeric(section, paste(name, "(feature tests)"), field(tests, name),
                field(registered, name), feature, label = "feature")
  }
}

# Returns notes on measurements that are reported and not compared.
compare_measurements <- function(log, rec, ctx, one_cell) {
  section <- "measurements"
  ready <- ctx$ready
  measured <- measurement_values(rec, one_cell, ctx$features)
  registered <- flatten_numbers(ready$measurements)
  group_of <- function(keys) sub("\\..*$", "", keys)
  for (group in unique(group_of(names(measured)))) {
    keys <- names(measured)[group_of(names(measured)) == group]
    # The relabelling record also holds draws, which are not compared.
    extra <- if (group == "relabelling_test") character(0) else
      setdiff(names(registered)[group_of(names(registered)) == group], keys)
    if (length(extra)) {
      log$add(section, paste0("measurements.", group), FALSE,
              sprintf("%d registered values without a reconstruction, first %s",
                      length(extra), extra[[1L]]))
    } else {
      log$numeric(section, paste0("measurements.", group), measured[keys],
                  registered[keys], keys, label = "value")
    }
  }

  guards <- guard_values(measured, unique(rec$case_id[rec$is_reference]))
  guard_record <- ready$guards[names(guards)]
  log$numeric(section, "guards (8 without random draws)", guards,
              vapply(guard_record, function(g) {
                if (is.null(g$value)) NA_real_ else as.numeric(g$value)
              }, numeric(1L)), names(guards), label = "guard")
  log$identical(section, "guard rules hold as registered",
                vapply(names(guards), function(name) {
                  guard_holds(guards[[name]], guard_record[[name]]$rule)
                }, logical(1L)),
                vapply(guard_record, function(g) isTRUE(g$passed), logical(1L)),
                names(guards), label = "guard")

  # A rank correlation moves when rounding error splits equal values, so this
  # one is taken from the registered half-scores, which were compared above.
  registered_endocrine <- ctx$registered("score_endocrine")
  registered_immune <- ctx$registered("score_immune")
  log$numeric(section, "spearman_between_halves (registered half-scores)",
              spearman(registered_endocrine, registered_immune),
              as.numeric(ready$measurements$spearman_between_halves),
              "spearman_between_halves", label = "value")
  split_ties <- function(mine, registered) {
    groups <- split(seq_along(mine), mine)
    groups <- groups[lengths(groups) > 1L]
    c(length(groups), sum(vapply(groups, function(rows) {
      length(unique(registered[rows])) > 1L
    }, logical(1L))))
  }
  ties <- split_ties(rec$half_score[, "endocrine"], registered_endocrine) +
    split_ties(rec$half_score[, "immune"], registered_immune)
  list(list(
    quantity = "measurements.spearman_between_halves, reconstructed",
    reason = sprintf(paste(
      "Reconstructed %.10f, registered %.10f. The reconstructed half-scores",
      "hold %d groups of equal values. Rounding error splits %d of them in",
      "the registered columns, which changes the ranks."),
      spearman(rec$half_score[, "endocrine"], rec$half_score[, "immune"]),
      as.numeric(ready$measurements$spearman_between_halves), ties[[1L]],
      ties[[2L]])))
}

compare_model <- function(log, rec, ctx, donor_table) {
  section <- "model"
  model <- ctx$model
  donors <- ctx$donors
  need_columns(model, c("term_code", "estimate", "ci_low", "ci_high",
                        "p_value", "omitted_donor", "n_donors", "residual_df"),
               "model table")
  need_columns(donors, c("age_years", "sex"), "donor table")
  used <- donor_table$n_objects > 0
  rows <- donor_table$row[used]
  sex <- donors$sex[rows]
  if (!all(sex %in% c("Female", "Male"))) {
    stop("donor table: sex is not Female or Male")
  }
  mine <- donor_model(donor_table$median_score[used], donor_table$donor_status[used],
                      as_number(donors$age_years[rows], "age_years"),
                      sex == "Male", donor_table$case_id[used])
  key <- function(table) paste(table$term_code, table$omitted_donor)
  log$add(section, "model rows", setequal(key(mine), key(model)) &&
            !anyDuplicated(key(model)),
          sprintf("%d reconstructed, %d registered", nrow(mine), nrow(model)))
  row <- match(key(mine), key(model))
  label <- ifelse(mine$omitted_donor == "", mine$term_code,
                  paste0(mine$term_code, " without donor ", mine$omitted_donor))
  for (column in c("estimate", "ci_low", "ci_high", "p_value", "n_donors",
                   "residual_df")) {
    log$numeric(section, paste(column, "(model table)"), mine[[column]],
                as_number(model[[column]][row], column), label, label = "term")
  }
}

# ---- main --------------------------------------------------------------------

run <- function(args) {
  tables <- intersect(c("features", "objects", "donors", "ready", "model"),
                      names(args))
  hashes <- lapply(args[tables], sha256_file)
  features <- read_features(args$features)
  objects <- read_text_table(args$objects)
  ready <- jsonlite::fromJSON(args$ready, simplifyVector = FALSE)
  z_column <- vapply(ready$inputs, function(x) x$column, "")
  trajectory_fields <- c(TRAJECTORY_FIELDS, z_column)
  need_columns(objects, c("object_uuid", "case_id", "donor_status",
                          "object_key", "object_class", "core_complete",
                          "fitted", "reason", names(COPIED_COLUMNS),
                          names(FRACTION_COLUMNS), trajectory_fields),
               "object table")
  if (anyDuplicated(objects$object_uuid)) stop("object table: repeated UUID")

  rec <- reconstruct(features)
  status_count <- function(state) sum(rec$donor_status == state)
  counts <- list(
    n_objects = nrow(features),
    n_composition_objects = sum(features$eligible_pair_current),
    n_fitted = rec$n, n_donors = length(unique(rec$case_id)),
    fitted_by_status = as.list(setNames(vapply(STATES, status_count, 0L),
                                        STATES)),
    reference_donors = length(unique(rec$case_id[rec$is_reference])),
    reference_objects = sum(rec$is_reference))
  cat(sprintf("Independent reconstruction of %s\n", METHOD))
  cat(sprintf(paste("Feature rows %d; composition objects %d; fitted %d;",
                    "donors %d (ND %d; Aab+ %d; T1D %d); reference %d donors,",
                    "%d objects\n"),
              counts$n_objects, counts$n_composition_objects, counts$n_fitted,
              counts$n_donors, status_count("ND"), status_count("Aab+"),
              status_count("T1D"), counts$reference_donors,
              counts$reference_objects))

  at <- match(rec$uuid, objects$object_uuid)
  ctx <- list(
    features = features, objects = objects, ready = ready, hashes = hashes,
    donors = read_text_table(args$donors), counts = counts,
    model = if (is.null(args$model)) NULL else read_text_table(args$model),
    z_column = z_column, trajectory_fields = trajectory_fields,
    # Registered values of the fitted objects, in the order of the
    # reconstruction.
    registered = function(column) as_number(objects[[column]][at], column))

  log <- new_log()
  compare_registration(log, rec, ctx)
  compare_objects(log, rec, ctx)
  donor_table <- compare_donors(log, rec, ctx)

  # The remaining parts build on the reconstructed scores. A part whose case
  # the written method leaves open is recorded as a failed comparison.
  notes <- NOT_COMPARED
  later <- function(section, part) {
    tryCatch(part(), error = function(e) {
      log$add(section, section, FALSE,
              paste("not reconstructed:", conditionMessage(e)))
      NULL
    })
  }
  if (isTRUE(log$passed())) {
    one_cell <- later("one_cell_shift", function() {
      changes <- one_cell_changes(rec)
      compare_one_cell(log, rec, ctx, changes)
      changes
    })
    later("feature_tests", function() compare_feature_tests(log, rec, ctx))
    if (!is.null(one_cell)) {
      notes <- c(notes, later("measurements", function() {
        compare_measurements(log, rec, ctx, one_cell)
      }))
    }
    if (is.null(ctx$model)) {
      notes <- c(notes, list(list(quantity = "workbook_model.csv",
                                  reason = "No --model argument.")))
    } else {
      later("model", function() compare_model(log, rec, ctx, donor_table))
    }
  } else {
    cat("One-cell shift, feature tests, measurements and model table: not",
        "reconstructed, a comparison above failed\n")
  }
  cat("Not compared:\n")
  for (note in notes) cat(sprintf("  %s: %s\n", note$quantity, note$reason))

  rows <- log$rows()
  sections <- c("registration", "objects", "donors", "one_cell_shift",
                "feature_tests", "measurements", "model")
  script <- script_path()
  list(
    method = METHOD,
    passed = isTRUE(log$passed()),
    tolerance = TOLERANCE,
    n_comparisons = length(rows),
    n_failed = sum(!vapply(rows, function(r) r$passed, logical(1L))),
    counts = counts,
    reference_means = as.list(setNames(rec$centre, z_column)),
    half_scales = as.list(rec$half_scale),
    nd_endocrine_count_range = rec$nd_endocrine_range,
    nd_all_cell_range = rec$nd_all_range,
    sections = setNames(lapply(sections, log$passed), sections),
    comparisons = rows,
    not_compared = notes,
    inputs = lapply(setNames(tables, tables), function(key) {
      list(file = basename(args[[key]]), sha256 = hashes[[key]])
    }),
    script = list(
      file = "data/generation/uniform/reconstruct_balanced_pseudotime.R",
      sha256 = if (is.na(script)) NULL else sha256_file(script)),
    r_version = R.version.string,
    jsonlite_version = as.character(utils::packageVersion("jsonlite")))
}

main <- function(argv) {
  args <- tryCatch(parse_args(argv), error = function(e) {
    message(conditionMessage(e), "\n", usage())
    NULL
  })
  if (is.null(args)) return(2L)
  receipt <- tryCatch(run(args), error = function(e) {
    message("Error: ", conditionMessage(e))
    list(method = METHOD, passed = FALSE, error = conditionMessage(e),
         r_version = R.version.string)
  })
  writeLines(jsonlite::toJSON(receipt, auto_unbox = TRUE, digits = NA,
                              pretty = TRUE, null = "null", na = "null"),
             args$out, useBytes = TRUE)
  if (is.null(receipt$error)) {
    cat(sprintf("%s: %d comparisons, %d failed, tolerance %.0e\n",
                if (receipt$passed) "PASSED" else "FAILED",
                receipt$n_comparisons, receipt$n_failed, TOLERANCE))
  }
  cat(sprintf("Receipt: %s\n", args$out))
  if (receipt$passed) 0L else 1L
}

if (sys.nframe() == 0L) {
  quit(save = "no", status = main(commandArgs(trailingOnly = TRUE)))
}
