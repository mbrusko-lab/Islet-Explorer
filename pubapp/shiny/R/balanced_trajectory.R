# ---------- The registered balanced score on the Trajectory tab: bins, feature fractions, labels and text ----------
# The Trajectory tab shows the registered ND-referenced balanced score (method id BALANCED_METHOD). These are the
# pure functions between the registered analysis and the module: donor-weighted bins of the axis, the cell-type
# fractions the registered feature tests describe, and the labels, statistics text and provenance lines of the tab
# and its CSV files. Nothing here fits a model.
#   ready     workbook_ready.json as jsonlite reads it (workbook_analysis()$ready)
#   features  the served feature table (barlow_features()): one row per object with its cell counts
# Cell classes are named with phenotype_text(). Regions are "intra", "peri (0–20 µm)" and
# "intra + peri (0–20 µm)"; the count columns of the feature table keep core / peri.

BALANCED_METHOD <- "nd_reference_balanced_percentile"

# The two scales of the pseudotime axis: the donor-balanced percentile of the score (0 to 1) and the score itself.
BALANCED_PT_SCALES <- c("Subject-balanced percentile" = "percentile", "Score" = "score")

# The immune inputs of the score. An applicable class is counted among the cells outside these five classes.
BALANCED_IMMUNE_INPUTS <- c("CD8a Tcell", "CD4 Tcell", "B cell", "Macrophage_LGALS3+", "Macrophage_LGALS3-")

# A registered region: the count columns it sums, its words in a sentence and its heading in a selector.
BALANCED_REGIONS <- list(
  "intra" = list(columns = "core", text = "intra", group = "Intra"),
  "peri" = list(columns = "peri", text = "peri (0–20 µm)", group = "Peri (0–20 µm)"),
  "intra+peri" = list(columns = c("core", "peri"), text = "intra + peri (0–20 µm)",
                      group = "Intra + peri (0–20 µm)"))

# ---- Donor-weighted bins of the axis ----

# The sum of `x` in each of `n_bins` bins; 0 for a bin without rows.
.balanced_bin_sums <- function(x, bin, n_bins) {
  out <- numeric(n_bins)
  if (length(x)) {
    sums <- rowsum(x, bin)
    out[as.integer(rownames(sums))] <- sums[, 1L]
  }
  out
}

#' The share of each group's weight in each bin of `pt`: a matrix with one row per level of `levels` and one
#' column per bin of cut(pt, breaks, include.lowest = TRUE). An entry is the weight of the group in the bin over the
#' weight of the group in all bins, so a row sums to 1 and a donor with many objects counts as much as a donor
#' with few when `weight` is the donor weight. A level without weight is a row of NA. Rows without a bin, a group
#' or a finite weight are left out.
balanced_weighted_shares <- function(pt, group, weight, breaks, levels) {
  pt <- suppressWarnings(as.numeric(pt))
  weight <- rep_len(suppressWarnings(as.numeric(weight)), length(pt))
  group <- as.character(group)
  levels <- as.character(levels)
  bin <- cut(pt, breaks, include.lowest = TRUE)
  n_bins <- nlevels(bin)
  bin <- as.integer(bin)
  kept <- !is.na(bin) & is.finite(weight) & !is.na(group)
  out <- matrix(NA_real_, nrow = length(levels), ncol = n_bins, dimnames = list(levels, NULL))
  for (k in seq_along(levels)) {
    i <- which(kept & group == levels[k])
    total <- sum(weight[i])
    if (length(i) && total > 0) out[k, ] <- .balanced_bin_sums(weight[i], bin[i], n_bins) / total
  }
  out
}

#' The weighted mean of `value` in each bin of cut(pt, breaks, include.lowest = TRUE):
#' sum(weight * value) / sum(weight) over the rows with a finite pt, value and weight. NA for a bin without weight.
balanced_weighted_bin_means <- function(pt, value, weight, breaks) {
  pt <- suppressWarnings(as.numeric(pt))
  value <- suppressWarnings(as.numeric(value))
  weight <- rep_len(suppressWarnings(as.numeric(weight)), length(pt))
  bin <- cut(pt, breaks, include.lowest = TRUE)
  n_bins <- nlevels(bin)
  bin <- as.integer(bin)
  i <- which(!is.na(bin) & is.finite(value) & is.finite(weight))
  total <- .balanced_bin_sums(weight[i], bin[i], n_bins)
  out <- rep(NA_real_, n_bins)
  filled <- total > 0
  out[filled] <- .balanced_bin_sums(weight[i] * value[i], bin[i], n_bins)[filled] / total[filled]
  out
}

# ---- The registered feature results ----

# A registered JSON table as a list of rows. jsonlite gives a list of rows, or a data frame when it simplified.
.balanced_rows <- function(x) {
  if (is.null(x)) return(list())
  if (is.data.frame(x)) return(lapply(seq_len(nrow(x)), function(i) lapply(x, `[[`, i)))
  x
}

# One field of a registered row as a scalar. NA when the JSON value is null.
.balanced_field <- function(row, name) {
  value <- row[[name]]
  if (is.null(value) || !length(value)) NA else value[[1L]]
}

.balanced_text <- function(rows, name) {
  vapply(rows, function(row) as.character(.balanced_field(row, name)), character(1))
}

.balanced_number <- function(rows, name) {
  vapply(rows, function(row) suppressWarnings(as.numeric(.balanced_field(row, name))), numeric(1))
}

.balanced_labels <- function(classes) if (length(classes)) phenotype_text(classes) else character()

#' The registered feature results as a selectInput's grouped choices: the feature ids, named by the public label of
#' their class, under "Inputs of the score" and one heading per region. A feature that is not estimable stays
#' listed.
balanced_feature_choices <- function(ready) {
  rows <- .balanced_rows(ready$feature_results)
  if (!length(rows)) return(list())
  id <- .balanced_text(rows, "feature")
  label <- .balanced_labels(.balanced_text(rows, "source_class"))
  role <- .balanced_text(rows, "role")
  region <- .balanced_text(rows, "region")
  groups <- c(list("Inputs of the score" = which(role %in% "input")),
              stats::setNames(lapply(names(BALANCED_REGIONS), function(r) which(role %in% "applicable" & region %in% r)),
                              vapply(BALANCED_REGIONS, `[[`, "", "group")))
  groups <- groups[lengths(groups) > 0L]
  lapply(groups, function(i) stats::setNames(id[i], label[i]))
}

#' The feature the selector opens on: "Beta cell [input]" when registered, else the first choice.
balanced_feature_default <- function(ready) {
  ids <- unlist(balanced_feature_choices(ready), use.names = FALSE)
  if (!length(ids)) return(NULL)
  if ("Beta cell [input]" %in% ids) "Beta cell [input]" else ids[[1L]]
}

#' The registered result of one feature as a list, or NULL when the id is not registered.
balanced_feature_row <- function(feature_id, ready) {
  if (length(feature_id) != 1L || is.na(feature_id)) return(NULL)
  for (row in .balanced_rows(ready$feature_results)) {
    if (identical(as.character(.balanced_field(row, "feature")), as.character(feature_id))) return(row)
  }
  NULL
}

# The half of the score an input belongs to: "endocrine" or "immune". An input is tested against the other half.
.balanced_input_half <- function(row, ready) {
  class <- as.character(.balanced_field(row, "source_class"))
  for (input in .balanced_rows(ready$inputs)) {
    half <- as.character(.balanced_field(input, "half"))
    if (identical(as.character(.balanced_field(input, "source_class")), class) &&
        half %in% c("endocrine", "immune")) return(half)
  }
  switch(as.character(.balanced_field(row, "target")), score_immune = "endocrine", score_endocrine = "immune",
         NA_character_)
}

# How a feature is counted in the feature table: the columns summed into its numerator and its denominator, the
# columns taken out of the denominator, and the denominator in words. NULL when the row does not say.
.balanced_definition <- function(row, ready) {
  class <- as.character(.balanced_field(row, "source_class"))
  role <- as.character(.balanced_field(row, "role"))
  if (is.na(class) || is.na(role)) return(NULL)
  if (role == "input") {
    half <- .balanced_input_half(row, ready)
    if (is.na(half)) return(NULL)
    if (half == "endocrine") {
      return(list(class = class, numerator = paste0("n_core_", class), denominator = "n_endocrine_core",
                  excluded = character(), text = "typed intra endocrine cells"))
    }
    return(list(class = class, numerator = paste0(c("n_core_", "n_peri_"), class),
                denominator = c("total_cells_core", "total_cells_peri"), excluded = character(),
                text = paste("all", BALANCED_REGIONS[["intra+peri"]]$text, "cells")))
  }
  region <- as.character(.balanced_field(row, "region"))
  if (role != "applicable" || !region %in% names(BALANCED_REGIONS)) return(NULL)
  region <- BALANCED_REGIONS[[region]]
  list(class = class, numerator = paste0("n_", region$columns, "_", class),
       denominator = paste0("total_cells_", region$columns),
       excluded = as.vector(outer(paste0("n_", region$columns, "_"), BALANCED_IMMUNE_INPUTS, paste0)),
       text = paste(region$text, "cells outside the five immune input classes"))
}

# The row sums of count columns of the feature table. A column the table lacks is an error: the table would not
# hold the classes the registered analysis names.
.balanced_count <- function(features, columns) {
  absent <- setdiff(columns, names(features))
  if (length(absent)) {
    stop("The feature table has no column ", paste(sQuote(absent, FALSE), collapse = ", "), call. = FALSE)
  }
  total <- numeric(nrow(features))
  for (column in columns) total <- total + suppressWarnings(as.numeric(features[[column]]))
  total
}

#' The fraction a registered feature test is about, for every row of the feature table:
#' data.frame(islet_id, value, numerator, denominator) with value = 100 * numerator / denominator, NA where the
#' denominator is not above zero. An endocrine input is its intra count over the typed intra endocrine cells. An
#' immune input is its intra + peri count over all intra + peri cells. An applicable class is its count in the
#' region over the region's cells outside the five immune input classes. NULL for an id that is not registered.
balanced_feature_values <- function(feature_id, ready, features) {
  row <- balanced_feature_row(feature_id, ready)
  definition <- if (is.null(row)) NULL else .balanced_definition(row, ready)
  if (is.null(definition) || is.null(features)) return(NULL)
  if (!"islet_id" %in% names(features)) stop("The feature table has no column 'islet_id'", call. = FALSE)
  numerator <- .balanced_count(features, definition$numerator)
  denominator <- .balanced_count(features, definition$denominator)
  if (length(definition$excluded)) denominator <- denominator - .balanced_count(features, definition$excluded)
  value <- rep(NA_real_, length(denominator))
  defined <- is.finite(denominator) & denominator > 0
  value[defined] <- 100 * numerator[defined] / denominator[defined]
  data.frame(islet_id = as.character(features[["islet_id"]]), value = value, numerator = numerator,
             denominator = denominator, stringsAsFactors = FALSE)
}

#' The y-axis title of a feature's fraction: its public label and its denominator, for example
#' "Endocrine Beta (% of typed intra endocrine cells)". NULL for an id that is not registered.
balanced_feature_axis_label <- function(feature_id, ready) {
  row <- balanced_feature_row(feature_id, ready)
  definition <- if (is.null(row)) NULL else .balanced_definition(row, ready)
  if (is.null(definition)) return(NULL)
  sprintf("%s (%% of %s)", phenotype_text(definition$class), definition$text)
}

# A p or q value after its symbol: "= 0.38" to two significant figures, "< 0.001" below that.
.balanced_p_text <- function(p) {
  p <- suppressWarnings(as.numeric(p))
  if (!is.finite(p)) return("not available")
  if (p < 0.001) return("< 0.001")
  paste("=", formatC(signif(p, 2), digits = 2, format = "fg", flag = "#"))
}

#' The registered test of one feature as the line under the scatter: the median within-donor partial correlation,
#' the donors behind it, the Wilcoxon signed-rank p and Benjamini-Hochberg q, and the share of objects holding the
#' class. An input is reported against the other half-score only, because its trend along the whole score is part
#' of the score. A feature that is not estimable gives the registered reason. "" for an id that is not registered.
balanced_feature_statistics <- function(feature_id, ready) {
  row <- balanced_feature_row(feature_id, ready)
  if (is.null(row)) return("")
  percent <- suppressWarnings(as.numeric(.balanced_field(row, "percent_objects_present")))
  present <- if (is.finite(percent)) sprintf(" Present in %.1f%% of objects.", percent) else ""
  input <- identical(as.character(.balanced_field(row, "role")), "input")
  lead <- ""
  other <- "other"
  if (input) {
    half <- .balanced_input_half(row, ready)
    if (!is.na(half)) other <- if (half == "endocrine") "immune" else "endocrine"
    lead <- sprintf("Input of the score%s. Its trend along pseudotime is built in. ",
                    if (is.na(half)) "" else sprintf(" (%s half)", half))
  }
  if (!isTRUE(.balanced_field(row, "estimable"))) {
    reason <- as.character(.balanced_field(row, "reason_not_estimable"))
    reason <- if (is.na(reason) || !nzchar(reason)) "no reason registered" else sub("[.[:space:]]+$", "", reason)
    return(paste0(lead, if (input) sprintf("The test uses the %s half-score only. ", other),
                  "Not estimable: ", reason, ".", present))
  }
  whole <- function(name) {
    value <- suppressWarnings(as.numeric(.balanced_field(row, name)))
    if (is.finite(value)) format(value, big.mark = ",", scientific = FALSE, trim = TRUE) else "NA"
  }
  r <- suppressWarnings(as.numeric(.balanced_field(row, "median_partial_r")))
  # Adding 0 turns a rounded negative zero into "0.00".
  r_text <- if (is.finite(r)) sprintf("= %.2f", round(r, 2) + 0) else "not available"
  paste0(lead,
         if (input) sprintf("Against the %s half-score only: ", other)
         else "Within-subject partial correlation with the score, holding log cell count and log intra area: ",
         sprintf("median r %s over %s subjects (%s T1D); same sign in %s; Wilcoxon signed-rank p %s; Benjamini–Hochberg q %s.",
                 r_text, whole("n_donors"), whole("n_t1d_donors"), whole("n_donors_same_sign"),
                 .balanced_p_text(.balanced_field(row, "p_value")), .balanced_p_text(.balanced_field(row, "q_value"))),
         present)
}

# A registered region or denominator in the public region words: "peri" becomes "peri (0–20 µm)" and "intra+peri"
# becomes "intra + peri (0–20 µm)". Other words are kept.
.balanced_public_regions <- function(x) {
  if (!length(x)) return(character())
  both <- "\u0001"
  x <- gsub("intra\\s*\\+\\s*peri", both, x, perl = TRUE)
  x <- gsub("\\bperi\\b", "peri (0\u201320 \u00b5m)", x, perl = TRUE)
  gsub(both, "intra + peri (0\u201320 \u00b5m)", x, fixed = TRUE)
}

#' Every registered feature result as the table of the CSV download, in registered order. `feature` is the
#' registered id; `class` is the public label of the class; `region` and `denominator` are the registered values in
#' the public region words; the other columns are the registered values.
balanced_feature_table <- function(ready) {
  rows <- .balanced_rows(ready$feature_results)
  whole <- function(name) as.integer(round(.balanced_number(rows, name)))
  data.frame(feature = .balanced_text(rows, "feature"),
             class = .balanced_labels(.balanced_text(rows, "source_class")),
             region = .balanced_public_regions(.balanced_text(rows, "region")),
             role = .balanced_text(rows, "role"),
             target = .balanced_text(rows, "target"),
             denominator = .balanced_public_regions(.balanced_text(rows, "denominator")),
             percent_objects_present = .balanced_number(rows, "percent_objects_present"),
             n_donors = whole("n_donors"),
             n_t1d_donors = whole("n_t1d_donors"),
             estimable = vapply(rows, function(row) isTRUE(.balanced_field(row, "estimable")), logical(1)),
             median_partial_r = .balanced_number(rows, "median_partial_r"),
             n_donors_same_sign = whole("n_donors_same_sign"),
             p_value = .balanced_number(rows, "p_value"),
             q_value = .balanced_number(rows, "q_value"),
             reason_not_estimable = .balanced_text(rows, "reason_not_estimable"),
             stringsAsFactors = FALSE)
}

# ---- Hover text and provenance ----

# A registered flag as TRUE / FALSE. The registered files write booleans as True / False.
.balanced_flag <- function(x, n) {
  if (!length(x)) return(rep(FALSE, n))
  flagged <- if (is.logical(x)) x %in% TRUE else toupper(as.character(x)) %in% "TRUE"
  rep_len(flagged, n)
}

#' The hover lines of an object's registered flags, each starting with "<br>": its largest one-cell shift when
#' finite, "1–2 intra endocrine cells" and "Outside the ND size range" when flagged. "" when nothing applies.
balanced_flag_lines <- function(few_endocrine_cells, outside_nd_size_range, one_cell_shift) {
  n <- max(length(few_endocrine_cells), length(outside_nd_size_range), length(one_cell_shift))
  if (!n) return(character())
  shift <- suppressWarnings(as.numeric(one_cell_shift))
  shift <- if (length(shift)) rep_len(shift, n) else rep(NA_real_, n)
  paste0(ifelse(is.finite(shift), sprintf("<br>Largest one-cell shift: %.2f", shift), ""),
         ifelse(.balanced_flag(few_endocrine_cells, n), "<br>1–2 intra endocrine cells", ""),
         ifelse(.balanced_flag(outside_nd_size_range, n), "<br>Outside the ND size range", ""))
}

#' The provenance lines of the registered score for a CSV header: the method id, the objects and donors on the
#' axis, the ND reference, the inputs of each half with their direction, the meaning of the two scales and the
#' limits of the ordering. A line is left out when the registered file lacks its counts.
balanced_provenance <- function(ready) {
  count <- function(x) {
    x <- suppressWarnings(as.numeric(if (is.null(x) || !length(x)) NA else x[[1L]]))
    if (is.finite(x)) format(x, big.mark = ",", scientific = FALSE, trim = TRUE) else NA_character_
  }
  method <- if (is.null(ready$method) || !length(ready$method)) BALANCED_METHOD else as.character(ready$method[[1L]])
  lines <- paste("Method:", method)

  by_status <- ready$fitted_by_status
  statuses <- c(intersect(c("ND", "Aab+", "T1D"), names(by_status)), setdiff(names(by_status), c("ND", "Aab+", "T1D")))
  status_counts <- vapply(statuses, function(s) count(by_status[[s]]), character(1))
  n_fitted <- count(ready$n_fitted)
  n_donors <- count(ready$n_donors)
  if (!is.na(n_fitted) && !is.na(n_donors)) {
    listed <- !is.na(status_counts)
    lines <- c(lines, sprintf("Objects: %s with at least one typed intra β cell from %s subjects%s", n_fitted, n_donors,
                              if (any(listed)) sprintf(" (%s)", paste(statuses[listed], status_counts[listed],
                                                                      collapse = "; ")) else ""))
  }

  reference <- ready$reference
  status <- if (is.null(reference$status) || !length(reference$status)) "ND" else as.character(reference$status[[1L]])
  reference_donors <- count(reference$n_donors)
  reference_objects <- count(reference$n_objects)
  if (!is.na(reference_donors) && !is.na(reference_objects)) {
    lines <- c(lines, sprintf(
      "Reference: %s %s subjects (%s objects), equal weight per subject; an %s object is compared with the other %s subjects",
      reference_donors, status, reference_objects, status, status))
  }

  inputs <- .balanced_rows(ready$inputs)
  half_text <- function(half, denominator) {
    rows <- Filter(function(row) identical(as.character(.balanced_field(row, "half")), half), inputs)
    if (!length(rows)) return(NULL)
    direction <- .balanced_number(rows, "direction")
    sign <- ifelse(!is.finite(direction) | direction == 0, "", ifelse(direction < 0, " (−1)", " (+1)"))
    sprintf("%s half, %% of %s: %s", half, denominator,
            paste0(.balanced_labels(.balanced_text(rows, "source_class")), sign, collapse = ", "))
  }
  halves <- c(half_text("endocrine", "typed intra endocrine cells"),
              half_text("immune", paste("all", BALANCED_REGIONS[["intra+peri"]]$text, "cells")))
  if (length(halves)) {
    lines <- c(lines, paste0("Inputs: ", paste(halves, collapse = "; "), "; at +1 a higher ", status,
                             "-referenced percentile raises the score, at −1 it lowers it"))
  }

  if (!is.na(n_donors)) {
    lines <- c(lines, sprintf(
      "Pseudotime: subject-balanced percentile of the score; every subject is 1/%s of the axis; score 0 is the %s mean",
      n_donors, status))
  }
  c(lines, "No root object. Cross-sectional ordering; chronology is unknown.")
}
