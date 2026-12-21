# Registered cohort analyses for the object embedding and donor-level summaries.
WORKBOOK_METHOD <- "nd_reference_balanced_percentile"
WORKBOOK_COLUMNS <- list(
  object_scores = c(
    "object_uuid", "case_id", "donor_status", "object_key", "object_class", "pseudotime_raw",
    "leiden_cluster", "umap1", "umap2", "area_um2", "frac_alpha", "frac_beta", "frac_delta", "frac_chga",
    "paga_x", "paga_y", "paga_cluster", "pseudotime_rank", "total_cells_core", "total_cells_peri",
    "fitted", "n_intra_beta", "n_typed_intra_endocrine", "score_endocrine", "score_immune", "donor_weight",
    "one_cell_shift", "few_endocrine_cells", "outside_nd_size_range"
  ),
  donor_scores = c(
    "case_id", "donor_status", "age_years", "sex", "n_objects", "median_score", "median_pseudotime",
    "q25_pseudotime", "q75_pseudotime", "n_composition_objects", "retained_share"
  ),
  model = c("term", "estimate", "ci_low", "ci_high", "p_value", "omitted_donor"),
  leiden_stability = c("resolution", "perturbation", "replicate", "ari", "n_shared", "n_clusters", "selected"),
  endpoints = c("case_id", "donor_status", "endpoint", "numerator", "denominator", "percent"),
  contrasts = c("endpoint", "group_a", "group_b", "estimate_pp", "ci_low_pp", "ci_high_pp", "p_adj"),
  cluster_composition = c(
    "leiden_cluster", "phenotype", "source_phenotype", "percent", "n_donors", "n_donors_total", "numerator",
    "denominator", "endocrine_denominator", "percent_of_typed_endocrine"
  ),
  marker_profiles = c("phenotype", "source_phenotype", "marker", "positive", "callable", "percent")
)

.workbook_cache <- new.env(parent = emptyenv())

# One whole number from the provenance record, or NA when the record holds anything else.
workbook_count <- function(x) {
  if (is.numeric(x) && length(x) == 1L && is.finite(x) && x == floor(x)) as.integer(x) else NA_integer_
}

# TRUE where two values differ by more than the tolerance or one of them is missing. Two decimals exactly one
# tolerance apart can be stored slightly further apart, so the limit has a small margin.
workbook_differs <- function(a, b, tolerance = 1e-9) {
  gap <- abs(suppressWarnings(as.numeric(a)) - suppressWarnings(as.numeric(b)))
  !is.finite(gap) | gap > tolerance * 1.001
}

# The True / False spelling of the registered tables as logical values.
workbook_flag <- function(x) {
  if (is.logical(x)) {
    return(x)
  }
  text <- as.character(x)
  flag <- rep(NA, length(text))
  flag[text %in% c("True", "TRUE", "true")] <- TRUE
  flag[text %in% c("False", "FALSE", "false")] <- FALSE
  if (any(!is.na(text) & is.na(flag))) stop("A registered object flag is not True or False.", call. = FALSE)
  flag
}

# The weighted percentile of a score: the weight of the objects with a smaller score plus half the weight of the
# objects with the same score.
workbook_weighted_percentile <- function(score, weight) {
  level <- match(score, sort(unique(score)))
  tied <- as.numeric(tapply(weight, level, sum))
  (cumsum(tied) - tied / 2)[level]
}

# The fitted rows of the object table, after their trajectory fields are checked against the method, the
# provenance record and the donor table. The two object flags are returned as logical values.
workbook_trajectory_scores <- function(objects, donors, ready, fitted, resolution) {
  fail <- function(...) stop(..., call. = FALSE)
  if (!identical(ready[["method"]], WORKBOOK_METHOD)) {
    fail("The registered pseudotime method is not ", WORKBOOK_METHOD, ".")
  }
  guards <- if (is.list(ready[["guards"]])) ready[["guards"]] else list()
  passed <- vapply(guards, function(g) is.list(g) && isTRUE(g[["passed"]]), logical(1))
  if (!isTRUE(ready[["guards_passed"]]) || !length(passed) || !all(passed)) {
    failed <- paste(names(guards)[!passed], collapse = ", ")
    fail("The registered pseudotime guards did not all pass", if (nzchar(failed)) paste0(": ", failed), ".")
  }
  retired <- names(ready)[startsWith(names(ready), "root_") |
    names(ready) %in% c("geometric_reference_uuid", "nd_comparator_uuid")]
  if (length(retired)) {
    fail("The registered record carries a retired root field: ", paste(retired, collapse = ", "), ".")
  }
  inputs <- if (is.list(ready[["inputs"]])) ready[["inputs"]] else list()
  inputs <- vapply(inputs, function(i) {
    column <- if (is.list(i)) i[["column"]] else NULL
    if (is.character(column) && length(column) == 1L) column else NA_character_
  }, character(1))
  if (length(inputs) != 9L || anyNA(inputs) || anyDuplicated(inputs) || !all(inputs %in% names(objects))) {
    fail("The registered record does not name nine input columns of the object table.")
  }

  measures <- c(
    "pseudotime_raw", "pseudotime_rank", "paga_x", "paga_y", "score_endocrine", "score_immune", "donor_weight",
    unname(inputs), "one_cell_shift"
  )
  flags <- c("few_endocrine_cells", "outside_nd_size_range")
  if (any(!is.na(objects[!fitted, c(measures, "paga_cluster", flags), drop = FALSE]))) {
    fail("An excluded object has registered trajectory values.")
  }
  trajectory <- objects[fitted, , drop = FALSE]
  if (!nrow(trajectory)) fail("The registered object table has no fitted object.")
  for (flag in flags) trajectory[[flag]] <- workbook_flag(trajectory[[flag]])
  if (any(!is.finite(as.matrix(trajectory[measures]))) || anyNA(trajectory[c("paga_cluster", flags)])) {
    fail("A fitted object has a missing or non-finite trajectory value.")
  }

  n_donors <- length(unique(trajectory$case_id))
  if (!identical(workbook_count(ready[["n_fitted"]]), nrow(trajectory))) {
    fail("The registered count of fitted objects differs from the object table.")
  }
  if (!identical(workbook_count(ready[["n_donors"]]), n_donors)) {
    fail("The registered count of subjects differs from the fitted objects.")
  }
  by_status <- ready[["fitted_by_status"]]
  observed <- as.list(table(trajectory$donor_status))
  states <- union(names(by_status), names(observed))
  tally <- function(x) {
    vapply(states, function(s) if (is.null(x[[s]])) 0L else workbook_count(x[[s]]), integer(1), USE.NAMES = FALSE)
  }
  if (!is.list(by_status) || !identical(tally(by_status), tally(observed))) {
    fail("The registered counts of fitted objects by disease state differ from the object table.")
  }
  reference <- if (is.list(ready[["reference"]])) ready[["reference"]] else list()
  nd <- trajectory$donor_status == "ND"
  if (!identical(reference[["status"]], "ND") || !identical(workbook_count(reference[["n_objects"]]), sum(nd)) ||
      !identical(workbook_count(reference[["n_donors"]]), length(unique(trajectory$case_id[nd])))) {
    fail("The registered reference is not the fitted ND objects.")
  }
  registered_resolution <- ready[["selected_resolution"]]
  if (!is.numeric(registered_resolution) || length(registered_resolution) != 1L ||
      workbook_differs(registered_resolution, resolution)) {
    fail("The registered Leiden resolution differs from the selected resolution.")
  }

  weights <- split(trajectory$donor_weight, trajectory$case_id)
  if (any(vapply(weights, function(w) diff(range(w)) > 1e-12, logical(1))) ||
      any(workbook_differs(vapply(weights, sum, numeric(1)), 1 / n_donors))) {
    fail("The registered subject weights do not give each subject one value and the same total.")
  }
  halves <- (trajectory$score_endocrine + trajectory$score_immune) / 2
  if (any(workbook_differs(trajectory$pseudotime_raw, round(halves, 9)))) {
    fail("The registered score is not the mean of its two half-scores.")
  }
  percentile <- workbook_weighted_percentile(trajectory$pseudotime_raw, trajectory$donor_weight)
  if (any(trajectory$pseudotime_rank < 0 | trajectory$pseudotime_rank > 1) ||
      any(workbook_differs(trajectory$pseudotime_rank, percentile))) {
    fail("The registered pseudotime is not the subject-weighted percentile of the score.")
  }

  eligible_members <- split(seq_len(nrow(objects)), objects$case_id)
  donor_ids <- as.character(donors$case_id)
  if (anyDuplicated(donor_ids) || !setequal(donor_ids, names(eligible_members))) {
    fail("The subject table does not list each subject with eligible objects once.")
  }
  eligible_members <- eligible_members[donor_ids]
  members <- split(seq_len(nrow(trajectory)), factor(trajectory$case_id, levels = donor_ids))
  donor_states <- vapply(eligible_members, function(i) {
    paste(unique(objects$donor_status[i]), collapse = ", ")
  }, character(1))
  if (!isTRUE(all(donors$donor_status == donor_states))) {
    fail("A subject's disease state differs between the subject table and its eligible objects.")
  }
  if (!isTRUE(all(donors$n_objects == lengths(members)))) {
    fail("A subject's object count differs from its fitted objects.")
  }
  if (!isTRUE(all(donors$n_composition_objects == lengths(eligible_members)))) {
    fail("A subject's count of eligible objects differs from the object table.")
  }
  has_fit <- lengths(members) > 0L
  medians <- vapply(members[has_fit], function(i) stats::median(trajectory$pseudotime_rank[i]), numeric(1))
  if (any(workbook_differs(donors$median_pseudotime[has_fit], medians))) {
    fail("A subject's median pseudotime differs from its fitted objects.")
  }
  summary_fields <- c("median_score", "median_pseudotime", "q25_pseudotime", "q75_pseudotime")
  if (any(!is.na(donors[!has_fit, summary_fields]))) {
    fail("A subject without fitted objects has registered trajectory summaries.")
  }
  if (any(workbook_differs(donors$retained_share, donors$n_objects / donors$n_composition_objects, 1e-12))) {
    fail("A subject's retained share is not its fitted objects divided by its eligible objects.")
  }
  trajectory
}

# Rebuild the display endpoint from the registered, physically eligible cell inventory.
# Whole-tissue cells occur once per donor here, including cells outside endocrine objects.
workbook_public_endpoints <- function(endpoints, cell_path) {
  con <- islet_duckdb_connection()
  relation <- islet_parquet_relation(cell_path, con)
  counts <- DBI::dbGetQuery(con, paste(
    "SELECT CAST(case_id AS VARCHAR) AS case_id, phenotype, count(*) AS cells",
    "FROM", relation, "WHERE edge_adjusted_physical_eligible GROUP BY 1, 2"))
  counts$unclassified <- ifelse(phenotype_is_unclassified(counts$phenotype), counts$cells, 0)
  census <- stats::aggregate(cbind(cells, unclassified) ~ case_id, counts, sum)
  rows <- which(endpoints$endpoint == "unclassified")
  i <- match(endpoints$case_id[rows], census$case_id)
  if (anyNA(i) || anyDuplicated(i) || length(i) != nrow(census) ||
      !all(endpoints$denominator[rows] == census$cells[i])) {
    stop("The whole-tissue cell inventory and registered subject denominators disagree.")
  }
  endpoints$numerator[rows] <- census$unclassified[i]
  endpoints$percent[rows] <- 100 * census$unclassified[i] / census$cells[i]
  endpoints
}

# Follow the registered donor contrast design. Both endpoints share one six-test BH family.
workbook_public_contrasts <- function(contrasts, endpoints) {
  d <- endpoints[endpoints$endpoint == "unclassified" & is.finite(endpoints$percent), , drop = FALSE]
  for (i in which(contrasts$endpoint == "unclassified")) {
    a <- d$percent[d$donor_status == contrasts$group_a[i]]
    b <- d$percent[d$donor_status == contrasts$group_b[i]]
    if (min(length(a), length(b)) < 2L) stop("A registered subject comparison has fewer than two values per group.")
    estimate <- mean(a) - mean(b)
    if (stats::var(a) + stats::var(b) > 0) {
      test <- stats::t.test(a, b, var.equal = FALSE)
      interval <- test$conf.int
      p <- test$p.value
    } else {
      interval <- rep(estimate, 2L)
      p <- as.numeric(estimate == 0)
    }
    contrasts[i, c("estimate_pp", "ci_low_pp", "ci_high_pp", "p_value", "n_group_a", "n_group_b")] <-
      list(estimate, interval[1], interval[2], p, length(a), length(b))
  }
  contrasts$p_adj <- stats::p.adjust(contrasts$p_value, method = "BH")
  contrasts
}

workbook_analysis <- function(root = data_path()) {
  manifest <- file.path(root, "manifest.json")
  if (!file.exists(manifest)) {
    return(NULL)
  }
  stat <- file.info(manifest)
  key <- paste(normalizePath(manifest), stat$size, as.numeric(stat$mtime), sep = "|")
  if (identical(.workbook_cache$key, key)) {
    return(.workbook_cache$tables)
  }
  registry <- jsonlite::read_json(manifest, simplifyVector = FALSE)$artifacts
  entries <- paste0("workbook_", names(WORKBOOK_COLUMNS))
  tables <- NULL
  if (any(c(entries, "workbook_ready") %in% names(registry))) {
    if (!all(entries %in% names(registry))) stop("The cohort analysis registry is incomplete.", call. = FALSE)
    tables <- stats::setNames(lapply(names(WORKBOOK_COLUMNS), function(name) {
      entry <- registry[[paste0("workbook_", name)]]
      filename <- paste0("workbook_", name, ".csv")
      if (!identical(entry$relative_path, filename) && !identical(entry$relative_path, file.path("analysis", filename))) {
        stop("Invalid registered cohort analysis path.", call. = FALSE)
      }
      path <- file.path(root, entry$relative_path)
      if (!file.exists(path) || !identical(entry$sha256, digest::digest(file = path, algo = "sha256", serialize = FALSE))) {
        stop(paste("Invalid cohort analysis file", filename), call. = FALSE)
      }
      x <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA", "NaN"))
      missing <- setdiff(WORKBOOK_COLUMNS[[name]], names(x))
      if (length(missing)) stop(paste(filename, "is missing", paste(missing, collapse = ", ")), call. = FALSE)
      for (col in intersect(c("case_id", "leiden_cluster", "omitted_donor"), names(x))) x[[col]] <- as.character(x[[col]])
      x
    }), names(WORKBOOK_COLUMNS))
    objects <- tables$object_scores
    fractions <- as.matrix(objects[, c("frac_alpha", "frac_beta", "frac_delta", "frac_chga")])
    if (!nrow(objects) || anyNA(objects$object_uuid) || anyDuplicated(objects$object_uuid) ||
      anyDuplicated(objects[c("case_id", "object_key")]) || any(!is.finite(fractions)) ||
      any(fractions < 0 | fractions > 1) || any(abs(rowSums(fractions) - 1) > 1e-5)) {
      stop("Invalid registered object keys or fitted endocrine fractions.", call. = FALSE)
    }
    selected <- unique(tables$leiden_stability$resolution[as.logical(tables$leiden_stability$selected)])
    if (length(selected) != 1L || !is.finite(selected)) stop("The registered Leiden resolution is ambiguous.", call. = FALSE)
    descriptor <- registry[["workbook_ready"]]
    if (is.null(descriptor) || !descriptor$relative_path %in% c("workbook_ready.json", "analysis/workbook_ready.json")) stop("Missing workbook analysis provenance.")
    ready_path <- file.path(root, descriptor$relative_path)
    if (!identical(descriptor$sha256, digest::digest(file = ready_path, algo = "sha256", serialize = FALSE))) stop("Invalid workbook provenance checksum.")
    ready <- jsonlite::read_json(ready_path, simplifyVector = FALSE)
    files <- unlist(ready$files)
    for (k in entries) {
      if (!identical(unname(files[paste0(k, ".csv")]), registry[[k]]$sha256)) {
        stop("The cohort tables are drawn from different analyses.", call. = FALSE)
      }
    }
    fitted <- as.logical(objects$fitted)
    counts <- objects$n_intra_beta
    endocrine <- objects$n_typed_intra_endocrine
    if (anyNA(fitted) || any(!is.finite(counts) | counts < 0 | counts != floor(counts)) ||
        any(!is.finite(endocrine) | endocrine < 1 | counts > endocrine) ||
        any(abs(objects$frac_beta - counts / endocrine) > 1e-7) ||
        !all(fitted == (counts > 0)) ||
        !identical(as.integer(ready$n_composition_objects), nrow(objects)) ||
        any(!is.finite(as.matrix(objects[c("umap1", "umap2")])))) {
      stop("The registered composition roster or intra β-cell eligibility is inconsistent.", call. = FALSE)
    }
    tables$trajectory_scores <- workbook_trajectory_scores(objects, tables$donor_scores, ready, fitted, selected[[1L]])
    uniform_path <- file.path(root, "uniform_release.json")
    if (file.exists(uniform_path) && uses_current_cell_vocabulary(jsonlite::read_json(uniform_path))) {
      if (!identical(registry$cell_distance$relative_path, "spatial/cell_distance.parquet")) {
        stop("Missing registered whole-tissue cell inventory for the subject endpoints.")
      }
      tables$endpoints <- workbook_public_endpoints(tables$endpoints, file.path(root, registry$cell_distance$relative_path))
      tables$contrasts <- workbook_public_contrasts(tables$contrasts, tables$endpoints)
    }
    tables$selected_resolution <- selected[[1L]]
    tables$ready <- ready
  }
  .workbook_cache$key <- key
  .workbook_cache$tables <- tables
  tables
}

# The registered pseudotime, score and display graph of the fitted objects. Only the full cohort is registered, so
# a cell-count limit or a choice of object classes returns NULL.
workbook_default_graph <- function(min_cells, max_cells, object_classes, layout = FALSE) {
  full <- is.numeric(min_cells) && isTRUE(min_cells <= 1) && is.numeric(max_cells) && isTRUE(max_cells == Inf) &&
    !length(object_classes)
  if (!full) {
    return(NULL)
  }
  w <- workbook_analysis()
  if (is.null(w)) {
    return(NULL)
  }
  d <- w$trajectory_scores
  out <- data.frame(
    islet_id = paste(d$case_id, d$object_key, sep = "_"),
    object_uuid = as.character(d$object_uuid),
    case_id = as.character(d$case_id),
    donor_status = as.character(d$donor_status),
    pseudotime = as.numeric(d$pseudotime_rank),
    score = as.numeric(d$pseudotime_raw),
    score_endocrine = as.numeric(d$score_endocrine),
    score_immune = as.numeric(d$score_immune),
    donor_weight = as.numeric(d$donor_weight),
    one_cell_shift = as.numeric(d$one_cell_shift),
    few_endocrine_cells = as.logical(d$few_endocrine_cells),
    outside_nd_size_range = as.logical(d$outside_nd_size_range),
    stringsAsFactors = FALSE
  )
  if (layout) {
    out$leiden <- as.character(d$paga_cluster)
    out$fa_1 <- as.numeric(d$paga_x)
    out$fa_2 <- as.numeric(d$paga_y)
    out$total_cells_core <- as.integer(d$total_cells_core)
  }
  attr(out, "method") <- WORKBOOK_METHOD
  attr(out, "engine") <- "registered ND-referenced balanced score"
  attr(out, "n_fitted") <- nrow(out)
  attr(out, "n_donors") <- length(unique(out$case_id))
  attr(out, "registered_graph") <- TRUE
  if (layout) {
    attr(out, "n_clusters") <- length(unique(out$leiden))
    attr(out, "layout_key") <- w$ready$layout_key
    attr(out, "min_cells") <- min_cells
    attr(out, "max_cells") <- max_cells
  }
  out
}

workbook_default_resolution <- function(columns, analysis) {
  if (!is.null(analysis)) {
    idx <- match(analysis$selected_resolution, suppressWarnings(as.numeric(sub("^leiden_", "", columns))))
    if (!is.na(idx)) {
      return(columns[[idx]])
    }
  }
  if (length(columns) > 1L) columns[[2L]] else columns[1L]
}

workbook_umap_data <- function(comp, analysis) {
  if (is.null(comp)) {
    return(NULL)
  }
  if (is.null(analysis)) {
    # Legacy releases store these four measurements with a common intra-cell denominator.
    fields <- c("prop_Alpha cell", "prop_Beta cell", "prop_Delta cell", "prop_CHGA+ hormone-negative")
    if (all(fields %in% names(comp))) {
      denominator <- rowSums(comp[fields])
      denominator[denominator <= 0] <- NA_real_
      comp[c("frac_alpha", "frac_beta", "frac_delta", "frac_chga")] <- comp[fields] / denominator
    }
    if ("core_area_um2" %in% names(comp)) comp$area_um2 <- comp$core_area_um2
    return(comp)
  }
  obj <- analysis$object_scores
  i <- match(trajectory_link_key(comp$`Case ID`, comp$islet_key), trajectory_link_key(obj$case_id, obj$object_key))
  if ("qupath_object_id" %in% names(comp) && any(!is.na(i) & as.character(comp$qupath_object_id) != obj$object_uuid[i], na.rm = TRUE)) {
    stop("The selected object UUID differs from the fitted object UUID.", call. = FALSE)
  }
  comp$leiden_umap_1 <- obj$umap1[i]
  comp$leiden_umap_2 <- obj$umap2[i]
  comp$workbook_leiden <- obj$leiden_cluster[i]
  for (col in c("area_um2", "frac_alpha", "frac_beta", "frac_delta", "frac_chga")) comp[[col]] <- obj[[col]][i]
  comp
}

workbook_donor_palette <- function(ids) {
  ids <- unique(as.character(ids))
  # Use the full roster so filtering a donor cannot recolor other donors.
  roster <- workbook_analysis()
  universe <- if (!is.null(roster)) {
    roster$donor_scores$case_id
  } else {
    metadata <- data_path("donor_metadata.csv")
    if (file.exists(metadata)) as.character(utils::read.csv(metadata, stringsAsFactors = FALSE)$case_id) else ids
  }
  levels <- sort(unique(c(as.character(universe), as.character(ids))))
  colors <- if (length(levels) <= 12) {
    RColorBrewer::brewer.pal(max(3L, length(levels)), "Paired")
  } else {
    grDevices::rainbow(length(levels), s = 0.8, v = 0.8)
  }
  stats::setNames(colors[seq_along(levels)], levels)[as.character(ids)]
}

workbook_download <- function(ns, id, label) {
  shiny::downloadButton(ns(paste0("download_", id)), label, class = "btn-sm")
}

workbook_card <- function(title, ...) {
  shiny::div(
    class = "card", style = "padding:15px; margin:15px 0; overflow:visible;",
    shiny::h4(title), ...
  )
}

workbook_view_ui <- function(id, section) {
  analysis <- workbook_analysis()
  if (is.null(analysis)) {
    return(NULL)
  }
  ns <- shiny::NS(id)
  if (section == "trajectory") {
    return(shiny::tagList(
      workbook_card(
        "Pseudotime by subject",
        shiny::p(paste0(
          "Each box is one subject's objects on the axis and the marker is the subject median. Every subject is 1/",
          analysis$ready$n_donors, " of the axis. The percentage under each subject is the share of that subject's ",
          "eligible objects that contain a typed intra β cell and are on the axis."
        )),
        plotly::plotlyOutput(ns("donors"), height = "470px"),
        workbook_download(ns, "object_scores", "Download fitted objects"), workbook_download(ns, "donor_scores", "Download subject summaries")
      )
    ))
  }
  if (section == "plot") {
    panel <- function(name, title, denominator) {
      shiny::tags$section(style = "display:flex; flex-direction:column; min-width:0;",
        shiny::div(style = "flex:1 0 auto;",
          shiny::h5(title, style = "font-size:16px; font-weight:600;"),
          shiny::p(denominator)
        ),
        plotly::plotlyOutput(ns(paste0("donor_", name)), height = "320px", width = "100%")
      )
    }
    return(shiny::column(12, shiny::div(
      class = "card", style = "padding:15px; margin:15px 0; overflow:visible;",
      shiny::tags$header(
        style = "display:flex; flex-wrap:wrap; align-items:center; justify-content:space-between; gap:6px 16px;",
        shiny::h4("Unclassified and CHGA⁺ hormone-negative cells by subject"),
        shiny::div(style = "display:flex; gap:6px; flex-wrap:wrap;",
          workbook_download(ns, "endpoints", "Download subject values"),
          workbook_download(ns, "contrasts", "Download contrasts")
        )
      ),
      shiny::div(style = paste("display:grid; gap:12px 20px;",
        "grid-template-columns:repeat(auto-fit,minmax(min(100%,350px),1fr));"),
        panel("unclassified", "Unclassified", "Percent of all physically eligible tissue cells in each subject. Includes panel-undetected and unresolved cells and cells assigned only to the Endocrine, Immune or Vascular lineage (subtype undetermined)."),
        panel("chga_hormone_negative", "CHGA⁺ hormone-negative",
          "Percent of typed intra endocrine cells (α, β, δ and CHGA⁺ hormone-negative) in each subject’s islets and clusters.")
      )
    )))
  }
  NULL
}

workbook_plotly <- function(p, name) {
  p |>
    plotly::layout(
      font = list(family = "Arial", color = "#000000"), margin = list(l = 74, r = 28, t = 28, b = 68),
      hoverlabel = list(align = "left")
    ) |>
    plotly_islet_config(name)
}

workbook_donor_endpoint_plot <- function(endpoints, endpoint, colors) {
  groups <- c("ND", "Aab+", "T1D")
  fonts <- plotly_islet_fonts()
  paper <- ISLET_THEME_PALETTE[[islet_theme_mode()]]$paper
  measured <- endpoints$percent[endpoints$endpoint %in% endpoint & is.finite(endpoints$percent)]
  top <- max(c(0, measured))
  ticks <- pretty(c(0, if (top > 0) top else 1), n = 4)
  p <- plotly::plot_ly()
  means <- rep(NA_real_, length(groups))
  for (i in seq_along(groups)) {
    group <- groups[i]
    donors <- endpoints[endpoints$donor_status == group, , drop = FALSE]
    # Reuse subject positions on both panels, including subjects with a zero numerator.
    ids <- sort(unique(as.integer(donors$case_id)))
    d <- donors[donors$endpoint %in% endpoint & is.finite(donors$percent), , drop = FALSE]
    if (!nrow(d)) next
    means[i] <- mean(d$percent)
    offsets <- if (length(ids) > 1L) seq(-0.32, 0.32, length.out = length(ids)) else 0
    x <- i + offsets[match(as.integer(d$case_id), ids)]
    p <- plotly::add_trace(p, type = "scatter", mode = "markers",
      x = x, y = d$percent, key = as.character(d$case_id), name = group, showlegend = FALSE,
      text = paste0("Subject ", d$case_id, " (", group, ")<br>", d$numerator, " / ", d$denominator,
        " cells<br>", signif(d$percent, 4), "%"),
      hoverinfo = "text", cliponaxis = FALSE,
      marker = list(size = 10, color = unname(colors[group]), line = list(width = 0.6, color = paper)))
  }
  # Mean of the subject values in each disease group: one bar across the group's points.
  has <- is.finite(means)
  if (any(has)) {
    n <- vapply(groups, function(g) sum(endpoints$donor_status == g & endpoints$endpoint %in% endpoint &
      is.finite(endpoints$percent)), integer(1))
    for (i in which(has)) {
      p <- plotly::add_trace(p, type = "scatter", mode = "lines", x = c(i - 0.4, i + 0.4), y = rep(means[i], 2),
        showlegend = FALSE, line = list(color = islet_ink(), width = 3), hoverinfo = "text",
        text = sprintf("%s mean of %d subjects: %s%%", groups[i], n[i], signif(means[i], 4)), inherit = FALSE)
    }
  }
  if (!length(measured)) {
    p <- plotly::add_trace(p, x = numeric(), y = numeric(), type = "scatter", mode = "markers", showlegend = FALSE)
    p <- plotly::layout(p, annotations = list(list(text = "No measured subject values", x = 0.5, y = 0.5,
      xref = "paper", yref = "paper", showarrow = FALSE)))
  }
  p <- plotly::layout(p, margin = list(l = 53, r = 15, t = 12, b = 55), font = fonts$global,
    xaxis = list(title = list(text = "Disease group", font = fonts$axis_title), tickfont = fonts$axis_tick,
      range = c(0.5, 3.5), tickmode = "array", tickvals = seq_along(groups), ticktext = groups,
      showgrid = FALSE, zeroline = FALSE),
    yaxis = list(title = list(text = "Cells (%)", font = fonts$axis_title), tickfont = fonts$axis_tick,
      range = c(0, max(ticks)), tickmode = "array", tickvals = ticks[ticks >= 0]))
  plotly_islet_config(p, paste0("subject_", endpoint))
}

# One box per donor over the pseudotime of its fitted objects, with a marker at the registered donor median.
# Donors are in the order ND, Aab+, T1D and then by donor ID. The second line under each donor is the share of
# its eligible objects that are fitted.
workbook_donor_pseudotime_plot <- function(donors, objects, colors, score = "median_score", score_label = "Median score",
                                           axis_title = "Pseudotime (subject-balanced percentile)",
                                           download_name = "shared_score_by_donor") {
  groups <- c("ND", "Aab+", "T1D")
  donors <- donors[order(match(donors$donor_status, groups), suppressWarnings(as.integer(donors$case_id))), , drop = FALSE]
  share <- sprintf("%.0f%%", 100 * donors$retained_share)
  whole <- function(x) formatC(x, format = "d", big.mark = ",")
  hover <- paste0(
    "Subject ", donors$case_id, " (", donors$donor_status, ")",
    "<br>On the axis: ", whole(donors$n_objects), " of ", whole(donors$n_composition_objects),
    " eligible objects (", share, ")",
    "<br>Median pseudotime: ", sprintf("%.3f", donors$median_pseudotime),
    "<br>", score_label, ": ", sprintf("%.3f", donors[[score]])
  )
  p <- plotly::plot_ly()
  for (group in groups) {
    rows <- which(donors$donor_status == group & donors$n_objects > 0L)
    values <- objects[objects$case_id %in% donors$case_id[rows], , drop = FALSE]
    if (!nrow(values)) next
    color <- unname(colors[group])
    # The tick text has two lines, so the box labels leave it out and the marker names the donor.
    p <- plotly::add_trace(p,
      type = "box", name = group, x = values$case_id, y = values$pseudotime_rank,
      boxpoints = FALSE, legendgroup = group, marker = list(color = color),
      line = list(color = color), fillcolor = plotly::toRGB(color, alpha = 0.27),
      hoverinfo = "y+name"
    )
    p <- plotly::add_trace(p,
      type = "scatter", mode = "markers", showlegend = FALSE, legendgroup = group,
      x = donors$case_id[rows], y = donors$median_pseudotime[rows],
      marker = list(color = color, size = 9, line = list(color = "black", width = 1)),
      text = hover[rows], hoverinfo = "text"
    )
  }
  p <- workbook_plotly(p, download_name)
  xaxis <- list(
    title = "Subject ID (% of the subject's eligible objects on the axis)", type = "category",
    categoryorder = "array", categoryarray = donors$case_id, tickmode = "array", tickvals = donors$case_id,
    ticktext = paste0(donors$case_id, "<br>", share), tickangle = 0, automargin = TRUE
  )
  # Plotly's data-based autorange can omit empty categories at either end.
  if (any(donors$n_objects == 0L)) xaxis$range <- c(-0.5, nrow(donors) - 0.5)
  plotly::layout(p,
    xaxis = xaxis,
    yaxis = list(title = axis_title, range = c(0, 1), hoverformat = ".3f")
  )
}

# The header and the fitted rows of the registered object table, as they are written in the file.
workbook_fitted_lines <- function(path, fitted) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(lines) != length(fitted) + 1L) stop("The registered object table is not one line per object.", call. = FALSE)
  lines[c(TRUE, fitted)]
}

workbook_view_server <- function(id, section, donor_colors) {
  shiny::moduleServer(id, function(input, output, session) {
    analysis <- shiny::reactive(shiny::req(workbook_analysis()))
    tables <- switch(section,
      trajectory = c("object_scores", "donor_scores"),
      plot = c("endpoints", "contrasts")
    )
    for (name in tables) {
      local({
        key <- name
        output[[paste0("download_", key)]] <- shiny::downloadHandler(
          filename = function() paste0("workbook_", key, ".csv"),
          content = function(file) {
            # Keep analytic rows, source identifiers, unknown denominators and full numeric precision.
            w <- analysis()
            shiny::req(w[[key]])
            if (key %in% c("endpoints", "contrasts")) {
              utils::write.csv(w[[key]], file, row.names = FALSE, na = "")
              return(invisible(NULL))
            }
            registry <- jsonlite::read_json(data_path("manifest.json"), simplifyVector = FALSE)$artifacts
            source <- data_path(registry[[paste0("workbook_", key)]]$relative_path)
            if (key == "object_scores") {
              writeLines(workbook_fitted_lines(source, as.logical(w$object_scores$fitted)), file, useBytes = TRUE)
              return(invisible(NULL))
            }
            if (!file.copy(source, file, overwrite = TRUE)) stop("The requested analysis file could not be copied.")
          }, contentType = "text/csv"
        )
      })
    }
    if (section == "trajectory") {
      output$donors <- plotly::renderPlotly({
        workbook_donor_pseudotime_plot(analysis()$donor_scores, analysis()$trajectory_scores, donor_colors())
      })
    } else if (section == "plot") {
      output$donor_unclassified <- plotly::renderPlotly({
        workbook_donor_endpoint_plot(analysis()$endpoints, "unclassified", donor_colors())
      })
      output$donor_chga_hormone_negative <- plotly::renderPlotly({
        workbook_donor_endpoint_plot(analysis()$endpoints, "chga_hormone_negative", donor_colors())
      })
    }
  })
}
