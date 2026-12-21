# The fitted trajectory and its two-dimensional layout
#
# The Trajectory tab shows a diffusion pseudotime (scanpy DPT) and its PAGA-initialised ForceAtlas2 layout, fitted
# once per process on the objects with TRAJ_MIN_CELLS or more intra cells. trajectory_fitted() returns the
# pseudotime of every fitted object and, when asked, the layout. paga_result() is that layout as the two PAGA
# panels draw it. trajectory_registered() reads the registered balanced score, which this tab does not show.

#' The registered pseudotime of every fitted object (workbook_default_graph()), with the clusters and positions of
#' the display graph when `layout` is TRUE. NULL when the app serves no registered analysis.
trajectory_registered <- function(layout = FALSE) {
  if (!exists("workbook_default_graph", mode = "function")) return(NULL)
  workbook_default_graph(1, Inf, NULL, layout = isTRUE(layout))
}

#' The fitted pseudotime of every object with TRAJ_MIN_CELLS or more intra cells, with the clusters and positions of
#' the PAGA layout when `layout` is TRUE. `pseudotime_raw` is the diffusion distance from the root, scaled 0 to 1.
#' `pseudotime` is its rank among all fitted objects, (rank - 0.5) / n, so it does not depend on what is plotted.
#' NULL when the fit is unavailable. No other pseudotime is put in its place.
trajectory_fitted <- function(layout = FALSE) {
  d <- if (isTRUE(layout)) compute_paga_layout(TRAJ_MIN_CELLS, Inf) else compute_scanpy_pseudotime(TRAJ_MIN_CELLS, Inf)
  if (!is.data.frame(d) || !nrow(d) || !all(is.finite(d$pseudotime))) return(NULL)
  d$pseudotime_raw <- d$pseudotime
  d$pseudotime <- (rank(d$pseudotime_raw, ties.method = "average") - 0.5) / nrow(d)
  d$case_id <- sub("_.*$", "", d$islet_id)
  d$is_dpt_root <- .paga_root_mask(d$object_uuid, d$islet_id, attr(d, "root_uuid"), attr(d, "root_islet_id"))
  attr(d, "engine") <- "scanpy diffusion pseudotime"
  attr(d, "n_fitted") <- nrow(d)
  attr(d, "n_donors") <- length(unique(d$case_id))
  d
}

#' The object table's rows of the fitted objects, with the fitted values in place of the registered ones. The
#' columns that belong to the registered score are dropped. An object missing from the table stops the call.
trajectory_fit_objects <- function(fit, objects) {
  if (!is.data.frame(fit) || !is.data.frame(objects)) return(NULL)
  row <- match(fit$object_uuid, objects$object_uuid)
  if (anyNA(row)) stop("A fitted object is not in the object table.", call. = FALSE)
  keep <- c("object_uuid", "case_id", "donor_status", "object_key", "object_class", "total_cells_core",
            "total_cells_peri", "area_um2", "leiden_cluster", "umap1", "umap2", "frac_alpha", "frac_beta",
            "frac_delta", "frac_chga", "n_intra_beta", "n_typed_intra_endocrine")
  out <- objects[row, intersect(keep, names(objects)), drop = FALSE]
  if (any(paste(out$case_id, out$object_key, sep = "_") != fit$islet_id)) {
    stop("A fitted object differs from its row of the object table.", call. = FALSE)
  }
  out$pseudotime_rank <- fit$pseudotime
  out$pseudotime_raw <- fit$pseudotime_raw
  out$is_dpt_root <- fit$is_dpt_root
  rownames(out) <- NULL
  out
}

#' One row per subject of the object table: its fitted objects, their pseudotime quartiles and the share of its
#' objects that are fitted. A subject without a fitted object keeps its row with missing summaries.
trajectory_fit_subjects <- function(fitted, objects) {
  if (!is.data.frame(fitted) || !is.data.frame(objects)) return(NULL)
  subjects <- unique(data.frame(case_id = as.character(objects$case_id), donor_status = as.character(objects$donor_status),
                                stringsAsFactors = FALSE))
  part <- function(column, f) vapply(subjects$case_id, function(id) {
    x <- fitted[[column]][fitted$case_id == id]
    if (length(x)) as.numeric(f(x)) else NA_real_
  }, numeric(1), USE.NAMES = FALSE)
  subjects$n_objects <- vapply(subjects$case_id, function(id) sum(fitted$case_id == id), integer(1), USE.NAMES = FALSE)
  subjects$n_composition_objects <- vapply(subjects$case_id, function(id) sum(objects$case_id == id), integer(1),
                                           USE.NAMES = FALSE)
  subjects$retained_share <- subjects$n_objects / subjects$n_composition_objects
  subjects$median_pseudotime <- part("pseudotime_rank", stats::median)
  subjects$q25_pseudotime <- part("pseudotime_rank", function(x) stats::quantile(x, 0.25))
  subjects$q75_pseudotime <- part("pseudotime_rank", function(x) stats::quantile(x, 0.75))
  subjects$median_pseudotime_raw <- part("pseudotime_raw", stats::median)
  subjects
}

# Move only overlapping display markers, each by at most 2 % of the longer axis span. The root stays in place. The
# positions passed in stay in fa_1 / fa_2; the display positions are display_fa_1 / display_fa_2.
paga_display_positions <- function(d) {
  d$display_fa_1 <- d$fa_1
  d$display_fa_2 <- d$fa_2
  if (nrow(d) < 2L) return(d)
  index <- order(d$fa_1, d$islet_id, method = "radix")
  origin <- cbind(d$fa_1[index], d$fa_2[index])
  span <- max(diff(range(origin[, 1L])), diff(range(origin[, 2L])))
  if (!is.finite(span) || span == 0) return(d)
  gap <- 0.0105 * span
  max_move <- 0.02 * span
  # Pairs farther apart than this cannot collide within the displacement bound.
  reach <- gap + 2 * max_move
  n <- nrow(origin)
  counts <- findInterval(origin[, 1L] + reach, origin[, 1L]) - seq_len(n)
  left <- rep.int(seq_len(n), counts)
  if (!length(left)) return(d)
  right <- left + sequence(counts)
  within <- rowSums((origin[right, , drop = FALSE] - origin[left, , drop = FALSE])^2) <= reach^2
  left <- left[within]
  right <- right[within]
  fixed <- which(d$is_dpt_root[index] %in% TRUE)
  xy <- origin
  for (step in seq_len(100L)) {
    delta <- xy[right, , drop = FALSE] - xy[left, , drop = FALSE]
    distance <- sqrt(rowSums(delta^2))
    active <- distance < gap - gap * 0.001
    if (!any(active)) break
    a <- left[active]
    b <- right[active]
    distance <- distance[active]
    direction <- delta[active, , drop = FALSE] / pmax(distance, .Machine$double.eps)
    tied <- distance == 0
    if (any(tied)) {
      # Stable directions for exactly coincident marks, independent of input row order.
      angle <- ((a[tied] * 0.61803398875 + b[tied] * 0.41421356237) %% 1) * 2 * pi
      direction[tied, ] <- cbind(cos(angle), sin(angle))
    }
    push <- direction * (0.52 * (gap - distance))
    ids <- c(a, b)
    shifts <- rowsum(rbind(-push, push), ids, reorder = FALSE)
    moved <- as.integer(rownames(shifts))
    offset <- xy - origin
    offset[moved, ] <- offset[moved, , drop = FALSE] + shifts / sqrt(tabulate(ids, nbins = n)[moved])
    offset <- offset * pmin(1, max_move / pmax(sqrt(rowSums(offset^2)), .Machine$double.eps))
    offset[fixed, ] <- 0
    xy <- origin + offset
  }
  d$display_fa_1[index] <- xy[, 1L]
  d$display_fa_2[index] <- xy[, 2L]
  d
}

#' The fitted layout as the two PAGA panels draw it: trajectory_fitted(layout = TRUE) with fa_1 / fa_2 holding the
#' display positions of paga_display_positions() and base_fa_1 / base_fa_2 the fitted positions. The attributes of
#' the fitted table are kept. NULL when the fit is unavailable.
paga_result <- function() {
  shown <- trajectory_fitted(layout = TRUE)
  if (!is.data.frame(shown)) return(NULL)
  spread <- paga_display_positions(shown)
  shown$base_fa_1 <- shown$fa_1
  shown$base_fa_2 <- shown$fa_2
  shown$fa_1 <- spread$display_fa_1
  shown$fa_2 <- spread$display_fa_2
  shown
}

# ---------------------------------------------------------------------------
# Live engine: scanpy diffusion pseudotime and PAGA layout
# ---------------------------------------------------------------------------
#
# R side of pubapp/python/paga_pseudotime.py. Through reticulate it fits a diffusion pseudotime from a root
# object and a PAGA force-directed layout on a neighbor graph of the composition features. The app calls these
# functions through trajectory_fitted().
#
# The pseudotime and the layout share a cached neighbor graph. A layout is cached per cell-count range, because a
# full fit takes about 15 s at n = 2,310.

.paga_cache <- new.env(parent = emptyenv())
.scanpy_pt_cache <- new.env(parent = emptyenv())

paga_module_path <- function() file.path("python", "paga_pseudotime.py")

#' TRUE when reticulate's interpreter can actually run this (scanpy present).
#' Result is memoised -- the probe itself crosses the python bridge.
paga_available <- function() {
  if (!is.null(.paga_cache$available)) return(.paga_cache$available)
  ok <- tryCatch({
    file.exists(paga_module_path()) &&
      requireNamespace("reticulate", quietly = TRUE) &&
      isTRUE(reticulate::py_module_available("scanpy"))
  }, error = function(e) FALSE)
  .paga_cache$available <- ok
  if (!ok) islet_log_event("paga_unavailable")
  ok
}

.paga_module <- function() {
  if (!is.null(.paga_cache$mod)) return(.paga_cache$mod)
  m <- tryCatch(reticulate::import_from_path(
         "paga_pseudotime", path = "python", convert = TRUE),
         error = function(e) {
           islet_log_event("paga_module_import_failed"); NULL
         })
  .paga_cache$mod <- m
  m
}

#' Compute only the Scanpy diffusion-pseudotime axis for a cell-count range, without the Leiden / PAGA /
#' ForceAtlas2 layout.
compute_scanpy_pseudotime <- function(min_cells = TRAJ_MIN_CELLS, max_cells = NA, object_classes = NULL) {
  mc <- suppressWarnings(as.numeric(min_cells))
  if (!is.finite(mc) || mc < 1) mc <- 1
  xc <- suppressWarnings(as.numeric(max_cells))
  key <- paste0("dpt_", mc, "_", if (is.finite(xc)) xc else "inf", object_class_key(object_classes))
  cached <- .scanpy_pt_cache[[key]]
  if (!is.null(cached)) return(if (isTRUE(cached$failed)) NULL else cached$data)
  if (!paga_available()) return(NULL)
  m <- .paga_module()
  if (is.null(m)) return(NULL)

  res <- tryCatch(m$compute_pseudotime(mc, if (is.finite(xc)) xc else NULL,
                                       object_class_arg(object_classes)),
                  error = function(e) {
                    islet_log_event("scanpy_dpt_failed")
                    NULL
                  })
  if (!is.null(res$error) && identical(res$root_policy, BARLOW_ROOT_POLICY) && is.null(res$nd_comparator_uuid)) {
    out <- trajectory_missing_root(res$geometric_reference_uuid, res$error)
    .scanpy_pt_cache[[key]] <- list(failed = FALSE, data = out)
    return(out)
  }
  if (is.null(res) || !is.null(res$error)) {
    islet_log_event("scanpy_dpt_failed")
    .scanpy_pt_cache[[key]] <- list(failed = TRUE)
    return(NULL)
  }
  out <- data.frame(islet_id = as.character(res$islet_id),
                    pseudotime = as.numeric(res$pseudotime),
                    stringsAsFactors = FALSE)
  if (length(res$object_uuid) == nrow(out)) out$object_uuid <- as.character(res$object_uuid)
  # The graph inputs actually fitted, for the provenance lines of the exports.
  attr(out, "features") <- as.character(unlist(res$features))
  attr(out, "root_islet_id") <- as.character(res$root_islet_id)
  for (field in c("root_policy", "geometric_reference_uuid", "nd_comparator_uuid")) attr(out, field) <- res[[field]]
  attr(out, "root_method") <- as.character(res$root_method)
  attr(out, "root_uuid") <- as.character(res$root_uuid)
  attr(out, "n_without_inputs") <- as.integer(res$n_without_inputs %||% 0L)
  .scanpy_pt_cache[[key]] <- list(failed = FALSE, data = out)
  out
}

# The one row this engine reports as its root, matched by key and, when the engine gives one, by UUID. All FALSE
# unless exactly one row matches.
.paga_root_mask <- function(uuid, key, root_uuid, root_key) {
  selected <- key %in% root_key
  if (length(uuid) && length(root_uuid) && !is.na(root_uuid[1]) && nzchar(root_uuid[1])) {
    selected <- selected & uuid %in% root_uuid[1]
  }
  if (sum(selected) == 1L) selected else rep(FALSE, length(key))
}

#' Compute (or fetch cached) PAGA pseudotime + force-directed layout.
#'
#' Returns data.frame(islet_id, case_id, donor_status, leiden, fa_1, fa_2,
#' pseudotime) with attributes n_clusters / layout_key / root_donor, or NULL.
compute_paga_layout <- function(min_cells = TRAJ_MIN_CELLS, max_cells = NA, object_classes = NULL) {
  mc <- suppressWarnings(as.numeric(min_cells))
  if (!is.finite(mc) || mc < 1) mc <- 1
  xc <- suppressWarnings(as.numeric(max_cells))
  key <- paste0("paga_", mc, "_", if (is.finite(xc)) xc else "inf", object_class_key(object_classes))
  if (!is.null(.paga_cache[[key]])) {
    cached <- .paga_cache[[key]]
    return(if (is.data.frame(cached)) cached else NULL)
  }
  if (!paga_available()) return(NULL)
  m <- .paga_module()
  if (is.null(m)) return(NULL)

  res <- tryCatch(m$compute(mc, if (is.finite(xc)) xc else NULL,
                            object_class_arg(object_classes)), error = function(e) {
    islet_log_event("paga_compute_failed")
    NULL
  })
  if (is.null(res)) return(NULL)
  if (!is.null(res$error)) {
    islet_log_event("paga_compute_failed")
    # Cache the failure so a bad range does not re-run a 15 s fit on every
    # reactive invalidation. NULL would not be cached (the is.null check above).
    .paga_cache[[key]] <- NA
    return(NULL)
  }
  df <- data.frame(
    islet_id     = as.character(res$islet_id),
    case_id      = as.character(res$case_id),
    donor_status = as.character(res$donor_status),
    leiden       = as.character(res$leiden),
    fa_1         = as.numeric(res$fa_1),
    fa_2         = as.numeric(res$fa_2),
    pseudotime   = as.numeric(res$pseudotime),
    stringsAsFactors = FALSE
  )
  if (!is.null(res$total_cells_core)) df$total_cells_core <- as.integer(res$total_cells_core)
  attr(df, "n_clusters") <- as.integer(res$n_clusters)
  attr(df, "layout_key") <- as.character(res$layout_key)
  attr(df, "root_donor") <- as.character(res$root_donor)
  attr(df, "root_islet_id") <- as.character(res$root_islet_id)
  for (field in c("root_policy", "geometric_reference_uuid", "nd_comparator_uuid")) attr(df, field) <- res[[field]]
  attr(df, "root_method") <- as.character(res$root_method)
  attr(df, "root_uuid") <- as.character(res$root_uuid)
  if (length(res$object_uuid) == nrow(df)) df$object_uuid <- as.character(res$object_uuid)
  df$is_dpt_root <- .paga_root_mask(df$object_uuid, df$islet_id, res$root_uuid, res$root_islet_id)
  attr(df, "features")   <- as.character(unlist(res$features))
  attr(df, "min_cells")  <- mc
  attr(df, "max_cells")  <- xc
  .paga_cache[[key]] <- df
  df
}
