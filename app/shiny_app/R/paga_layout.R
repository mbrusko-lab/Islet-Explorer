# ---------------------------------------------------------------------------
# scanpy DPT + PAGA force-directed layout (Barlow et al. 2024)
# ---------------------------------------------------------------------------
#
# R side of app/shiny_app/python/paga_pseudotime.py. DPT and PAGA share a
# cached neighbor graph, while the expensive Leiden/ForceAtlas2 layout is
# deferred until the user asks to show the PAGA card.
#
# WHY A LAYOUT AND NOT JUST AN AXIS
# Barlow's Figure 2B/2E is a PAGA force-directed layout -- a 2-D graph embedding
# with one point per islet -- not a feature-vs-pseudotime scatter. That is what
# makes their figures readable. Our scatter cannot be fixed by an axis transform
# because the pile-up is at EXACT zero: 95.6% of islets have zero CD8a T cells,
# 98.2% zero B cells, and log(0) is still 0 (Barlow's own y-axis is
# log(#cells/#endocrine), so their Fig 2F has the same pile-up). Measured on the
# same occupancy grid: the layout leaves 8.1% of islets overplotted with at most
# 3 per pixel, against 84-96% and 125-129 per pixel for the scatter.
#
# The optional PAGA layout is cached per cell-count range; its full fit is ~15 s
# at n = 2,310. The main scatter computes only the DPT axis.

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

#' Compute only the Scanpy diffusion-pseudotime axis for a cell-count range.
#' Keep Leiden/PAGA/ForceAtlas2 out of the initial scatter render; the graph
#' layout is computed separately only when the user requests that card.
compute_scanpy_pseudotime <- function(min_cells = TRAJ_MIN_CELLS, max_cells = NA, object_classes = NULL) {
  mc <- suppressWarnings(as.numeric(min_cells))
  if (!is.finite(mc) || mc < 1) mc <- 1
  xc <- suppressWarnings(as.numeric(max_cells))
  if (exists("workbook_default_graph",mode="function")) {
    registered <- workbook_default_graph(mc,xc,object_classes,layout=FALSE)
    if (!is.null(registered)) return(registered)
  }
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

#' Compute (or fetch cached) PAGA pseudotime + force-directed layout.
#'
#' Returns data.frame(islet_id, case_id, donor_status, leiden, fa_1, fa_2,
#' pseudotime) with attributes n_clusters / layout_key / root_donor, or NULL.
compute_paga_layout <- function(min_cells = TRAJ_MIN_CELLS, max_cells = NA, object_classes = NULL) {
  mc <- suppressWarnings(as.numeric(min_cells))
  if (!is.finite(mc) || mc < 1) mc <- 1
  xc <- suppressWarnings(as.numeric(max_cells))
  if (exists("workbook_default_graph",mode="function")) {
    registered <- workbook_default_graph(mc,xc,object_classes,layout=TRUE)
    if (!is.null(registered)) return(registered)
  }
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
  df$is_dpt_root <- trajectory_root_mask(df$object_uuid, df$islet_id, res$root_uuid, res$root_islet_id)
  attr(df, "features")   <- as.character(unlist(res$features))
  attr(df, "min_cells")  <- mc
  attr(df, "max_cells")  <- xc
  .paga_cache[[key]] <- df
  df
}

# Move only overlapping display markers. Distances in the fit, pseudotime and the
# original ForceAtlas2 coordinates remain available for every object and export.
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

# Keep the label outside the visible x-axis while the head tracks the root in
# data coordinates. After zoom, hide the callout when the root is out of view.
paga_gutter_callout <- function(p, side) {
  htmlwidgets::onRender(p, "function(el, x, side) {
    if (el._pagaCallout) el.removeListener('plotly_afterplot', el._pagaCallout);
    function place() {
      var axes = el._fullLayout;
      var notes = el.layout && el.layout.annotations;
      if (!axes || !notes || !notes[0] || notes[0].text !== 'DPT root') return;
      if (!axes.xaxis || !axes.yaxis || !(axes.xaxis._length > 0)) return;
      var xr = axes.xaxis.range, yr = axes.yaxis.range;
      var note = notes[0], span = xr[1] - xr[0];
      var visible = note.x >= xr[0] && note.x <= xr[1] && note.y >= yr[0] && note.y <= yr[1];
      var gap = Math.max(34, Math.min(47, axes.xaxis._length * 0.065));
      var tail = (side > 0 ? xr[1] : xr[0]) + side * span * gap / axes.xaxis._length;
      var update = {};
      if ((note.visible !== false) !== visible) update['annotations[0].visible'] = visible;
      if (visible && Math.abs(tail - note.ax) > Math.abs(span) * 0.00001)
        update['annotations[0].ax'] = tail;
      if (Object.keys(update).length) Plotly.relayout(el, update);
    }
    el._pagaCallout = place;
    el.on('plotly_afterplot', place);
    place();
  }", data = side)
}

# Old R callers may still pass age_weight. All display paths report the fitted
# tissue graph. Keep the historical CSV column names for existing analyses.
paga_result <- function(min_cells = TRAJ_MIN_CELLS, max_cells = NA, object_classes = NULL, age_weight = 0) {
  base <- compute_paga_layout(min_cells, max_cells, object_classes)
  if (!is.data.frame(base)) return(NULL)
  base$base_fa_1 <- base$fa_1
  base$base_fa_2 <- base$fa_2
  base$age_guided_pseudotime <- base$pseudotime
  base$layout_age_weight <- 0
  base$age_guidance_method <- "none"
  attr(base, "layout_age_weight") <- 0
  attr(base, "age_guidance_method") <- "none"
  paga_display_positions(base)
}
