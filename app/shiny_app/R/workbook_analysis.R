# Registered cohort analyses for the object embedding and donor-level summaries.
WORKBOOK_COLUMNS <- list(
  object_scores = c(
    "object_uuid", "case_id", "donor_status", "object_key", "object_class", "pseudotime_raw",
    "leiden_cluster", "umap1", "umap2", "area_um2", "frac_alpha", "frac_beta", "frac_delta", "frac_chga",
    "paga_x", "paga_y", "paga_cluster", "is_dpt_root", "pseudotime_rank", "total_cells_core", "total_cells_peri",
    "fitted", "n_intra_beta", "n_typed_intra_endocrine"
  ),
  donor_scores = c("case_id", "donor_status", "age_years", "sex", "n_objects", "median_score"),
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
    stop("The whole-tissue cell inventory and registered donor denominators disagree.")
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
    if (min(length(a), length(b)) < 2L) stop("A registered donor comparison has fewer than two values per group.")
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
    roots <- as.logical(objects$is_dpt_root)
    counts <- objects$n_intra_beta
    endocrine <- objects$n_typed_intra_endocrine
    expected_fitted <- counts > 0
    if (identical(ready$graph_policy, "peri_nonexocrine_size_adjusted_cosine")) {
      eligible <- counts > 0 & endocrine >= 2
      if (!all(c("reason","n_positive_peri_inputs") %in% names(objects)) ||
          sum(eligible) != ready$n_cell_eligible || anyNA(objects$reason) ||
          anyNA(objects$n_positive_peri_inputs[eligible])) {
        stop("Invalid peri-only trajectory eligibility.", call. = FALSE)
      }
      expected_fitted <- eligible & objects$n_positive_peri_inputs >= 2 & objects$reason == "scored"
    }
    if (anyNA(fitted) || anyNA(roots) || any(!is.finite(counts) | counts < 0 | counts != floor(counts)) ||
        any(!is.finite(endocrine) | endocrine < 1 | counts > endocrine) ||
        any(abs(objects$frac_beta - counts / endocrine) > 1e-7) ||
        !all(fitted == expected_fitted) || any(roots & !fitted) ||
        !identical(as.integer(ready$n_composition_objects), nrow(objects)) ||
        any(!is.finite(as.matrix(objects[c("umap1", "umap2")])))) {
      stop("The registered composition roster or intra β-cell eligibility is inconsistent.", call. = FALSE)
    }
    graph_fields <- c("pseudotime_raw", "pseudotime_rank", "paga_x", "paga_y", "paga_cluster")
    if (any(!is.na(objects[!fitted, graph_fields, drop = FALSE]))) {
      stop("An excluded object has registered trajectory values.", call. = FALSE)
    }
    trajectory <- objects[fitted, , drop = FALSE]
    root_rows <- which(roots[fitted])
    continuous <- as.matrix(trajectory[setdiff(graph_fields, "paga_cluster")])
    if (!nrow(trajectory) || any(!is.finite(continuous)) || anyNA(trajectory$paga_cluster) ||
        length(root_rows) != 1L || !identical(as.character(trajectory$object_uuid[root_rows]), ready$root_uuid) ||
        !identical(paste(trajectory$case_id[root_rows], trajectory$object_key[root_rows], sep = "_"), ready$root_islet_id) ||
        trajectory$pseudotime_raw[root_rows] != 0 ||
        !identical(as.integer(ready$n_fitted), nrow(trajectory)) ||
        as.numeric(ready$selected_resolution) != selected[[1L]] || !length(ready$features)) {
      stop("The fitted object census or root disagrees with the graph provenance.", call. = FALSE)
    }
    if (trajectory$donor_status[root_rows] != "ND") stop("The graph requires an ND reference.", call. = FALSE)
    if (!is.null(ready$root_policy)) {
      geometric_id <- ready$geometric_reference_uuid
      if (!identical(ready$root_policy, "nd_after_geometric_endpoint") ||
          length(geometric_id) != 1L || !(geometric_id %in% trajectory$object_uuid) ||
          !identical(ready$nd_comparator_uuid, ready$root_uuid) || trajectory$object_class[root_rows] != "Islet") {
        stop("The marked root conflicts with the registered geometric reference or ND islet rule.", call. = FALSE)
      }
    }
    uniform_path <- file.path(root, "uniform_release.json")
    if (file.exists(uniform_path) && uses_current_cell_vocabulary(jsonlite::read_json(uniform_path))) {
      if (!identical(registry$cell_distance$relative_path, "spatial/cell_distance.parquet")) {
        stop("Missing registered whole-tissue cell inventory for the donor endpoints.")
      }
      tables$endpoints <- workbook_public_endpoints(tables$endpoints, file.path(root, registry$cell_distance$relative_path))
      tables$contrasts <- workbook_public_contrasts(tables$contrasts, tables$endpoints)
    }
    tables$trajectory_scores <- trajectory
    tables$selected_resolution <- selected[[1L]]
    tables$ready <- ready
  }
  .workbook_cache$key <- key
  .workbook_cache$tables <- tables
  tables
}

# Reuse the exact fitted graph for the normal full-cohort view. Explicit subsets retain their own fit.
workbook_default_graph <- function(min_cells, max_cells, object_classes, layout = FALSE) {
  if (!is.finite(min_cells) || min_cells > 1 || is.finite(max_cells) || length(object_classes)) {
    return(NULL)
  }
  w <- workbook_analysis()
  if (is.null(w)) {
    return(NULL)
  }
  d <- w$trajectory_scores
  out <- data.frame(islet_id = paste(d$case_id, d$object_key, sep = "_"), pseudotime = as.numeric(d$pseudotime_raw))
  attr(out, "features") <- as.character(unlist(w$ready$features, use.names = FALSE))
  for (field in c("root_policy", "geometric_reference_uuid", "nd_comparator_uuid")) attr(out, field) <- w$ready[[field]]
  attr(out, "root_method") <- as.character(w$ready$root_method)
  attr(out, "root_uuid") <- w$ready$root_uuid
  attr(out, "root_islet_id") <- as.character(w$ready$root_islet_id)
  attr(out, "n_without_inputs") <- as.integer(w$ready$n_without_inputs)
  if (layout) {
    out$object_uuid <- d$object_uuid
    out$case_id <- as.character(d$case_id)
    out$donor_status <- as.character(d$donor_status)
    out$leiden <- as.character(d$paga_cluster)
    out$fa_1 <- as.numeric(d$paga_x)
    out$fa_2 <- as.numeric(d$paga_y)
    out$total_cells_core <- as.integer(d$total_cells_core)
    out$is_dpt_root <- as.logical(d$is_dpt_root)
    attr(out, "n_clusters") <- length(unique(out$leiden))
    attr(out, "layout_key") <- w$ready$layout_key
    attr(out, "root_donor") <- out$case_id[out$is_dpt_root]
    attr(out, "min_cells") <- min_cells
    attr(out, "max_cells") <- max_cells
    attr(out, "registered_graph") <- TRUE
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
  if (is.null(workbook_analysis())) {
    return(NULL)
  }
  ns <- shiny::NS(id)
  if (section == "trajectory") {
    return(shiny::tagList(
      workbook_card(
        "Shared trajectory by donor",
        shiny::p("Each distribution contains one donor’s fitted islets and clusters with at least one typed intra β cell. The point marks the median raw diffusion score. Scores measure cross-sectional tissue similarity from the marked ND islet."),
        plotly::plotlyOutput(ns("donors"), height = "470px"),
        workbook_download(ns, "object_scores", "Download fitted objects"), workbook_download(ns, "donor_scores", "Download donor summaries")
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
        shiny::h4("Unclassified and CHGA⁺ hormone-negative cells by donor"),
        shiny::div(style = "display:flex; gap:6px; flex-wrap:wrap;",
          workbook_download(ns, "endpoints", "Download donor values"),
          workbook_download(ns, "contrasts", "Download contrasts")
        )
      ),
      shiny::div(style = paste("display:grid; gap:12px 20px;",
        "grid-template-columns:repeat(auto-fit,minmax(min(100%,350px),1fr));"),
        panel("unclassified", "Unclassified", "Percent of all physically eligible tissue cells in each donor. Includes panel-undetected and unresolved cells and cells assigned only to the Endocrine or Immune lineage."),
        panel("chga_hormone_negative", "CHGA⁺ hormone-negative",
          "Percent of typed intra endocrine cells (α, β, δ and CHGA⁺ hormone-negative) in each donor’s islets and clusters.")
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
  measured <- endpoints$percent[endpoints$endpoint %in% endpoint & is.finite(endpoints$percent)]
  top <- max(c(0, measured))
  ticks <- pretty(c(0, if (top > 0) top else 1), n = 4)
  p <- plotly::plot_ly()
  for (i in seq_along(groups)) {
    group <- groups[i]
    donors <- endpoints[endpoints$donor_status == group, , drop = FALSE]
    # Reuse donor positions on both panels, including donors with a zero numerator.
    ids <- sort(unique(as.integer(donors$case_id)))
    d <- donors[donors$endpoint %in% endpoint & is.finite(donors$percent), , drop = FALSE]
    if (!nrow(d)) next
    offsets <- if (length(ids) > 1L) seq(-0.32, 0.32, length.out = length(ids)) else 0
    x <- i + offsets[match(as.integer(d$case_id), ids)]
    p <- plotly::add_trace(p, type = "scatter", mode = "markers",
      x = x, y = d$percent, key = as.character(d$case_id), name = group, showlegend = FALSE,
      text = paste0("Donor ", d$case_id, " (", group, ")<br>", d$numerator, " / ", d$denominator,
        " cells<br>", signif(d$percent, 4), "%"),
      hoverinfo = "text", cliponaxis = FALSE,
      marker = list(size = 10, color = unname(colors[group]), line = list(width = 0.6, color = "#333333")))
  }
  if (!length(measured)) {
    p <- plotly::add_trace(p, x = numeric(), y = numeric(), type = "scatter", mode = "markers", showlegend = FALSE)
    p <- plotly::layout(p, annotations = list(list(text = "No measured donor values", x = 0.5, y = 0.5,
      xref = "paper", yref = "paper", showarrow = FALSE)))
  }
  p <- plotly::layout(p, margin = list(l = 53, r = 15, t = 12, b = 55),
    font = list(family = "Arial", color = "#000000"), paper_bgcolor = "white", plot_bgcolor = "white",
    hoverlabel = list(bgcolor = "white", font = list(family = "Arial", color = "#000000")),
    xaxis = list(title = "Disease group", range = c(0.5, 3.5), tickmode = "array",
      tickvals = seq_along(groups), ticktext = c("ND", "AAb+", "T1D"), showgrid = FALSE, zeroline = FALSE),
    yaxis = list(title = "Cells (%)", range = c(0, max(ticks)), tickmode = "array", tickvals = ticks[ticks >= 0]))
  plotly_islet_config(p, paste0("donor_", endpoint), theme_mode = "light")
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
            if (key == "object_scores") {
              utils::write.csv(w$trajectory_scores, file, row.names = FALSE, na = "")
              return(invisible(NULL))
            }
            if (key %in% c("endpoints", "contrasts")) {
              utils::write.csv(w[[key]], file, row.names = FALSE, na = "")
              return(invisible(NULL))
            }
            registry <- jsonlite::read_json(data_path("manifest.json"), simplifyVector = FALSE)$artifacts
            source <- data_path(registry[[paste0("workbook_", key)]]$relative_path)
            if (!file.copy(source, file, overwrite = TRUE)) stop("The requested analysis file could not be copied.")
          }, contentType = "text/csv"
        )
      })
    }
    if (section == "trajectory") {
      output$donors <- plotly::renderPlotly({
        d <- analysis()$donor_scores
        objects <- analysis()$trajectory_scores
        status <- c("ND", "Aab+", "T1D")
        d <- d[order(match(d$donor_status, status), suppressWarnings(as.integer(d$case_id))), , drop = FALSE]
        p <- plotly::plot_ly()
        for (s in status) {
          donors <- d[d$donor_status == s, , drop = FALSE]
          values <- objects[objects$case_id %in% donors$case_id, , drop = FALSE]
          if (!nrow(values)) next
          p <- plotly::add_trace(p,
            type = "box", name = s, x = values$case_id, y = values$pseudotime_raw,
            boxpoints = FALSE, legendgroup = s, marker = list(color = unname(donor_colors()[s])),
            line = list(color = unname(donor_colors()[s])), fillcolor = plotly::toRGB(unname(donor_colors()[s]), alpha = 0.27),
            hoverinfo = "x+y+name"
          )
          p <- plotly::add_trace(p,
            type = "scatter", mode = "markers", showlegend = FALSE, legendgroup = s,
            x = donors$case_id, y = donors$median_score, marker = list(
              color = unname(donor_colors()[s]), size = 9,
              line = list(color = "black", width = 1)
            ), text = paste0(
              "Donor ", donors$case_id, " (", s, ")<br>Objects: ",
              donors$n_objects, "<br>Median: ", signif(donors$median_score, 4)
            ), hoverinfo = "text"
          )
        }
        p <- workbook_plotly(p, "shared_score_by_donor")
        plotly::layout(p,
          xaxis = list(title = "Donor ID", type = "category", categoryorder = "array", categoryarray = d$case_id),
          yaxis = list(title = "Raw diffusion pseudotime")
        )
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
