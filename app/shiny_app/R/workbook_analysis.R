# Registered cohort analyses for the object embedding and donor-level summaries.
WORKBOOK_COLUMNS <- list(
  object_scores = c(
    "object_uuid", "case_id", "donor_status", "object_key", "object_class", "pseudotime_raw",
    "leiden_cluster", "umap1", "umap2", "area_um2", "frac_alpha", "frac_beta", "frac_delta", "frac_chga",
    "paga_x", "paga_y", "paga_cluster", "is_dpt_root", "pseudotime_rank", "total_cells_core", "total_cells_peri"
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
    root_rows <- which(as.logical(objects$is_dpt_root))
    if (length(root_rows) != 1L || !identical(as.character(objects$object_uuid[root_rows]), ready$root_uuid) ||
      as.integer(ready$n_fitted) != nrow(objects) || as.numeric(ready$selected_resolution) != selected[[1L]] ||
      !length(ready$features) || any(!is.finite(as.matrix(objects[c("umap1", "umap2", "paga_x", "paga_y", "pseudotime_raw")])))) {
      stop("The fitted object census or root disagrees with the graph provenance.", call. = FALSE)
    }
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
  d <- w$object_scores
  out <- data.frame(islet_id = paste(d$case_id, d$object_key, sep = "_"), pseudotime = as.numeric(d$pseudotime_raw))
  attr(out, "features") <- as.character(unlist(w$ready$features, use.names = FALSE))
  attr(out, "root_method") <- as.character(w$ready$root_method)
  attr(out, "root_islet_id") <- as.character(w$ready$root_islet_id)
  attr(out, "n_without_inputs") <- as.integer(w$ready$n_without_inputs)
  if (layout) {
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
        shiny::p("Each distribution contains the fitted islets and clusters from one donor. The point marks the median raw diffusion score. Scores measure cross-sectional tissue similarity to the donor-balanced, β-rich ND reference."),
        plotly::plotlyOutput(ns("donors"), height = "470px"),
        workbook_download(ns, "object_scores", "Download fitted objects"), workbook_download(ns, "donor_scores", "Download donor summaries")
      ),
      workbook_card(
        "Exploratory donor-median model",
        shiny::p("One median per donor is modeled by disease group, age and sex. The full-cohort estimates and 95% intervals are in raw score units. Select a donor to inspect the fit after its omission."),
        shiny::uiOutput(ns("model_omission")), shiny::uiOutput(ns("model_coverage")), shiny::tableOutput(ns("model_table")),
        workbook_download(ns, "model", "Download all model fits")
      ),
      workbook_card(
        "Leiden reproducibility",
        shiny::p("Adjusted Rand agreement compares partitions of the same objects across random seeds and donor omissions. The selected resolution also requires clusters supported across donors."),
        plotly::plotlyOutput(ns("stability"), height = "370px"), shiny::textOutput(ns("selected_resolution")),
        workbook_download(ns, "leiden_stability", "Download resolution checks")
      )
    ))
  }
  shiny::tagList(
    workbook_card(
      "Unclassified and CHGA⁺ hormone-negative cells by donor",
      shiny::selectInput(ns("endpoint"), "Cell population", c(
        "Unclassified" = "unclassified",
        "CHGA⁺ hormone-negative" = "chga_hormone_negative"
      )),
      shiny::textOutput(ns("endpoint_denominator")), plotly::plotlyOutput(ns("donor_endpoints"), height = "360px"),
      shiny::p("Disease-group contrasts are in percentage points, with 95% intervals and multiplicity-adjusted P values."),
      shiny::tableOutput(ns("contrasts")), workbook_download(ns, "endpoints", "Download donor values"),
      workbook_download(ns, "contrasts", "Download contrasts")
    ),
    workbook_card(
      "Cell composition by Leiden cluster",
      shiny::p("Color shows the percentage of measured intra cells in each fitted cluster. Dot area shows the fraction of contributing donors with that phenotype. Zero support uses the smallest mark. The shared color scale expands percentages below 10% using an inverse-hyperbolic-sine transform. Hover for cell and donor counts. The camera saves a PNG."),
      shiny::uiOutput(ns("cluster_dot_ui")), shiny::uiOutput(ns("cluster_size_key")),
      shiny::p("CHGA⁺ hormone-negative cells are also shown as a percentage of the four typed intra endocrine populations. CHGA contributes to the fitted embedding, so these differences are descriptive."),
      shiny::tableOutput(ns("chga_clusters")), workbook_download(ns, "cluster_composition", "Download cluster dotplot data")
    ),
    workbook_card(
      "Marker positivity by phenotype",
      shiny::p("Color shows the percentage positive among callable cells of that phenotype. Dot area scales with the logarithm of one plus the callable cell count so low-abundance phenotypes remain visible. A cross marks an unavailable measurement. The color scale matches the composition dotplot. Hover for positive and callable counts. Ki67 uses cells with a callable nuclear measurement. The camera saves a PNG."),
      shiny::uiOutput(ns("marker_dot_ui")), shiny::uiOutput(ns("marker_size_key")), workbook_download(ns, "marker_profiles", "Download marker dotplot data")
    )
  )
}

workbook_plotly <- function(p, name) {
  p |>
    plotly::layout(
      font = list(family = "Arial", color = "#000000"), margin = list(l = 74, r = 28, t = 28, b = 68),
      hoverlabel = list(align = "left")
    ) |>
    plotly_islet_config(name)
}

workbook_p_text <- function(x) {
  ifelse(is.na(x), NA_character_, ifelse(x == 0, "0", formatC(x, digits = 3L, format = "g", flag = "#")))
}

workbook_dotplot <- function(data, kind) {
  cluster <- identical(kind, "cluster")
  text <- function(x) htmltools::htmlEscape(as.character(x))
  if (cluster) {
    x <- as.character(data$leiden_cluster)
    value <- data$numerator
    total <- data$denominator
    size <- 100 * data$n_donors / ifelse(data$n_donors_total > 0, data$n_donors_total, NA_real_)
    hover <- paste0(
      "Leiden ", text(x), "<br>", text(phenotype_text(data$source_phenotype)), "<br>Intra cells: ", value, " / ", total,
      "<br>Donors with phenotype: ", data$n_donors, " / ", data$n_donors_total
    )
    axis <- "Leiden cluster"
    size_scale <- 100
  } else {
    x <- as.character(data$marker)
    value <- data$positive
    total <- data$callable
    size <- log1p(total)
    hover <- paste0(text(phenotype_text(data$source_phenotype)), "<br>", text(x), "<br>Positive: ", value, "<br>Callable: ", total)
    axis <- "Marker"
    size_scale <- max(c(1, size), na.rm = TRUE)
  }
  pct <- data$percent
  use <- total > 0 & is.finite(pct)
  rows <- data.frame(
    x = x, y = phenotype_text(data$source_phenotype), pct = pct,
    size = 23 * sqrt(pmax(size, 0) / size_scale),
    hover = paste0(hover, "<br>", ifelse(use, sprintf("%.3g%%", pct), "Unavailable"))
  )
  ticks <- c(0, 0.5, 1, 2, 5, 10, 25, 50, 100)
  p <- plotly::plot_ly()
  if (any(use)) {
    p <- plotly::add_trace(p,
      x = rows$x[use], y = rows$y[use], type = "scatter", mode = "markers",
      text = rows$hover[use], hoverinfo = "text", showlegend = FALSE,
      marker = list(
        size = pmax(3, rows$size[use]), color = asinh(rows$pct[use]), cmin = 0, cmax = asinh(100), colorscale = "Viridis", showscale = TRUE,
        colorbar = list(title = if (cluster) "% intra cells" else "% positive", tickvals = asinh(ticks), ticktext = as.character(ticks)), line = list(color = "#808080", width = 0.5)
      )
    )
  }
  if (any(!use)) {
    p <- plotly::add_trace(p,
      x = rows$x[!use], y = rows$y[!use], type = "scatter", mode = "markers",
      text = rows$hover[!use], hoverinfo = "text", name = "Unavailable", marker = list(size = 7, color = "#aaa", symbol = "x")
    )
  }
  p <- workbook_plotly(p, paste0("workbook_", kind, "_dotplot"))
  category_order <- if (cluster) as.character(sort(unique(as.integer(x)))) else unique(x)
  plotly::layout(p,
    xaxis = list(type = "category", title = axis, automargin = TRUE, categoryorder = "array", categoryarray = category_order),
    yaxis = list(type = "category", title = "", automargin = TRUE), margin = list(l = 160, r = 60, t = 12, b = 65)
  )
}

workbook_size_key <- function(title, labels, diameters) {
  tags <- shiny::tags
  tags$div(style = "display:flex;align-items:center;gap:14px;flex-wrap:wrap;margin-left:3%;",
    tags$strong(title),
    lapply(seq_along(labels), function(i) {
      dot <- sprintf("display:inline-block;border-radius:50%%;background:#666;width:%.1fpx;height:%.1fpx;", diameters[i], diameters[i])
      tags$span(style = "display:inline-flex;align-items:center;gap:5px;", tags$span(style = dot), labels[i])
    }))
}

workbook_view_server <- function(id, section, donor_colors) {
  shiny::moduleServer(id, function(input, output, session) {
    analysis <- shiny::reactive(shiny::req(workbook_analysis()))
    tables <- if (section == "trajectory") {
      c("object_scores", "donor_scores", "model", "leiden_stability")
    } else {
      c("endpoints", "contrasts", "cluster_composition", "marker_profiles")
    }
    for (name in tables) {
      local({
        key <- name
        output[[paste0("download_", key)]] <- shiny::downloadHandler(
          filename = function() paste0("workbook_", key, ".csv"),
          content = function(file) {
            # Keep analytic rows, source identifiers, unknown denominators and full numeric precision.
            registry <- jsonlite::read_json(data_path("manifest.json"), simplifyVector = FALSE)$artifacts
            shiny::req(analysis()[[key]])
            source <- data_path(registry[[paste0("workbook_", key)]]$relative_path)
            if (!file.copy(source, file, overwrite = TRUE)) stop("The requested analysis file could not be copied.")
          }, contentType = "text/csv"
        )
      })
    }
    if (section == "trajectory") {
      output$donors <- plotly::renderPlotly({
        d <- analysis()$donor_scores
        objects <- analysis()$object_scores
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
      output$model_omission <- shiny::renderUI({
        choices <- stats::na.omit(unique(analysis()$model$omitted_donor))
        shiny::selectInput(session$ns("omitted_donor"), "Model fit", choices = c(
          "Full cohort" = "full",
          stats::setNames(as.character(choices), paste("Omit donor", choices))
        ), selected = "full")
      })
      output$model_coverage <- shiny::renderUI({
        d <- analysis()$donor_scores
        included <- is.finite(d$median_score) & is.finite(d$age_years) & !is.na(d$sex) & nzchar(d$sex)
        missing <- d$case_id[!included]
        shiny::p(sprintf(
          "Full-model coverage: %d of %d donors.%s", sum(included), nrow(d),
          if (length(missing)) paste(" Missing model inputs for", paste(missing, collapse = ", ")) else ""
        ))
      })
      output$model_table <- shiny::renderTable(
        {
          d <- analysis()$model
          excluded <- input$omitted_donor %||% "full"
          keep <- if (excluded == "full") is.na(d$omitted_donor) | !nzchar(d$omitted_donor) else d$omitted_donor %in% excluded
          d <- d[keep, , drop = FALSE]
          data.frame(
            Term = d$term, Estimate = signif(d$estimate, 4), "Lower 95%" = signif(d$ci_low, 4), "Upper 95%" = signif(d$ci_high, 4),
            "P value" = workbook_p_text(d$p_value), check.names = FALSE
          )
        },
        digits = 4,
        na = "Unavailable"
      )
      output$stability <- plotly::renderPlotly({
        d <- analysis()$leiden_stability
        d$comparison <- ifelse(d$perturbation == "donor_omission", "Donor omitted", "Random seed")
        p <- plotly::plot_ly(d,
          x = ~ factor(resolution), y = ~ari, color = ~comparison, type = "box", boxpoints = "all",
          text = ~ paste0(
            "Resolution: ", resolution, "<br>", comparison, " ", replicate, "<br>Shared objects: ",
            n_shared, "<br>Clusters: ", n_clusters, "<br>Adjusted Rand: ", signif(ari, 4)
          ), hoverinfo = "text"
        )
        p <- workbook_plotly(p, "leiden_stability")
        plotly::layout(p,
          boxmode = "group", xaxis = list(title = "Leiden resolution", type = "category"),
          yaxis = list(title = "Adjusted Rand agreement")
        )
      })
      output$selected_resolution <- shiny::renderText({
        d <- analysis()$object_scores
        counts <- table(d$leiden_cluster)
        support <- tapply(d$case_id, d$leiden_cluster, function(x) length(unique(x)))
        paste0(
          "Selected resolution ", analysis()$selected_resolution, ". ",
          paste(sprintf("Cluster %s: %d objects from %d donors", names(counts), as.integer(counts), support[names(counts)]), collapse = ". "), "."
        )
      })
    } else {
      output$endpoint_denominator <- shiny::renderText({
        if ((input$endpoint %||% "unclassified") == "unclassified") {
          "Percent of all physically eligible, unique tissue cells in each donor. Unclassified is the displayed name for the Panel undetected source code. Unresolved identity, supported broad lineage and QC exclusions have separate dispositions."
        } else {
          "Percent of all typed intra α, β, δ and CHGA⁺ hormone-negative cells in the donor’s islets and clusters."
        }
      })
      output$donor_endpoints <- plotly::renderPlotly({
        d <- analysis()$endpoints
        d <- d[d$endpoint %in% (input$endpoint %||% "unclassified"), , drop = FALSE]
        d$donor_status <- factor(d$donor_status, levels = c("ND", "Aab+", "T1D"))
        p <- plotly::plot_ly(d,
          x = ~donor_status, y = ~percent, type = "scatter", mode = "markers", color = ~donor_status,
          colors = donor_colors(), marker = list(size = 10), text = ~ paste0(
            "Donor ", case_id, "<br>", numerator, " / ", denominator,
            " cells<br>", signif(percent, 4), "%"
          ), hoverinfo = "text", showlegend = FALSE
        )
        p <- workbook_plotly(p, "cohort_donor_cell_percent")
        plotly::layout(p,
          xaxis = list(title = "Disease group", categoryorder = "array", categoryarray = c("ND", "Aab+", "T1D")),
          yaxis = list(title = "Percent of denominator cells", rangemode = "tozero")
        )
      })
      output$contrasts <- shiny::renderTable(
        {
          d <- analysis()$contrasts
          d <- d[d$endpoint %in% (input$endpoint %||% "unclassified"), , drop = FALSE]
          data.frame(
            "Group A" = d$group_a, "Group B" = d$group_b, "Difference (pp)" = signif(d$estimate_pp, 4),
            "Lower 95% (pp)" = signif(d$ci_low_pp, 4), "Upper 95% (pp)" = signif(d$ci_high_pp, 4),
            "Adjusted P" = workbook_p_text(d$p_adj), check.names = FALSE
          )
        },
        digits = 4,
        na = "Unavailable"
      )
      for (kind in c("cluster", "marker")) {
        local({
          type <- kind
          table_key <- if (type == "cluster") "cluster_composition" else "marker_profiles"
          output[[paste0(type, "_dot_ui")]] <- shiny::renderUI({
            h <- 150 + 30 * length(unique(analysis()[[table_key]]$phenotype))
            plotly::plotlyOutput(session$ns(paste0(type, "_dot")), height = paste0(max(350, h), "px"))
          })
          output[[paste0(type, "_dot")]] <- plotly::renderPlotly(workbook_dotplot(analysis()[[table_key]], type))
        })
      }
      output$cluster_size_key <- shiny::renderUI({
        workbook_size_key("Donors with phenotype", c("25%", "50%", "100%"), 23 * sqrt(c(0.25, 0.5, 1)))
      })
      output$marker_size_key <- shiny::renderUI({
        largest <- max(analysis()$marker_profiles$callable, na.rm = TRUE)
        ticks <- c(100, 10000, 1000000)
        ticks <- unique(c(ticks[ticks < largest], largest))
        workbook_size_key("Callable cells", format(ticks, big.mark = ",", scientific = FALSE, trim = TRUE),
                          23 * sqrt(log1p(ticks) / log1p(largest)))
      })
      output$chga_clusters <- shiny::renderTable(
        {
          d <- analysis()$cluster_composition
          names_source <- if ("source_phenotype" %in% names(d)) d$source_phenotype else d$phenotype
          d <- d[grepl("CHGA", names_source, fixed = TRUE), , drop = FALSE]
          data.frame(
            "Leiden cluster" = d$leiden_cluster, "CHGA⁺ hormone-negative cells" = d$numerator,
            "Four typed endocrine populations (cells)" = d$endocrine_denominator,
            "CHGA⁺ hormone-negative (%)" = signif(d$percent_of_typed_endocrine, 4), check.names = FALSE
          )
        },
        digits = 4,
        na = "Unavailable"
      )
    }
  })
}
