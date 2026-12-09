# Pseudotime x-axis extent, derived in ONE place so the scatter and the strip heatmap
# stacked directly beneath it always share an x-extent. Tied x positions can spread
# within the domain by up to 1.2% of its width. Both panels reserve the same edge margin.
#
# Returns:
#   dom    : the data domain, used for BINNING (bins must cover data, not padding)
#   jitter : the jitter half-width
#   lim    : dom expanded by `jitter`, used for AXIS LIMITS in both panels
traj_pt_extent <- function(pt, jitter_frac = 0.012) {
  # suppressWarnings: an all-NA pt column makes range() emit "no non-missing arguments"
  # and return c(Inf, -Inf); the is.finite guard below is the intended handling.
  dom <- suppressWarnings(range(pt[is.finite(pt)]))
  if (!all(is.finite(dom))) dom <- c(0, 1)
  if (diff(dom) == 0) {
    half <- max(0.05, abs(dom[1]) * 0.05)
    dom <- c(max(0, dom[1] - half), dom[2] + half)
  }
  j <- diff(dom) * jitter_frac
  list(dom = dom, jitter = j, lim = c(dom[1] - j, dom[2] + j))
}

# Registered values carried with the percentile to every plotted row.
TRAJ_REGISTERED_COLUMNS <- c("score", "score_endocrine", "score_immune", "donor_weight", "one_cell_shift",
                             "few_endocrine_cells", "outside_nd_size_range")

# The registered pseudotime (donor-balanced percentile) of each `obs` row. trajectory_registered() is the
# only source, and nothing is fitted here. Objects that are not on the registered axis get NA, which
# removes them from every plot. The "registered" attribute holds the other registered columns, one row
# per `obs` row.
traj_pseudotime_column <- function(obs) {
  out <- rep(NA_real_, nrow(obs))
  registered <- trajectory_registered()
  if (!is.data.frame(registered) || !nrow(registered)) {
    attr(out, "engine") <- "unavailable"
    attr(out, "n_islets") <- 0L
    return(out)
  }
  ids <- as.character(obs$combined_islet_id)
  if (all(is.na(ids)) || !any(ids %in% registered$islet_id)) {
    ids <- paste0(as.character(obs$imageid), "_",
                  sub("^Islet_Islet_", "Islet_", as.character(obs$base_islet_id)))
  }
  row <- match(ids, registered$islet_id)
  # One name stands for one object. A different UUID means the table describes other objects.
  if (!is.null(obs$qupath_object_id) && !is.null(registered$object_uuid)) {
    differs <- as.character(obs$qupath_object_id) != as.character(registered$object_uuid[row])
    if (any(differs, na.rm = TRUE)) stop("A trajectory object differs from its registered object.", call. = FALSE)
  }
  out <- as.numeric(registered$pseudotime[row])
  attr(out, "engine") <- attr(registered, "engine") %||% "registered"
  attr(out, "method") <- attr(registered, "method")
  attr(out, "n_islets") <- sum(is.finite(out))
  attr(out, "n_registered") <- nrow(registered)
  attr(out, "n_donors") <- attr(registered, "n_donors")
  values <- registered[row, intersect(TRAJ_REGISTERED_COLUMNS, names(registered)), drop = FALSE]
  rownames(values) <- NULL
  attr(out, "registered") <- values
  out
}

#' One line naming the inputs of the registered score in their two halves, in display names.
#' `inputs` is the registered list (ready$inputs): source_class, half and direction per input.
trajectory_inputs_text <- function(inputs) {
  if (is.data.frame(inputs)) inputs <- lapply(seq_len(nrow(inputs)), function(i) as.list(inputs[i, , drop = FALSE]))
  field <- function(name) vapply(inputs, function(i) as.character(i[[name]] %||% NA)[1], character(1))
  half <- field("half")
  label <- field("source_class")
  keep <- !is.na(half) & !is.na(label)
  if (!any(keep)) return("Score inputs: not registered for this data root")
  label <- unname(phenotype_text(label))
  direction <- suppressWarnings(as.numeric(field("direction")))
  sense <- ifelse(is.na(direction), "", ifelse(direction < 0, " (lower = higher pseudotime)", " (higher = higher pseudotime)"))
  measured <- c(endocrine = " (intra, share of the typed intra endocrine cells)",
                immune = " (intra + peri (0–20 µm), fraction of all cells)")
  part <- function(h) {
    i <- which(keep & half == h)
    # Neighbouring classes with one direction share its note.
    run <- cumsum(c(TRUE, sense[i][-1] != sense[i][-length(i)]))
    classes <- vapply(split(i, run), function(j) paste0(paste(label[j], collapse = ", "), sense[j[1]]),
                      character(1))
    paste0(h, " half", if (h %in% names(measured)) measured[[h]] else "", ": ", paste(classes, collapse = "; "))
  }
  paste0("Score inputs: ", paste(vapply(unique(half[keep]), part, character(1)), collapse = " | "))
}

# The plotted x value of the selected scale: the registered percentile, or the registered score.
# Both are used as registered. Nothing is ranked here.
apply_pt_scale <- function(df, pt_scale) {
  column <- if (identical(pt_scale, "score")) "score" else "percentile"
  df$pt <- if (column %in% names(df)) as.numeric(df[[column]]) else rep(NA_real_, nrow(df))
  df
}

traj_pt_axis_title <- function(pt_scale) {
  if (identical(pt_scale, "score")) "Score (0 = ND mean)" else "Pseudotime (subject-balanced percentile)"
}

# The name of the x value in hover text.
traj_pt_word <- function(pt_scale) if (identical(pt_scale, "score")) "Score" else "Pseudotime"

# The provenance line that names the scale shown.
traj_pt_scale_line <- function(pt_scale) {
  if (identical(pt_scale, "score")) "Scale shown: score (0 = ND mean)"
  else "Scale shown: pseudotime (subject-balanced percentile of the score)"
}

# The registered columns behind the object columns of a download, named by the download's column.
TRAJ_COLUMN_SOURCES <- c(pseudotime = "pseudotime_rank", score = "pseudotime_raw",
                         score_endocrine = "score_endocrine", score_immune = "score_immune",
                         donor_weight = "donor_weight", one_cell_shift = "one_cell_shift",
                         few_endocrine_cells = "few_endocrine_cells",
                         outside_nd_size_range = "outside_nd_size_range")

# The registered definition of each of those columns as a CSV header line, "column: definition".
# A column the registered record does not define gets no line.
trajectory_column_definitions <- function(ready) {
  definitions <- as.list(ready$column_definitions)
  lines <- vapply(names(TRAJ_COLUMN_SOURCES), function(column) {
    text <- definitions[[TRAJ_COLUMN_SOURCES[[column]]]]
    if (is.character(text) && length(text) == 1L && !is.na(text) && nzchar(text)) paste0(column, ": ", text)
    else NA_character_
  }, character(1))
  unname(lines[!is.na(lines)])
}

# AnnData retains its feature axis even when R gives an empty var metadata frame numeric row names.
trajectory_marker_names <- function(adata) as.character(adata$var_names)

# The scatter's object rows as downloaded. `pseudotime` is the registered percentile and `score` the
# registered score, whatever scale is shown.
trajectory_umap_export <- function(displayed, metadata) {
  if (!is.data.frame(displayed) || !nrow(displayed)) return(NULL)
  columns <- c("case_id", "islet_key", "combined_islet_id", "object_uuid", "donor_status",
               "umap_1", "umap_2", "percentile", TRAJ_REGISTERED_COLUMNS, "feature_name", "value",
               "numerator", "denominator", "cells_core", "total_cells", "islet_diam_um")
  out <- displayed[, intersect(columns, names(displayed)), drop = FALSE]
  out <- trajectory_join_donor_metadata(out, metadata)
  titles <- c(percentile = "pseudotime", value = "feature_value", numerator = "feature_numerator",
              denominator = "feature_denominator", cells_core = "total_cells_core")
  selected <- intersect(names(titles), names(out))
  names(out)[match(selected, names(out))] <- unname(titles[selected])
  out
}

# The composition UMAP download: the registered rows of the drawn objects with their donor fields, and
# the scatter's selected measure joined by object name. `scatter` is trajectory_umap_export() output or
# NULL; `metadata` is the donor table or NULL.
trajectory_registered_umap_export <- function(objects, scatter = NULL, metadata = NULL) {
  if (!is.data.frame(objects) || !nrow(objects)) return(NULL)
  titles <- c(pseudotime_rank = "pseudotime", pseudotime_raw = "score", umap1 = "umap_1", umap2 = "umap_2")
  columns <- c("object_uuid", "case_id", "object_key", "object_class", "donor_status",
               "pseudotime_rank", "pseudotime_raw", setdiff(TRAJ_REGISTERED_COLUMNS, "score"),
               "umap1", "umap2", "leiden_cluster", "area_um2", "frac_alpha", "frac_beta", "frac_delta",
               "frac_chga", "total_cells_core", "total_cells_peri")
  out <- objects[, intersect(columns, names(objects)), drop = FALSE]
  selected <- intersect(names(titles), names(out))
  names(out)[match(selected, names(out))] <- unname(titles[selected])
  out$islet_key <- objects$object_key
  out$combined_islet_id <- paste(objects$case_id, objects$object_key, sep = "_")
  if (is.data.frame(metadata)) out <- trajectory_join_donor_metadata(out, metadata)
  if (is.data.frame(scatter) && "combined_islet_id" %in% names(scatter)) {
    row <- match(out$combined_islet_id, scatter$combined_islet_id)
    for (column in setdiff(names(scatter), names(out))) out[[column]] <- scatter[[column]][row]
  }
  rownames(out) <- NULL
  out
}

# Both PAGA panels draw one registered layout, with independent display colorings.
PAGA_COLOR_CHOICES <- c("Pseudotime" = "pseudotime", "Score" = "score",
                        "Endocrine half-score" = "score_endocrine", "Immune half-score" = "score_immune",
                        "Subject Status" = "donor_status", "Leiden Cluster" = "leiden", "Subject" = "case_id",
                        "Selected Feature" = "feature")

# The PAGA download: one row per object with the positions as drawn (fa_1 / fa_2), the registered
# positions (base_fa_1 / base_fa_2), the registered values and the donor fields.
PAGA_EXPORT_COLUMNS <- c("islet_id", "object_uuid", "case_id", "donor_status", "total_cells_core", "leiden",
                         "fa_1", "fa_2", "base_fa_1", "base_fa_2", "pseudotime", TRAJ_REGISTERED_COLUMNS)
paga_export <- function(d, donor_fields = unname(TRAJ_DONOR_FIELDS)) {
  if (!is.data.frame(d)) return(data.frame())
  columns <- c(PAGA_EXPORT_COLUMNS, donor_fields, "C_peptide_censored")
  out <- d[, intersect(columns, names(d)), drop = FALSE]
  rownames(out) <- NULL
  out
}

# Column names as a download shows them: the donor's sex is "sex".
trajectory_export_names <- function(out) {
  if (is.data.frame(out) && "gender" %in% names(out) && !"sex" %in% names(out)) {
    names(out)[names(out) == "gender"] <- "sex"
  }
  out
}

# Join a selected feature by immutable object identity; coloring must never
# filter or reorder the PAGA cohort. Missing feature values stay missing.
paga_display_data <- function(d, colour_by, feature_data = NULL, clinical_fields = character()) {
  if (is.null(d) || !nrow(d)) return(NULL)
  clinical_fields <- clinical_fields[clinical_fields %in% names(d)]
  choices <- c(PAGA_COLOR_CHOICES[PAGA_COLOR_CHOICES %in% c(names(d), "feature")], clinical_fields)
  if (!is.character(colour_by) || length(colour_by) != 1L ||
      is.na(colour_by) || !(colour_by %in% unname(choices))) colour_by <- "pseudotime"
  d$.key <- trajectory_link_key(d$case_id, sub("^[0-9]+_", "", d$islet_id))
  title <- names(choices)[match(colour_by, choices)]
  if (identical(colour_by, "feature")) {
    d$.colour <- rep(NA_real_, nrow(d))
    if (!is.null(feature_data) && all(c("combined_islet_id", "value") %in% names(feature_data))) {
      d$.colour <- feature_data$value[match(d$islet_id, feature_data$combined_islet_id)]
      if (nrow(feature_data) && "feature_name" %in% names(feature_data) &&
          !is.na(feature_data$feature_name[1]) && nzchar(feature_data$feature_name[1]))
        title <- feature_data$feature_name[1]
    }
  } else {
    d$.colour <- d[[colour_by]]
  }
  if (colour_by %in% c("donor_status", "leiden", "case_id")) d$.colour <- as.character(d$.colour)
  number <- function(label, column) {
    if (column %in% names(d)) paste0("<br>", label, ": ", round(d[[column]], 4)) else ""
  }
  flags <- c("few_endocrine_cells", "outside_nd_size_range", "one_cell_shift")
  d$.hover <- paste0("Object: ", d$islet_id,
                     "<br>Subject: ", d$case_id, " (", d$donor_status, ")",
                     number("Pseudotime", "pseudotime"), number("Score", "score"),
                     number("Endocrine half-score", "score_endocrine"),
                     number("Immune half-score", "score_immune"),
                     "<br>Leiden: ", d$leiden,
                     if (identical(colour_by, "feature")) paste0("<br>", title, ": ",
                       ifelse(is.finite(d$.colour), round(d$.colour, 4), "Unavailable")) else "",
                     if (all(flags %in% names(d)))
                       balanced_flag_lines(d$few_endocrine_cells, d$outside_nd_size_range, d$one_cell_shift)
                     else "")
  if (colour_by %in% clinical_fields) {
    shown <- trajectory_donor_display(d, colour_by)
    d$.hover <- paste0(d$.hover, "<br>", htmltools::htmlEscape(title), ": ", htmltools::htmlEscape(shown))
    if (is.numeric(d$.colour)) {
      if (colour_by == "C_peptide_ng_mL" && "C_peptide_censored" %in% names(d))
        d$.colour[d$C_peptide_censored %in% TRUE] <- NA_real_
      if (length(unique(d$.colour[is.finite(d$.colour)])) <= 1L) d$.colour <- shown
    } else {
      d$.colour <- shown
    }
  }
  list(data = d, colour_by = colour_by, title = title)
}

# Map the selected measure on the displayed islets. The asinh scale keeps zero and
# the full upper tail while resolving differences among small positive measurements.
trajectory_umap_colour <- function(df) {
  df <- df[is.finite(df$umap_1) & is.finite(df$umap_2) & is.finite(df$value), , drop = FALSE]
  values <- sort(unique(df$value))
  if (!length(values)) return(list(data = df))
  if (length(values) == 1L) {
    label <- format(values, digits = 5, trim = TRUE)
    df$.colour <- factor(rep(label, nrow(df)))
    return(list(data = df, palette = setNames("#8c7188", label)))
  }
  unit <- stats::median(abs(df$value[df$value != 0]))
  df$.colour <- asinh(df$value / unit)
  limits <- range(df$.colour)
  ticks <- if (length(values) <= 5) asinh(values / unit) else seq(limits[1], limits[2], length.out = 5)
  list(data = df, limits = limits, ticks = ticks,
       labels = format(signif(unit * sinh(ticks), 4), trim = TRUE))
}

trajectory_server <- function(id, prepared, selected_islet, forced_image, active_tab = reactive("Trajectory"),
                              donor_colors_reactive = reactive(DONOR_COLORS_BRIGHT),
                              remove_outliers = reactive(FALSE),
                              outlier_threshold = reactive(3.0), macrophage_markers = reactiveVal(character(0)),
                              phenotype_palette_name = reactive("High Contrast")) {
  # `remove_outliers` / `outlier_threshold` are accepted but UNUSED: app.R still
  # passes them to every analysis module, and changing that signature is a wider
  # edit than this tab. The Trajectory tab no longer exposes or applies them.
  moduleServer(id, function(input, output, session) {
    workbook_view_server("workbook", "trajectory", donor_colors_reactive)
    ns <- session$ns
    bind_macrophage_marker_inputs(input, session, "mac_markers", macrophage_markers)

    # ---------- H5AD Path Resolution ----------
    resolve_traj_path <- function() {
      cand <- c(
        data_path("adata_ins_root.h5ad"),
        file.path("..", "..", "scripts", "adata_ins_root.h5ad"),
        if (!is.null(project_root)) file.path(project_root, "data", "adata_ins_root.h5ad") else NULL,
        if (!is.null(project_root)) file.path(project_root, "scripts", "adata_ins_root.h5ad") else NULL,
        Sys.getenv("ADATA_PATH", unset = "")
      )
      cand <- cand[nzchar(cand)]
      for (p in cand) if (file.exists(p)) return(p)
      NULL
    }

    traj_path <- resolve_traj_path()

    # ---------- Reactive state ----------
    traj <- reactiveVal(NULL)
    donor_metadata <- reactive(trajectory_donor_metadata())
    traj_load_attempted <- reactiveVal(FALSE)
    # The provenance record of the registered analysis. NULL when this data root registers none.
    registered_ready <- function() tryCatch(workbook_analysis()$ready, error = function(e) NULL)
    y_mode <- function() input$traj_y_mode %||% "fraction"
    pt_scale <- function() input$pt_scale %||% "percentile"

    # ---------- Lazy H5AD loader ----------
    observe({
      if (traj_load_attempted()) return()

      cur <- traj_path
      if (is.null(cur) || !file.exists(cur)) cur <- resolve_traj_path()
      if (is.null(cur) || !file.exists(cur)) return()

      traj_load_attempted(TRUE)

      if (!requireNamespace("anndata", quietly = TRUE)) {
        traj(list(error = "R package 'anndata' not installed.", error_detail = NULL))
        return()
      }

      ad <- NULL
      norm_path <- tryCatch(normalizePath(cur, mustWork = TRUE), error = function(e) cur)

      ad <- tryCatch(
        withProgress(message = "Loading data", value = 0.2, {
          result <- islet_read_h5ad_shared(norm_path)
          incProgress(0.7)
          result
        }),
        error = function(e) {
          islet_log_event("trajectory_data_load_failed")
          NULL
        }
      )

      if (is.null(ad)) {
        traj(list(error = "Trajectory data could not be loaded.", error_detail = NULL))
        return()
      }

      # Extract obs, obsm, uns
      obs  <- tryCatch(ad$obs,  error = function(e) NULL)
      obsm <- tryCatch(ad$obsm, error = function(e) NULL)
      uns  <- tryCatch(ad$uns,  error = function(e) NULL)
      var_names <- tryCatch(trajectory_marker_names(ad), error = function(e) NULL)

      if (is.null(obs)) {
        traj(list(error = "Could not extract obs data from AnnData", error_detail = NULL))
        return()
      }

      # Ensure obs is a data.frame
      if (!inherits(obs, "data.frame")) {
        obs <- tryCatch(as.data.frame(obs, stringsAsFactors = FALSE), error = function(e) NULL)
        if (is.null(obs)) {
          traj(list(error = "Obs coercion failed", error_detail = NULL))
          return()
        }
      }

      # Extract only the identifiers and metadata used by the reviewer view. The pseudotime columns
      # stored in the H5AD are not read: the axis comes from the registered analysis.
      cols <- intersect(
        c("combined_islet_id", "base_islet_id", "donor_status", "Case ID",
          "case_id", "imageid", "age", "gender", "total_cells", "total_cells_core", "qupath_object_id"),
        colnames(obs)
      )
      obs2 <- as.data.frame(obs[, cols, drop = FALSE])

      # Parse combined_islet_id for Case ID and islet_key
      if (!"Case ID" %in% names(obs2)) obs2$`Case ID` <- NA_character_

      if ("imageid" %in% names(obs2)) {
        obs2$`Case ID` <- dplyr::coalesce(obs2$`Case ID`, as.character(obs2$imageid))
      }

      if ("combined_islet_id" %in% names(obs2)) {
        cid <- stringr::str_extract(obs2$combined_islet_id, "^[0-9]{3,4}")
        obs2$`Case ID` <- dplyr::coalesce(obs2$`Case ID`, cid)
        obs2$islet_key <- stringr::str_extract(obs2$combined_islet_id, "(?<=_)(Islet|Cluster|Single)_[0-9]+$")
      }

      # Normalize donor_status
      if ("donor_status" %in% names(obs2)) {
        obs2$donor_status <- stringr::str_trim(obs2$donor_status)
        obs2$donor_status <- dplyr::case_when(
          tolower(obs2$donor_status) %in% c("nd", "non-diabetic", "nondiabetic") ~ "ND",
          tolower(obs2$donor_status) %in% c("aab+", "aab", "autoantibody") ~ "Aab+",
          tolower(obs2$donor_status) %in% c("t1d", "type1", "diabetic") ~ "T1D",
          TRUE ~ obs2$donor_status
        )
      }

      # Filled from the registered analysis in traj_with_pseudotime().
      obs2$pseudotime <- NA_real_

      traj(list(obs = obs2, obsm = obsm, uns = uns, var_names = var_names, adata = ad))
    })

    # ---------- Registered pseudotime ----------
    # The loaded objects with their registered values. Nothing is fitted or ranked here. An object that
    # is not on the registered axis keeps NA and is left out of every plot.
    traj_with_pseudotime <- reactive({
      tr <- traj()
      if (is.null(tr) || !is.null(tr$error)) return(tr)

      obs <- tr$obs
      pt <- tryCatch(traj_pseudotime_column(obs), error = function(e) {
        islet_log_event("trajectory_data_load_failed")
        NULL
      })
      if (is.null(pt)) {
        return(list(error = "The registered pseudotime failed its checks for this data root.",
                    error_detail = NULL))
      }
      obs$pseudotime <- as.numeric(pt)
      registered <- attr(pt, "registered")
      for (column in TRAJ_REGISTERED_COLUMNS) obs[[column]] <- registered[[column]] %||% NA

      list(obs = obs, obsm = tr$obsm, uns = tr$uns, var_names = tr$var_names, adata = tr$adata,
           pseudotime_engine = attr(pt, "engine") %||% "unavailable",
           pseudotime_n = as.integer(attr(pt, "n_islets") %||% 0L),
           registered_n = as.integer(attr(pt, "n_registered") %||% 0L),
           n_donors = as.integer(attr(pt, "n_donors") %||% 0L))
    })

    # The selected y measure in words: the plotted quantity with its denominator or scale.
    selected_measure_label <- reactive({
      mode <- y_mode()
      if (identical(mode, "fraction")) {
        balanced_feature_axis_label(input$traj_fraction_feature %||% "", registered_ready()) %||% "(none)"
      } else if (identical(mode, "ratio")) {
        region <- switch(input$traj_ratio_region %||% "core",
                         core = "intra", peri = "peri (0–20 µm)", "intra + peri (0–20 µm)")
        type <- input$traj_ratio_type %||% "(none)"
        if (phenotype_is_unclassified(type)) type <- "(none)"
        sprintf("%s, log1p(%s cells per intra endocrine cell)", phenotype_text(type), region)
      } else {
        sprintf("%s, mean marker expression of the intra cells (0-1)",
                input$traj_feature %||% "(none)")
      }
    })

    # A short name of the selected y measure, for a plot title, a legend or a colorbar.
    selected_measure_title <- reactive({
      mode <- y_mode()
      regions <- c(intra = "intra", core = "intra", peri = "peri (0–20 µm)",
                   "intra+peri" = "intra + peri (0–20 µm)", both = "intra + peri (0–20 µm)")
      named <- function(class, unit, region) {
        region <- as.character(region %||% NA)[1]
        sprintf("%s (%s%s)", phenotype_text(class), unit,
                if (region %in% names(regions)) paste0(", ", regions[[region]]) else "")
      }
      if (identical(mode, "fraction")) {
        row <- balanced_feature_row(input$traj_fraction_feature %||% "", registered_ready())
        if (is.null(row)) "Selected feature" else named(as.character(row$source_class)[1], "%", row$region)
      } else if (identical(mode, "ratio")) {
        named(input$traj_ratio_type %||% "Selected cell type", "log ratio", input$traj_ratio_region %||% "core")
      } else {
        sprintf("%s (mean expression)", input$traj_feature %||% "Selected feature")
      }
    })

    # The provenance lines of the Trajectory CSV files: the registered method, the scale shown and the
    # selected measure.
    trajectory_provenance <- reactive({
      ready <- registered_ready()
      list(
        method = if (is.null(ready)) "The registered pseudotime is not available for this data root."
                 else balanced_provenance(ready),
        scale = traj_pt_scale_line(pt_scale()),
        measure = paste("Selected measure:", selected_measure_label())
      )
    })

    output$traj_feature_selector <- renderUI({
      # The cell-type fraction selector is part of the page (traj_fraction_feature). This output holds
      # the selector of the two other modes.
      if (identical(y_mode(), "fraction")) return(NULL)
      tr <- traj()
      if (is.null(tr) || !is.null(tr$error)) {
        return(selectInput(ns("traj_feature"), "Select Feature:",
                           choices = c("No features available" = ""), selected = ""))
      }

      # Cell-type ratio mode lists the retained phenotypes, not the 31 markers.
      # Kept in a SEPARATE input id from the marker list so switching Y mode
      # cannot leave a marker name selected against the ratio data (or vice
      # versa) -- the two namespaces do not overlap and a stale value would
      # silently plot nothing.
      if (identical(y_mode(), "ratio")) {
        region <- input$traj_ratio_region %||% "core"
        types <- phenotype_selectable(barlow_ratio_types(macrophage_markers(), region))
        if (!length(types)) {
          return(selectInput(ns("traj_ratio_type"), "Select cell type:",
                             choices = c("Composition features unavailable" = ""),
                             selected = ""))
        }
        prev <- isolate(input$traj_ratio_type)
        sel <- if (!is.null(prev) && prev %in% types) prev
               else if (!is.null(prev) && is_macrophage_label(prev) && any(is_macrophage_label(types)))
                 types[is_macrophage_label(types)][1]
               else if ("Beta cell" %in% types) "Beta cell" else types[1]
        # The macrophage markers (owner, 2026-10-27) sit under the cell type; they set the app-wide setting.
        return(tagList(
          selectInput(ns("traj_ratio_type"), "Select cell type:",
                      choices = phenotype_grouped_choices(types), selected = sel),
          if (root_has_marker_profile_labels())
            macrophage_marker_checkboxes(ns("mac_markers"), isolate(macrophage_markers()))))
      }

      # Get available features from AnnData
      available_features <- NULL
      if (!is.null(tr$var_names)) {
        available_features <- tr$var_names
      } else {
        # Fallback - try to get from the loaded trajectory
        tryCatch({
          adata_path <- resolve_traj_path()
          if (!is.null(adata_path) && file.exists(adata_path)) {
            adata <- islet_read_h5ad_shared(adata_path)
            available_features <- trajectory_marker_names(adata)
          }
        }, error = function(e) NULL)
      }

      if (is.null(available_features) || length(available_features) == 0) {
        return(selectInput(ns("traj_feature"), "Select Feature:",
                           choices = c("No features available" = ""), selected = ""))
      }

      # Organize features into categories
      hormone_markers  <- intersect(c("INS", "GCG", "SST"), available_features)
      immune_markers   <- intersect(c("CD3e", "CD4", "CD8a", "CD68", "CD163", "CD20", "CD45", "HLADR"), available_features)
      vascular_markers <- intersect(c("CD31", "CD34", "SMA", "ColIV"), available_features)
      neural_markers   <- intersect(c("B3TUBB", "GAP43", "PGP9.5"), available_features)
      other_markers    <- setdiff(available_features, c(hormone_markers, immune_markers, vascular_markers, neural_markers))
      # These are MARKERS, not phenotypes, so phenotype_keep() does not apply --
      # the reduced-set rule governs the cell-type selector above, not this one.

      # Build the choices list with categories. Each marker is the mean of the object's intra cells.
      choices <- list()
      if (length(hormone_markers)  > 0) choices[["Hormone Markers"]]  <- setNames(hormone_markers, hormone_markers)
      if (length(immune_markers)   > 0) choices[["Immune Markers"]]   <- setNames(immune_markers, immune_markers)
      if (length(vascular_markers) > 0) choices[["Vascular Markers"]] <- setNames(vascular_markers, vascular_markers)
      if (length(neural_markers)   > 0) choices[["Neural Markers"]]   <- setNames(neural_markers, neural_markers)
      if (length(other_markers)    > 0) choices[["Other Features"]]   <- setNames(other_markers, other_markers)

      # Default selection
      default_feature <- if ("INS" %in% available_features) "INS" else available_features[1]

      selectInput(ns("traj_feature"), "Select Feature:",
                  choices = choices,
                  selected = default_feature)
    })

    # ---------- Validate selected feature ----------
    traj_validate <- reactive({
      mode <- y_mode()
      if (!islet_valid_scalar_choice(mode, c("fraction", "ratio", "marker"),
                                     "trajectory_mode_invalid")) return(NULL)
      # Fraction mode selects a registered feature test by its id.
      if (identical(mode, "fraction")) {
        feature <- input$traj_fraction_feature
        if (is.null(feature) || !nzchar(feature)) return(NULL)
        registered <- unlist(balanced_feature_choices(registered_ready()), use.names = FALSE)
        if (!islet_valid_scalar_choice(feature, registered, "trajectory_feature_invalid")) return(NULL)
        return(list(feature = feature, status = "ready", y_mode = "fraction"))
      }
      # Ratio mode selects a cell type, which is deliberately NOT in var_names --
      # validating it against the marker list would reject every valid choice.
      if (identical(mode, "ratio")) {
        ct <- input$traj_ratio_type
        if (is.null(ct)) return(NULL)
        region <- input$traj_ratio_region %||% "core"
        if (!islet_valid_scalar_choice(region, BARLOW_RATIO_REGIONS,
                                       "trajectory_region_invalid")) return(NULL)
        if (!islet_valid_scalar_choice(ct, barlow_ratio_types(macrophage_markers(), region),
                                       "trajectory_ratio_invalid")) return(NULL)
        return(list(feature = ct, status = "ready", y_mode = "ratio",
                    ratio_region = region))
      }
      selected_feature <- input$traj_feature
      if (is.null(selected_feature)) return(NULL)

      adata_path <- resolve_traj_path()
      if (is.null(adata_path) || !file.exists(adata_path)) return(NULL)

      adata <- tryCatch(islet_read_h5ad_shared(adata_path), error = function(e) NULL)
      if (is.null(adata)) return(NULL)

      var_names <- trajectory_marker_names(adata)
      if (!islet_valid_scalar_choice(selected_feature, var_names,
                                     "trajectory_feature_invalid")) return(NULL)

      list(feature = selected_feature, status = "ready")
    })

    # ---------- Main data pipeline ----------
    traj_data_clean <- reactive({
      ms <- traj_validate()
      if (is.null(ms)) return(NULL)

      selected_feature <- ms$feature
      if (is.null(selected_feature)) return(NULL)

      adata_path <- resolve_traj_path()
      if (is.null(adata_path) || !file.exists(adata_path)) return(NULL)

      tr <- traj_with_pseudotime()
      if (is.null(tr) || !is.null(tr$error)) return(NULL)

      # Use cached adata object instead of re-reading
      adata <- tr$adata
      if (is.null(adata)) {
        adata <- tryCatch(islet_read_h5ad_shared(adata_path), error = function(e) NULL)
        if (is.null(adata)) return(NULL)
      }

      var_names <- trajectory_marker_names(adata)
      mode <- ms$y_mode %||% "marker"
      if (identical(mode, "marker") && !selected_feature %in% var_names) return(NULL)

      obs_df <- tr$obs
      if (is.null(obs_df)) return(NULL)

      fraction <- NULL
      expression_vals <- if (identical(mode, "fraction")) {
        # The fraction the registered feature test describes, joined by object name.
        values <- tryCatch(
          balanced_feature_values(selected_feature, registered_ready(), barlow_features()),
          error = function(e) {
            islet_log_event("trajectory_feature_extract_failed")
            NULL
          })
        if (is.null(values)) rep(NA_real_, nrow(obs_df)) else {
          fraction <- values[match(as.character(obs_df$combined_islet_id), values$islet_id), , drop = FALSE]
          fraction$value
        }
      } else if (identical(mode, "ratio")) {
        # Barlow Fig 2F: log(# cells / # endocrine cells). Joined by islet_id,
        # which is the same key as `combined_islet_id` here.
        rv <- barlow_ratio_values(selected_feature, ms$ratio_region)
        if (is.null(rv)) rep(NA_real_, nrow(obs_df))
        else rv$value[match(as.character(obs_df$combined_islet_id), rv$islet_id)]
      } else {
        # Extract expression values from .X (markers only).
        tryCatch({
          idx <- which(var_names == selected_feature)
          as.numeric(adata$X[, idx])
        }, error = function(e) {
          islet_log_event("trajectory_feature_extract_failed")
          rep(NA_real_, nrow(obs_df))
        })
      }

      # Get donor_status with proper normalization
      donor_clean <- obs_df$donor_status
      if (is.null(donor_clean)) donor_clean <- rep(NA_character_, nrow(obs_df))

      # Extract UMAP coordinates
      umap_coords <- NULL
      if (!is.null(tr$obsm) && "X_umap" %in% names(tr$obsm)) {
        umap_coords <- tr$obsm$X_umap
      }

      # Get donor ID for coloring
      donor_ids <- as.character(obs_df$imageid)

      # Build result data.frame
      islet_keys <- as.character(obs_df$base_islet_id)
      islet_keys <- gsub("^Islet_Islet_", "Islet_", islet_keys)

      registered_column <- function(name, as_type) {
        as_type(obs_df[[name]] %||% rep(NA, nrow(obs_df)))
      }
      result_df <- data.frame(
        case_id = as.character(obs_df$imageid),
        islet_key = islet_keys,
        combined_islet_id = as.character(obs_df$combined_islet_id),
        object_uuid = as.character(obs_df$qupath_object_id %||% rep(NA_character_, nrow(obs_df))),
        # The registered values: the donor-balanced percentile, the score it is taken from, the two
        # half-scores, the donor weight and the object flags.
        percentile = as.numeric(obs_df$pseudotime),
        score = registered_column("score", as.numeric),
        score_endocrine = registered_column("score_endocrine", as.numeric),
        score_immune = registered_column("score_immune", as.numeric),
        donor_weight = registered_column("donor_weight", as.numeric),
        one_cell_shift = registered_column("one_cell_shift", as.numeric),
        few_endocrine_cells = registered_column("few_endocrine_cells", as.logical),
        outside_nd_size_range = registered_column("outside_nd_size_range", as.logical),
        donor_status = donor_clean,
        donor_id = donor_ids,
        value = as.numeric(expression_vals),
        feature_name = selected_feature,
        total_cells = as.integer(obs_df$total_cells),
        # Older H5ADs store the intra cell count in total_cells.
        cells_core = as.integer(obs_df$total_cells_core %||% obs_df$total_cells),
        stringsAsFactors = FALSE
      )
      if (!is.null(fraction)) {
        result_df$numerator <- fraction$numerator
        result_df$denominator <- fraction$denominator
      }

      # Guard: fill missing total_cells with 1, so the point size is defined.
      if (any(is.na(result_df$total_cells))) {
        result_df$total_cells[is.na(result_df$total_cells)] <- 1L
      }

      # Add UMAP coordinates
      if (!is.null(umap_coords) && nrow(umap_coords) == nrow(result_df)) {
        result_df$umap_1 <- as.numeric(umap_coords[, 1])
        result_df$umap_2 <- as.numeric(umap_coords[, 2])
      } else {
        result_df$umap_1 <- NA_real_
        result_df$umap_2 <- NA_real_
      }

      # Merge diameter and Leiden cluster cols from prepared() comp table.
      prep_data <- prepared()
      if (!is.null(prep_data) && !is.null(prep_data$comp)) {
        leiden_cols <- intersect(c("leiden_0.3", "leiden_0.5", "leiden_0.8", "leiden_1.0"),
                                 colnames(prep_data$comp))
        lookup_cols <- c("Case ID", "Donor Status", "islet_key", "islet_diam_um",
                         leiden_cols)
        size_lookup <- prep_data$comp[intersect(lookup_cols, colnames(prep_data$comp))]
        # comp$`Case ID` is integer (data_loading.R:346); match the type so merge succeeds.
        result_df$`Case ID` <- suppressWarnings(as.integer(result_df$case_id))
        result_df$`Donor Status` <- result_df$donor_status

        # Base R merge (faster for this use case)
        merged <- merge(result_df, size_lookup,
                        by = c("Case ID", "Donor Status", "islet_key"),
                        all.x = TRUE, sort = FALSE)

        match_idx <- match(
          paste(result_df$`Case ID`, result_df$`Donor Status`, result_df$islet_key),
          paste(merged$`Case ID`, merged$`Donor Status`, merged$islet_key)
        )

        if ("islet_diam_um" %in% colnames(merged)) {
          result_df$islet_diam_um <- merged$islet_diam_um[match_idx]
        }
        for (lc in leiden_cols) {
          if (lc %in% colnames(merged)) {
            result_df[[lc]] <- as.character(merged[[lc]][match_idx])
          }
        }
      }

      if (!"islet_diam_um" %in% colnames(result_df)) {
        result_df$islet_diam_um <- NA_real_
      }

      # The x value of the scale shown: the registered percentile or the registered score.
      result_df <- apply_pt_scale(result_df, pt_scale())

      # Keep the objects on the registered axis that have the selected measure.
      valid_idx <- which(
        is.finite(result_df$percentile) &
        is.finite(result_df$pt) &
        !is.na(result_df$value) &
        !is.na(result_df$case_id) &
        !is.na(result_df$islet_key)
      )

      if (length(valid_idx) == 0) {
        return(NULL)
      }

      result_df <- result_df[valid_idx, , drop = FALSE]
      result_df$link_key <- trajectory_link_key(result_df$case_id, result_df$islet_key)
      if (anyNA(result_df$link_key) || anyDuplicated(result_df$link_key)) {
        stop("Trajectory islets must have unique subject and islet identities")
      }

      return(result_df)
    })

    # ---------- Status bar ----------
    output$traj_status <- renderUI({
      cur <- traj_path
      if (is.null(cur) || !file.exists(cur)) cur <- resolve_traj_path()
      if (is.null(cur) || !file.exists(cur)) {
        return(tags$div(style = "color:var(--islet-danger-fg);",
          "AnnData not found. Place 'adata_ins_root.h5ad' under data/ or scripts/, or set ADATA_PATH."))
      }
      if (!requireNamespace("anndata", quietly = TRUE)) {
        return(tags$div(style = "color:var(--islet-danger-fg);",
          "R package 'anndata' not installed. Install with BiocManager::install('anndata')."))
      }
      tr <- traj_with_pseudotime()
      if (is.null(tr)) {
        return(tags$div(style = "color:var(--islet-danger-fg);",
          "AnnData object not available or H5AD failed to load."))
      }
      if (!is.null(tr$error)) {
        install_hint <- if (grepl("anndata", tr$error, ignore.case = TRUE)) " Install with: BiocManager::install('anndata')" else ""
        return(tags$div(style = "color:var(--islet-danger-fg);",
          sprintf("Trajectory load error: %s%s", tr$error, install_hint)))
      }
      if (identical(tr$pseudotime_engine, "unavailable")) {
        return(tags$div(style = "color:var(--islet-danger-fg);",
          "The registered pseudotime is not available for this data root."))
      }
      analysis <- tryCatch(workbook_analysis(), error = function(e) NULL)
      whole <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
      eligible <- analysis$ready$n_composition_objects %||% NROW(analysis$object_scores)
      nfit <- tr$pseudotime_n %||% 0L
      donors <- tr$n_donors %||% 0L
      # Registered objects that are not among the loaded objects are counted, never dropped silently.
      absent <- (tr$registered_n %||% nfit) - nfit
      src <- if (!is.null(traj_path) && file.exists(traj_path)) traj_path else cur

      tags$div(style = "color: var(--islet-fg-muted); font-size: 12px; margin-bottom: 10px;",
        title = paste(c(paste("Source:", basename(src)), trajectory_inputs_text(analysis$ready$inputs)),
                      collapse = "\n"),
        sprintf("%s eligible objects | %s on the axis (at least one typed intra β cell) | %s subjects, each 1/%s of the axis",
                whole(eligible), whole(nfit), whole(donors), whole(donors)),
        if (absent > 0) sprintf(" | %s registered objects are not among the loaded objects", whole(absent))
      )
    })

    # ---------- Trajectory scatter plot ----------
    # Built with plot_ly() directly (R/plot_figures.R, Plan A Level 2): the ggplot + ggplotly() path cost most of
    # the step's server time. Optional tie spreading affects only marker positions.
    # The LOESS trends use the measured coordinates and the registered donor weights.
    output$traj_scatter <- renderPlotly({
      df <- traj_data_clean()
      if (is.null(df) || nrow(df) == 0) {
        tr <- traj()
        if (is.null(tr) || (is.null(tr$error) &&
            identical(y_mode(), "ratio") &&
            is.null(input$traj_ratio_type))) {
          return(trajectory_link_plot(plotly_islet_empty("Loading data"), ns))
        }
        fitted <- tryCatch(traj_with_pseudotime(), error = function(e) NULL)
        if (identical(fitted$pseudotime_engine, "unavailable")) {
          return(trajectory_link_plot(plotly_islet_empty(
            "The registered pseudotime is not available for this data root"), ns))
        }
        return(trajectory_link_plot(plotly_islet_empty("No trajectory data available"), ns))
      }

      color_by <- input$traj_color_by %||% "donor_status"
      # A Leiden column absent from df (e.g. the Excel fallback) colors by donor status instead.
      if (startsWith(color_by, "leiden_") && !color_by %in% colnames(df)) color_by <- "donor_status"
      if (color_by == "donor_id") {
        lv <- levels(factor(df$donor_id))
        colours <- if (length(lv) <= 12) {
          setNames(RColorBrewer::brewer.pal(min(12, max(3, length(lv))), "Paired")[seq_along(lv)], lv)
        } else setNames(grDevices::rainbow(length(lv), s = 0.8, v = 0.8), lv)
        colour_label <- "Subject ID"
      } else if (startsWith(color_by, "leiden_")) {
        # Levels in numeric order, so the hover reads 0, 1, 2, ... rather than 0, 1, 10, 11.
        lvl_vals <- unique(stats::na.omit(df[[color_by]]))
        num_vals <- suppressWarnings(as.numeric(lvl_vals))
        lv <- as.character(if (!any(is.na(num_vals))) lvl_vals[order(num_vals)] else sort(lvl_vals))
        colours <- setNames(if (length(lv) <= 12) {
          RColorBrewer::brewer.pal(max(3, min(12, length(lv))), "Set3")[seq_len(length(lv))]
        } else scales::hue_pal()(length(lv)), lv)
        colour_label <- paste("Leiden", sub("^leiden_", "res ", color_by))
      } else {
        color_by <- "donor_status"
        colours <- donor_colors_reactive()
        colour_label <- "Subject Status"
      }

      # Labels: the y-axis names the quantity and its denominator or scale, not just the feature (a fraction, a
      # ratio and a marker mean are different units on the same plot slot).
      spread_ties <- isTRUE(input$traj_spread_ties %||% TRUE)
      y_label <- selected_measure_label()
      if (spread_ties) y_label <- paste0(y_label, "<br>(ties spread for display)")

      # The figure weights its LOESS trends by df$donor_weight, so every donor counts equally, and ends
      # each hover with the object's registered flags.
      fig <- trajectory_scatter_figure(df, list(
        color_by = color_by, colours = colours, colour_label = colour_label,
        spread_ties = spread_ties,
        size_by = input$traj_point_size %||% "uniform", point_size = input$traj_point_size_slider %||% 3.7,
        alpha = 1 - (input$traj_alpha %||% 0.4), trend = input$traj_show_trend %||% "by_donor",
        # 95% CI bands on the LOESS trends (Bodenmiller 2025 Fig 2D/5E convention).
        show_ci = isTRUE(input$traj_trend_ci %||% TRUE), status_cols = donor_colors_reactive(), ink = islet_ink(),
        x_label = traj_pt_axis_title(pt_scale()), x_hover = traj_pt_word(pt_scale()), y_label = y_label,
        # The pseudotime extent is shared with the strip heatmap below (traj_pt_extent()), so the two stay aligned.
        pt_ext = traj_pt_extent(df$pt)))
      trajectory_link_plot(fig, ns)
    })

    # ---------- Registered test of the selected class (under the scatter) ----------
    output$traj_feature_stats <- renderText({
      if (!identical(y_mode(), "fraction")) {
        return("Marker means and cell-type ratios are not tested against the score.")
      }
      balanced_feature_statistics(input$traj_fraction_feature %||% "", registered_ready())
    })

    # Every registered feature test, as registered.
    output$dl_feature_tests_csv <- downloadHandler(
      filename = function() paste0("trajectory_feature_tests_",
                                   format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
      content = function(file) {
        ready <- registered_ready()
        out <- if (is.null(ready)) NULL else balanced_feature_table(ready)
        write_islet_csv(file, out, islet_csv_header(
          "Trajectory: registered tests of cell-type fractions against the score",
          trajectory_provenance()$method,
          if (length(ready$feature_roles$test)) paste("Test:", as.character(ready$feature_roles$test)[1]),
          "feature is the registered id of the row. class is the public label of the cell class. region is where its cells are counted: intra, peri (0–20 µm) or intra + peri (0–20 µm). target is the score the fraction is tested against: an input is tested against the other half-score only. percent_objects_present is the percentage of objects with a defined fraction that hold the class.",
          "Marker means and cell-type ratios are not tested against the score.",
          paste("Rows:", NROW(out), "registered feature tests")
        ))
      }
    )

    # One validated selection route for the scatter, UMAPs and both PAGA panels.
    # PAGA keeps every object of the layout when the selected Y feature is missing.
    linked_cohort_keys <- reactive({
      df <- traj_data_clean()
      keys <- if (is.null(df)) character(0) else df$link_key
      registered <- workbook_analysis()
      if (!is.null(registered)) {
        visible <- prepared()$comp
        cohort <- registered$trajectory_scores
        fitted <- trajectory_link_key(cohort$case_id, cohort$object_key)
        keys <- union(keys, intersect(fitted, trajectory_link_key(visible$`Case ID`, visible$islet_key)))
      }
      if (isTRUE(input$paga_show_layout)) {
        d <- paga_data()
        if (!is.null(d)) keys <- union(keys, trajectory_link_key(d$case_id, sub("^[0-9]+_", "", d$islet_id)))
      }
      keys[!is.na(keys)]
    })
    linked_selection_key <- function() {
      info <- selected_islet()
      if (is.null(info)) return(NULL)
      key <- trajectory_link_key(info$case_id, info$islet_key)
      if (length(key) != 1L || is.na(key)) NULL else key
    }
    send_linked_state <- function() {
      session$sendCustomMessage(ns("linked_state"), list(
        key = linked_selection_key(), active = identical(active_tab(), "Trajectory")))
    }
    observeEvent(input$linked_click, {
      req(identical(active_tab(), "Trajectory"))
      event <- input$linked_click
      key <- event$key
      sources <- ns(c("traj_scatter", "traj_umap_donor", "traj_umap_feature", "paga_layout", "paga_layout_right"))
      if (!is.character(key) || length(key) != 1L || is.na(key) ||
          !is.character(event$source) || length(event$source) != 1L ||
          !(event$source %in% sources) || !(key %in% linked_cohort_keys())) {
        islet_log_validation_failure("trajectory_link_invalid")
        send_linked_state()
        return()
      }
      parts <- strsplit(key, "|", fixed = TRUE)[[1]]
      select_islet_from_key(parts[1], parts[2], prepared, selected_islet)
      send_linked_state()
    }, ignoreInit = TRUE)
    observeEvent(input$linked_ready, { send_linked_state() }, ignoreInit = TRUE)
    observe({
      active <- identical(active_tab(), "Trajectory")
      key <- linked_selection_key()
      if (active && !is.null(key)) {
        df <- traj_data_clean()
        # A transient empty feature selector must not discard a pinned islet.
        # Once a feature is valid, retain any pin still present in a visible
        # layout, including PAGA objects missing that feature.
        if ((!is.null(df) && !(key %in% linked_cohort_keys())) ||
            (is.null(df) && !isTRUE(input$paga_show_layout) && !is.null(traj_validate()))) {
          selected_islet(NULL)
        }
      }
      send_linked_state()
    })
    observeEvent(input$clear_link_selection, {
      selected_islet(NULL)
      send_linked_state()
    })

    # ---------- Segmentation viewer panel ----------
    output$segmentation_viewer_panel <- renderUI({
      # Only render when Trajectory tab is active to avoid duplicate non-namespaced output IDs
      if (active_tab() != "Trajectory") return(NULL)
      info <- selected_islet()
      if (is.null(info)) {
        return(div(style = "min-height: 275px; display: flex; align-items: center; justify-content: center; color: var(--islet-fg-muted);",
                   "No islet selected"))
      }
      segmentation_viewer_panel_ui(info, ns("clear_segmentation"), layout = "stacked",
                                    selected_palette = isolate(phenotype_palette_name()))
    })

    # ---------- Clear segmentation viewer ----------
    observeEvent(input$clear_segmentation, {
      selected_islet(NULL)
    })

    # Note: islet_segmentation_view renderPlot is at root level in app.R
    # (shared between Plot modal and Trajectory embedded panel)

    # ---------- Outlier badge (above scatter) ----------

    # ---------- Outlier table (below scatter) ----------

    # ---------- Legend for trajectory scatter ----------
    output$traj_legend <- renderUI({
      color_by <- input$traj_color_by %||% "donor_status"

      if (color_by == "donor_status") {
        dc <- donor_colors_reactive()
        tagList(
          div(style = "display: flex; align-items: center; margin-bottom: 8px;",
            div(style = sprintf("width: 20px; height: 20px; background-color: %s; border-radius: 3px; margin-right: 8px;", dc[["ND"]])),
            span("ND", style = "font-size: 15px;")
          ),
          div(style = "display: flex; align-items: center; margin-bottom: 8px;",
            div(style = sprintf("width: 20px; height: 20px; background-color: %s; border-radius: 3px; margin-right: 8px;", dc[["Aab+"]])),
            span("Aab+", style = "font-size: 15px;")
          ),
          div(style = "display: flex; align-items: center;",
            div(style = sprintf("width: 20px; height: 20px; background-color: %s; border-radius: 3px; margin-right: 8px;", dc[["T1D"]])),
            span("T1D", style = "font-size: 15px;")
          )
        )
      } else if (color_by == "donor_id") {
        df <- traj_data_clean()
        if (!is.null(df) && nrow(df) > 0) {
          donor_ids <- sort(unique(df$donor_id))
          n_donors <- length(donor_ids)

          # Generate colors matching the plot
          if (n_donors <= 12) {
            colors <- RColorBrewer::brewer.pal(min(12, max(3, n_donors)), "Paired")
          } else {
            colors <- rainbow(n_donors, s = 0.8, v = 0.8)
          }

          # A compact responsive grid uses available width for several short
          # columns instead of making the donor legend one tall card section.
          items <- lapply(seq_along(donor_ids), function(i) {
            div(style = "display: flex; align-items: center; min-width: 0; gap: 5px;",
              div(style = sprintf("flex: 0 0 14px; width: 14px; height: 14px; background-color: %s; border-radius: 3px;", colors[i])),
              span(donor_ids[i], style = "font-size: 13px; white-space: nowrap;")
            )
          })
          div(style = "display: grid; grid-template-columns: repeat(auto-fit, minmax(58px, 1fr)); gap: 5px 8px;", items)
        } else {
          p("No data available", style = "font-size: 12px; color: var(--islet-fg-subtle);")
        }
      } else if (startsWith(color_by, "leiden_")) {
        df <- traj_data_clean()
        if (is.null(df) || !(color_by %in% colnames(df))) {
          return(p("Leiden clusters unavailable (rebuild islet_explorer.h5ad).",
                   style = "font-size: 12px; color: var(--islet-fg-subtle);"))
        }
        lvl_vals <- unique(stats::na.omit(df[[color_by]]))
        num_vals <- suppressWarnings(as.numeric(lvl_vals))
        clust_levels <- if (!any(is.na(num_vals))) lvl_vals[order(num_vals)] else sort(lvl_vals)
        n_clust <- length(clust_levels)
        clust_colors <- if (n_clust <= 12) {
          RColorBrewer::brewer.pal(max(3, min(12, n_clust)), "Set3")[seq_len(n_clust)]
        } else {
          scales::hue_pal()(n_clust)
        }
        mid_point <- ceiling(n_clust / 2)
        col1_idx <- seq_len(mid_point)
        col2_idx <- if (n_clust > mid_point) (mid_point + 1):n_clust else integer(0)
        make_row <- function(i) {
          div(style = "display: flex; align-items: center; margin-bottom: 6px;",
            div(style = sprintf(
              "width: 18px; height: 18px; background-color: %s; border-radius: 3px; margin-right: 6px;",
              clust_colors[i])),
            span(paste("Cluster", clust_levels[i]), style = "font-size: 14px;")
          )
        }
        tagList(
          div(style = "display: flex; gap: 10px;",
            div(style = "flex: 1;", lapply(col1_idx, make_row)),
            if (length(col2_idx) > 0) div(style = "flex: 1;", lapply(col2_idx, make_row))
          )
        )
      }
    })

    registered_umap <- function(key) {
      analysis <- workbook_analysis()
      if (is.null(analysis)) return(NULL)
      visible <- prepared()$comp
      obj <- analysis$trajectory_scores
      obj$link_key <- trajectory_link_key(obj$case_id,obj$object_key)
      obj <- obj[obj$link_key %in% trajectory_link_key(visible$`Case ID`,visible$islet_key),,drop=FALSE]
      display <- c("donor_status"="Disease group","donor"="Subject ID","leiden"="Final Leiden cluster",
        "area_um2"="Intra area (µm²)","frac_alpha"="α-cell fraction","frac_beta"="β-cell fraction",
        "frac_delta"="δ-cell fraction","frac_chga"="CHGA⁺ hormone-negative fraction")
      req(key %in% names(display),nrow(obj)>0L)
      field <- switch(key,donor="case_id",leiden="leiden_cluster",key)
      obj$.colour <- obj[[field]]
      obj$umap_1 <- obj$umap1;obj$umap_2 <- obj$umap2
      label <- unname(display[key])
      obj$workbook_hover <- paste0("Subject ",obj$case_id," (",obj$donor_status,")<br>",obj$object_key,
        "<br>",label,": ",if (is.numeric(obj$.colour)) signif(obj$.colour,4) else htmltools::htmlEscape(obj$.colour),
        "<br>Pseudotime: ",signif(obj$pseudotime_rank,4),"<br>Score: ",signif(obj$pseudotime_raw,4))
      palette <- switch(key,donor_status=donor_colors_reactive(),donor=workbook_donor_palette(unique(obj$case_id)),
        leiden={lv<-leiden_levels(analysis$object_scores$leiden_cluster);setNames(rep_len(LEIDEN_PALETTE,length(lv)),lv)},NULL)
      if (!is.null(palette)) obj$.colour <- factor(as.character(obj$.colour),levels=names(palette))
      ordered <- obj[islet_umap_order(nrow(obj)),,drop=FALSE]
      plot <- ggplot2::ggplot(ordered,ggplot2::aes(x=umap_1,y=umap_2,colour=.colour)) +
        ggplot2::geom_point(size=1.2) + ggplot2::coord_equal() +
        ggplot2::labs(x="UMAP 1",y="UMAP 2",colour=label,title=label) + theme_islet()
      limits <- if (startsWith(key, "frac_")) c(0, 1)
      # Skewed positive measures (intra area) on a log10 scale, as in the screen UMAP (umap_colour_is_skewed()).
      trans <- if (is.null(palette) && is.null(limits) && umap_colour_is_skewed(obj$.colour)) "log10" else "identity"
      plot <- plot + if (is.null(palette)) ggplot2::scale_colour_viridis_c(option="inferno",limits=limits,trans=trans) else ggplot2::scale_colour_manual(values=palette)
      list(data=obj,palette=palette,label=label,plot=plot,limits=limits)
    }
    registered_left <- reactive(registered_umap(input$workbook_umap_left %||% "donor_status"))
    registered_right <- reactive(registered_umap(input$workbook_umap_right %||% "frac_beta"))
    output$traj_umap_coverage <- renderText({
      if (!is.null(workbook_analysis())) return(sprintf("Composition UMAP: %s trajectory-fitted objects with intra β cells in the current selection.", format(nrow(registered_left()$data),big.mark=",")))
      df <- traj_data_clean()
      if (is.null(df)) return("")
      n <- sum(is.finite(df$umap_1) & is.finite(df$umap_2))
      cutoff <- prepared()$composition_embedding$min_core_cells
      trimws(paste(sprintf("Saved UMAP coordinates for %s of %s displayed trajectory objects.",
                           format(n, big.mark = ","), format(nrow(df), big.mark = ",")),
                   composition_eligibility_text(cutoff)))
    })

    # ---------- UMAP: Donor Status ----------
    traj_umap_donor_plot <- reactive({
      if (!is.null(workbook_analysis())) return(registered_left()$plot)
      df <- traj_data_clean()
      if (is.null(df) || nrow(df) == 0) return(NULL)

      if (all(is.na(df$umap_1)) || all(is.na(df$umap_2))) {
        return(ggplot() +
          annotate("text", x = 0.5, y = 0.5, label = "UMAP coordinates not available", size = ISLET_ANNOTATE_SIZE) +
          theme_void())
      }

      df$donor_status <- factor(df$donor_status, levels = c("ND", "Aab+", "T1D"))
      df <- df[islet_umap_order(nrow(df)), , drop = FALSE]  # mixed draw order, as on screen

      ggplot(df, aes(x = umap_1, y = umap_2, color = donor_status)) +
        geom_point(alpha = 0.9, size = 1.0) +
        scale_color_manual(values = donor_colors_reactive()) +
        scale_x_continuous(expand = expansion(mult = 0.02)) +
        scale_y_continuous(expand = expansion(mult = 0.02)) +
        coord_fixed() +
        labs(x = "UMAP 1", y = "UMAP 2", title = "UMAP: Subject Status") +
        guides(color = guide_legend(override.aes = list(size = 3))) +
        theme_islet() +
        theme(axis.text = element_blank(), axis.ticks = element_blank(),
              panel.grid = element_blank(), axis.line = element_blank())
    })
    # The screen UMAPs are drawn by islet_umap_plotly() (one interleaved trace, outlined points) rather than
    # ggplotly(), which split the donor-status colors into traces drawn in turn so T1D covered the others. The
    # ggplot reactives above remain the PNG downloads.
    interactive_umap <- function(g, source, colour, pal = NULL, legend_title,
                                 df = traj_data_clean(), colorbar_ticks = list(), limits = NULL) {
      if (is.null(g) || is.null(df) || !nrow(df)) {
        return(trajectory_link_plot(plotly_islet_empty("No trajectory data available"), ns))
      }
      df <- df[is.finite(df$umap_1) & is.finite(df$umap_2), , drop = FALSE]
      if (!nrow(df)) {
        return(trajectory_link_plot(plotly_islet_empty("UMAP coordinates not available"), ns))
      }
      df$link_hover <- if ("workbook_hover" %in% names(df)) df$workbook_hover else paste0("Subject: ", df$case_id, "<br>Object: ", df$islet_key,
        "<br>Status: ", df$donor_status, "<br>Pseudotime: ", signif(df$percentile, 3),
        "<br>Score: ", signif(df$score, 3),
        "<br>", selected_measure_label(), ": ", signif(df$value, 3))
      df$donor_status <- factor(df$donor_status, levels = c("ND", "Aab+", "T1D"))
      fonts <- plotly_islet_fonts()
      axis <- function(title) list(title = list(text = title, font = fonts$axis_title), zeroline = FALSE,
                                   showgrid = FALSE, showticklabels = FALSE, ticks = "", showline = FALSE)
      p <- islet_umap_plotly(df, "umap_1", "umap_2", colour, pal, "link_hover", key = "link_key",
                             source = ns(source), colorbar_title = legend_title,
                             size = 3.5, colorbar_ticks = colorbar_ticks, limits=limits) %>%  # these plots are smaller than the Spatial UMAPs
        layout(margin = list(l = 40, r = 15, t = 10, b = 40),
               font = fonts$global,
               xaxis = axis("UMAP 1"),
               yaxis = c(axis("UMAP 2"), list(scaleanchor = "x", scaleratio = 1)),
               legend = list(font = fonts$legend_text,
                             title = list(text = legend_title, font = fonts$legend_title))) %>%
        plotly_islet_config(paste0("trajectory_", source))
      trajectory_link_plot(p, ns)
    }
    output$traj_umap_donor <- renderPlotly({
      if (!is.null(workbook_analysis())) {
        v <- registered_left()
        return(interactive_umap(v$plot,"traj_umap_donor",".colour",v$palette,v$label,df=v$data,limits=v$limits))
      }
      interactive_umap(traj_umap_donor_plot(), "traj_umap_donor", "donor_status", donor_colors_reactive(),
                       "Subject status")
    })
    output$dl_umap_donor <- downloadHandler(
      filename = function() islet_png_filename("trajectory_umap_donor"),
      content = function(file) {
        p <- traj_umap_donor_plot(); if (is.null(p)) return()
        islet_ggsave(file, plot = p,
                        width = ISLET_PNG_DIMS$width, height = ISLET_PNG_DIMS$height,
                        dpi = ISLET_PNG_DIMS$dpi, units = ISLET_PNG_DIMS$units)
      }
    )

    # ---------- UMAP: Selected Feature ----------
    output$traj_umap_feature_title <- renderText({
      card_heading_text(paste("UMAP:", selected_measure_label()))
    })
    # The legend or color-bar title of the selected measure.
    feature_colour_title <- function() {
      switch(y_mode(), fraction = "Cell fraction (%)", ratio = "Log cell ratio", "Expression")
    }
    feature_colours <- reactive({
      df <- traj_data_clean()
      if (!is.null(df)) trajectory_umap_colour(df)
    })
    traj_umap_feature_plot <- reactive({
      if (!is.null(workbook_analysis())) return(registered_right()$plot)
      scale <- feature_colours()
      df <- scale$data
      if (is.null(df) || nrow(df) == 0) return(NULL)

      df <- df[islet_umap_order(nrow(df)), , drop = FALSE]
      g <- ggplot(df, aes(x = umap_1, y = umap_2, color = .colour)) +
        geom_point(alpha = 0.9, size = 1.0) +
        scale_x_continuous(expand = expansion(mult = 0.02)) +
        scale_y_continuous(expand = expansion(mult = 0.02)) +
        coord_fixed() +
        labs(x = "UMAP 1", y = "UMAP 2",
             title = paste("UMAP:", selected_measure_label()),
             color = feature_colour_title()) +
        theme_islet() +
        theme(axis.text = element_blank(), axis.ticks = element_blank(),
              panel.grid = element_blank(), axis.line = element_blank())

      if (!is.null(scale$palette)) return(g + scale_color_manual(values = scale$palette))
      g + scale_color_gradientn(colours = substr(viridisLite::inferno(11), 1, 7),
                                limits = scale$limits, breaks = scale$ticks, labels = scale$labels)
    })
    output$traj_umap_feature <- renderPlotly({
      if (!is.null(workbook_analysis())) {
        v <- registered_right()
        return(interactive_umap(v$plot,"traj_umap_feature",".colour",v$palette,v$label,df=v$data,limits=v$limits))
      }
      scale <- feature_colours()
      ticks <- if (length(scale$ticks)) list(tickmode = "array", tickvals = scale$ticks,
                                             ticktext = scale$labels) else list()
      interactive_umap(traj_umap_feature_plot(), "traj_umap_feature", ".colour", scale$palette,
                       legend_title = feature_colour_title(), df = scale$data, colorbar_ticks = ticks)
    })
    output$dl_umap_feature <- downloadHandler(
      filename = function() islet_png_filename("trajectory_umap_feature"),
      content = function(file) {
        p <- traj_umap_feature_plot(); if (is.null(p)) return()
        islet_ggsave(file, plot = p,
                        width = ISLET_PNG_DIMS$width, height = ISLET_PNG_DIMS$height,
                        dpi = ISLET_PNG_DIMS$dpi, units = ISLET_PNG_DIMS$units)
      }
    )

    # ---------- Strips: where each disease status lies on the axis ----------
    # One row per disease status over 25 bins of the scale shown. Fill strength is the share of the
    # status's donor weight in the bin, so every donor counts equally inside its status. Hover gives that
    # share and the object counts.
    output$traj_heatmap <- renderPlotly({
      df <- traj_data_clean()
      if (is.null(df) || nrow(df) == 0) return(NULL)

      donor_cols   <- donor_colors_reactive()
      n_bins       <- 25
      # Bins cover `dom` (the data). The AXIS uses `lim` (dom plus the scatter's jitter margin), so this
      # strip lines up with the scatter above it. Same helper, so the two cannot drift apart.
      hm_ext       <- traj_pt_extent(df$pt)
      hm_dom       <- hm_ext$dom
      hm_lim       <- hm_ext$lim
      brks         <- seq(hm_dom[1], hm_dom[2], length.out = n_bins + 1)
      bin_w        <- diff(brks)[1]

      status_levels <- c("ND", "Aab+", "T1D")
      shares <- balanced_weighted_shares(df$pt, df$donor_status, df$donor_weight, brks, status_levels)
      # Object counts in the bins the shares use.
      bin <- as.integer(cut(df$pt, brks, include.lowest = TRUE))
      counts <- vapply(status_levels, function(s) {
        tabulate(bin[!is.na(bin) & df$donor_status %in% s], nbins = n_bins)
      }, integer(n_bins))
      hm <- data.frame(x = rep(head(brks, -1) + bin_w / 2, times = length(status_levels)),
                       lower = rep(head(brks, -1), times = length(status_levels)),
                       upper = rep(brks[-1], times = length(status_levels)),
                       status = rep(status_levels, each = n_bins),
                       share = as.vector(t(shares)),
                       n = as.vector(counts),
                       status_total = rep(colSums(counts), each = n_bins),
                       stringsAsFactors = FALSE)
      hm$share[!is.finite(hm$share)] <- 0

      blend_to_white <- function(hex, t) {
        rgb_full <- grDevices::col2rgb(hex) / 255
        grDevices::rgb(red   = t * rgb_full[1] + (1 - t) * 1,
                       green = t * rgb_full[2] + (1 - t) * 1,
                       blue  = t * rgb_full[3] + (1 - t) * 1)
      }
      max_share <- ave(hm$share, hm$status, FUN = max)
      hm$intensity <- ifelse(max_share > 0, hm$share / max_share, 0)
      hm$fill <- mapply(function(status, intensity) {
        base <- donor_cols[[status]] %||% "#777777"
        blend_to_white(base, pmax(0, pmin(1, intensity)))
      }, hm$status, hm$intensity, USE.NAMES = FALSE)
      whole <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
      edge <- function(x) trimws(formatC(x, digits = 3, format = "g"))
      hm$hover <- sprintf(
        "%s %s to %s<br>%s: %.1f%% of its subject weight, every subject counting equally<br>%s of %s %s objects",
        traj_pt_word(pt_scale()), edge(hm$lower), edge(hm$upper), hm$status, 100 * hm$share,
        whole(hm$n), whole(hm$status_total), hm$status)
      hm$status <- factor(hm$status, levels = rev(status_levels))

      g <- ggplot(hm, aes(x = x, y = status, fill = fill, text = hover)) +
        geom_tile(width = bin_w * 0.98, height = 0.76, na.rm = TRUE) +
        scale_fill_identity(guide = "none") +
        scale_x_continuous(limits = hm_lim, expand = c(0, 0)) +
        scale_y_discrete(expand = expansion(add = 0.12)) +
        guides(fill = "none") +
        labs(x = NULL, y = NULL) + theme_void() +
        theme(legend.position = "none",
              axis.text.y = element_text(size = 9, color = islet_ink(), margin = margin(r = 5)),
              axis.text.x = element_blank(), axis.ticks = element_blank(),
              plot.margin = margin(2, 20, 2, 20, "pt"))

      ggplotly(g, tooltip = "text") %>%
        layout(
          showlegend = FALSE,
          xaxis = list(fixedrange = TRUE, showticklabels = FALSE,
                       zeroline = FALSE, range = hm_lim),
          yaxis = list(fixedrange = TRUE, zeroline = FALSE)
        ) %>%
        config(displayModeBar = FALSE)
    })

    # ---------- Multi-Feature Heatmap ----------

    # Marker selector UI
    output$multi_heatmap_marker_selector <- renderUI({
      tr <- traj()
      if (is.null(tr) || !is.null(tr$error) || is.null(tr$var_names)) return(NULL)
      checkboxGroupInput(ns("multi_heatmap_markers"), "Select markers:",
                         choices = tr$var_names,
                         selected = intersect(tr$var_names,
                           c("INS", "GCG", "SST", "CHGA", "CD45", "CD31", "panCK", "B3TUBB")),
                         inline = TRUE)
    })

    # The selected marker means of the objects on the registered axis, with the x value of the scale
    # shown and the donor weight.
    traj_multi_feature_data <- reactive({
      markers <- input$multi_heatmap_markers
      if (is.null(markers) || length(markers) == 0) return(NULL)
      tr <- traj_with_pseudotime()
      if (is.null(tr) || !is.null(tr$error) || is.null(tr$adata)) return(NULL)
      valid <- intersect(markers, tr$var_names)
      if (length(valid) == 0) return(NULL)
      idx <- match(valid, tr$var_names)
      expr <- tryCatch(as.matrix(tr$adata$X[, idx, drop = FALSE]), error = function(e) NULL)
      if (is.null(expr)) return(NULL)
      colnames(expr) <- valid
      registered <- function(name) as.numeric(tr$obs[[name]] %||% rep(NA_real_, nrow(tr$obs)))
      result <- apply_pt_scale(data.frame(percentile = registered("pseudotime"), score = registered("score"),
                                          donor_weight = registered("donor_weight")), pt_scale())
      result <- cbind(result[, c("pt", "donor_weight")], as.data.frame(expr))
      result <- result[is.finite(result$pt) & is.finite(result$donor_weight), , drop = FALSE]
      if (nrow(result) == 0) return(NULL)

      list(data = result, markers = valid)
    })

    # The z-scored bin x marker matrix behind the multi-feature heatmap.
    # Extracted from the plot reactive so `dl_multi_heatmap_csv` exports the
    # exact numbers rendered (same binning, same clamp) instead of recomputing.
    traj_multi_heatmap_matrix <- reactive({
      mfd <- traj_multi_feature_data()
      if (is.null(mfd)) return(NULL)

      df <- mfd$data
      markers <- mfd$markers
      nb <- input$multi_heatmap_nbins %||% 20

      # Equal-width bins over the range of the scale shown.
      pt_range <- range(df$pt)
      if (diff(pt_range) <= 0) return(NULL)
      brks <- seq(pt_range[1], pt_range[2], length.out = nb + 1)
      mids <- head(brks, -1) + diff(brks)[1] / 2
      bin <- as.integer(cut(df$pt, brks, include.lowest = TRUE))

      hm_rows <- list()
      for (mk in markers) {
        # Donor-weighted bin means, so every donor counts equally.
        bin_means <- balanced_weighted_bin_means(df$pt, df[[mk]], df$donor_weight, brks)
        bin_counts <- tabulate(bin[!is.na(bin) & is.finite(df[[mk]])], nbins = nb)
        # Z-score across bins
        valid_means <- bin_means[is.finite(bin_means)]
        if (length(valid_means) < 2) next
        mu <- mean(valid_means)
        sd_val <- sd(valid_means)
        if (!is.finite(sd_val) || sd_val == 0) sd_val <- 1
        z <- (bin_means - mu) / sd_val
        z <- pmax(-2.5, pmin(2.5, z))  # clamp

        hm_rows[[length(hm_rows) + 1]] <- data.frame(
          marker = mk, x = mids, z = z, bin_mean = bin_means, n_islets = bin_counts,
          stringsAsFactors = FALSE)
      }

      if (length(hm_rows) == 0) return(NULL)
      hm <- do.call(rbind, hm_rows)

      # Order markers: hormones first, then immune, then others
      hormone_order <- intersect(c("INS", "GCG", "SST"), markers)
      immune_order <- intersect(c("CD3e", "CD4", "CD8a", "CD20", "CD45", "CD68", "CD163", "HLADR"), markers)
      other_order <- setdiff(markers, c(hormone_order, immune_order))
      marker_order <- c(hormone_order, immune_order, other_order)
      hm$marker <- factor(hm$marker, levels = rev(marker_order))

      list(hm = hm, marker_order = marker_order, pt_range = pt_range, n_bins = nb)
    })

    # Multi-row heatmap renderPlot
    traj_multi_heatmap_plot <- reactive({
      mm <- traj_multi_heatmap_matrix()
      if (is.null(mm)) return(NULL)
      hm <- mm$hm; pt_range <- mm$pt_range

      ggplot(hm, aes(x = x, y = marker, fill = z)) +
        # Missing marker/bin combinations are intentionally blank. ggplot's
        # default warning reports each blank as a dropped row on every render.
        geom_tile(na.rm = TRUE) +
        scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b",
                             midpoint = 0, limits = c(-2.5, 2.5),
                             name = "Z-score", na.value = "#f7f7f7",
                             oob = scales::squish) +
        scale_x_continuous(limits = c(pt_range[1], pt_range[2]), expand = c(0, 0)) +
        labs(x = traj_pt_axis_title(pt_scale()), y = "", title = "Multi-Feature Expression Along Pseudotime") +
        theme_islet() +
        theme(
          panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5),
          axis.text.y = element_text(size = ISLET_FONT_SIZES$dense_min)
        )
    })
    output$traj_multi_heatmap <- renderPlot({ traj_multi_heatmap_plot() }, bg = "transparent",
      height = function() {
        n <- length(input$multi_heatmap_markers %||% character(0))
        # 44 px per marker row gives the row labels vertical room.
        max(260, 70 + n * 44)
      })
    output$dl_multi_heatmap <- downloadHandler(
      filename = function() islet_png_filename("trajectory_multi_heatmap"),
      content = function(file) {
        p <- traj_multi_heatmap_plot(); if (is.null(p)) return()
        n <- length(input$multi_heatmap_markers %||% character(0))
        h <- max(6, 1 + n * 0.4)
        islet_ggsave(file, plot = p,
                        width = ISLET_HEATMAP_PNG_DIMS$width, height = h,
                        dpi = ISLET_HEATMAP_PNG_DIMS$dpi, units = ISLET_HEATMAP_PNG_DIMS$units)
      }
    )

    # The heatmap's underlying matrix. `z` is the plotted (clamped) value;
    # `bin_mean` is the donor-weighted bin mean it was standardized from, so the
    # z-scoring is reproducible from the file.
    output$dl_multi_heatmap_csv <- downloadHandler(
      filename = function() paste0("trajectory_multi_heatmap_",
                                   format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
      content = function(file) {
        mm <- tryCatch(traj_multi_heatmap_matrix(), error = function(e) NULL)
        out <- NULL
        if (!is.null(mm) && !is.null(mm$hm)) {
          out <- data.frame(
            marker           = as.character(mm$hm$marker),
            pseudotime_mid   = mm$hm$x,
            bin_mean         = mm$hm$bin_mean,
            z_clamped        = mm$hm$z,
            n_islets_in_bin  = mm$hm$n_islets,
            stringsAsFactors = FALSE)
          out <- out[order(match(out$marker, mm$marker_order), out$pseudotime_mid), , drop = FALSE]
        }
        pr <- trajectory_provenance()
        write_islet_csv(file, out, islet_csv_header(
          "Trajectory: multi-feature expression along pseudotime",
          pr$method,
          pr$scale,
          paste("Markers:", paste(mm$marker_order %||% "(none)", collapse = ", ")),
          paste("Pseudotime bins:", if (is.null(mm)) NA else mm$n_bins,
                "equal-width bins over the range of the scale shown. pseudotime_mid is the bin centre on that scale."),
          "bin_mean is the subject-weighted mean of the objects' marker means in the bin, sum(donor_weight * value) / sum(donor_weight), so every subject counts equally. n_islets_in_bin is the number of objects in the bin.",
          "z_clamped = (bin_mean - mean of that marker's bin means) / sd, clamped to [-2.5, 2.5]. Z-scoring is ACROSS BINS within a marker, not across islets."
        ))
      }
    )

    # The objects of the two UMAP panels with their registered values and the selected measure.
    output$dl_umap_csv <- downloadHandler(
      filename = function() paste0("trajectory_umap_",
                                   format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
      content = function(file) {
        td <- tryCatch(traj_data_clean(), error = function(e) NULL)
        out <- trajectory_umap_export(td, donor_metadata())
        if (!is.null(workbook_analysis())) {
          drawn <- tryCatch(registered_left()$data, error = function(e) NULL)
          out <- trajectory_registered_umap_export(drawn, out, donor_metadata())
          if (!is.null(out)) {
            out$upper_umap_color <- input$workbook_umap_left %||% "donor_status"
            out$lower_umap_color <- input$workbook_umap_right %||% "frac_beta"
          }
        }
        pr <- trajectory_provenance()
        write_islet_csv(file, trajectory_export_names(out), islet_csv_header(
          "Trajectory: UMAP coordinates and object values",
          "Each row is an object on the registered axis. The pseudotime and score columns hold the registered values, whatever scale is shown.",
          trajectory_column_definitions(registered_ready()),
          "feature_value is the selected measure. feature_numerator and feature_denominator are its cell counts in cell-type fraction mode. Blank UMAP coordinates indicate no saved position.",
          pr$method,
          pr$scale,
          pr$measure,
          paste("Rows:", if (is.null(out)) 0 else nrow(out), "objects")
        ))
      }
    )


    # =====================================================================
    # Display graph of the two half-scores (PAGA-initialised force-directed layout)
    # =====================================================================
    # The registered layout as drawn: fa_1 / fa_2 are the display positions, base_fa_1 / base_fa_2 the
    # registered ones. Nothing is fitted here.
    paga_data <- reactive({
      req(isTRUE(input$paga_show_layout))
      tryCatch(paga_result(), error = function(e) {
        islet_log_event("trajectory_data_load_failed")
        NULL
      })
    })

    paga_annotated <- reactive({
      d <- paga_data()
      if (!is.null(d)) trajectory_join_donor_metadata(d, donor_metadata())
    })

    observe({
      # No demographic or clinical colourings (owner, 2026-12-09: "All clinical options need to be removed").
      choices <- list("Trajectory" = PAGA_COLOR_CHOICES)
      for (id in c("paga_color_by", "paga_color_right")) {
        current <- isolate(input[[id]])
        default <- if (id == "paga_color_by") "pseudotime" else "donor_status"
        updateSelectInput(session, id, choices = choices,
                          selected = if (!is.null(current) && current %in% unlist(choices)) current else default)
      }
    })

    paga_unavailable <- "The registered layout is not available for this data root"

    output$paga_note <- renderUI({
      req(isTRUE(input$paga_show_layout))
      d <- paga_data()
      if (is.null(d)) {
        return(div(style = "font-size: 11px; color: var(--islet-fg-subtle); padding-top: 6px;",
          paste0(paga_unavailable, ".")))
      }
      graph <- registered_ready()$display_graph
      div(style = paste0("padding: 7px 9px; border-radius: 4px; font-size: 11px;",
                         " line-height: 1.45; color: var(--islet-info-fg); background: var(--islet-info-bg);",
                         " border-left: 3px solid #4477AA;"),
        sprintf("%s objects in %s Leiden clusters (resolution %s). ",
                format(nrow(d), big.mark = ","), attr(d, "n_clusters") %||% graph$n_clusters %||% "NA",
                format(as.numeric(graph$leiden_resolution %||% 1))),
        sprintf("The layout is drawn from the two half-scores: a %s-nearest-neighbour graph, %s layout. ",
                graph$neighbours %||% 15,
                if (identical(attr(d, "layout_key") %||% graph$layout_key, "X_draw_graph_fa"))
                  "PAGA-initialised ForceAtlas2" else "PAGA-initialised force-directed"),
        "It does not order the objects and is not evidence for the score.")
    })

    paga_figure <- function(colour_by, output_id) {
      d <- paga_annotated()
      if (is.null(d) || !nrow(d)) return(plotly_islet_empty(paga_unavailable))
      feature_data <- if (identical(colour_by, "feature"))
        tryCatch(traj_data_clean(), error = function(e) NULL) else NULL
      # The guide of the selected feature carries its public name.
      if (!is.null(feature_data)) feature_data$feature_name <- selected_measure_title()
      display <- paga_display_data(d, colour_by, feature_data)
      d <- display$data
      if (identical(display$colour_by, "feature") && !any(is.finite(d$.colour)))
        return(plotly_islet_empty("No values for the selected feature among the objects of the layout"))
      numeric_colour <- is.numeric(d$.colour)
      pal <- if (numeric_colour) NULL else if (identical(display$colour_by, "donor_status"))
        donor_colors_reactive() else if (identical(display$colour_by, "case_id")) workbook_donor_palette(unique(d$.colour)) else {
          groups <- sort(unique(d$.colour))
          stats::setNames(scales::hue_pal()(length(groups)), groups)
        }
      # The shared UMAP renderer gives both panels the same interleaved draw
      # order and stable point keys. Only the color vector differs.
      missing_colour <- if (numeric_colour && display$colour_by %in% TRAJ_DONOR_FIELDS)
        !is.finite(d$.colour) else rep(FALSE, nrow(d))
      point_size <- plotly_point_px(input$paga_point_size %||% 1.0)
      p <- islet_umap_plotly(d[!missing_colour, , drop = FALSE], "fa_1", "fa_2", ".colour",
                            pal, ".hover", key = ".key", source = ns(output_id),
                            colorbar_title = display$title, size = point_size)
      if (any(missing_colour)) {
        # Keep every object selectable while reserving the gradient for measured values.
        m <- d[missing_colour, , drop = FALSE]
        p$x$data <- c(list(list(type = "scatter", mode = "markers", x = signif(m$fa_1, 5),
                               y = signif(m$fa_2, 5), key = m$.key, text = m$.hover, hoverinfo = "text",
                               showlegend = FALSE, marker = list(color = "#9d9d9d", size = point_size))),
                      p$x$data)
      }
      if (numeric_colour) {
        p <- plotly::plotly_build(p)
        p$x$data <- lapply(p$x$data, function(tr) {
          if (!is.null(tr$marker$colorbar))
            tr$marker$colorbar <- utils::modifyList(tr$marker$colorbar, list(
              orientation = "h", x = 0.5, xanchor = "center", y = -0.3, yanchor = "bottom",
              len = 0.8, thickness = 14, title = list(side = "top"),
              tickfont = list(size = ISLET_FONT_SIZES$dense_min)))
          tr
        })
      }
      fonts <- plotly_islet_fonts()
      xr <- grDevices::extendrange(d$fa_1, f = 0.025)
      yr <- grDevices::extendrange(d$fa_2, f = 0.025)
      p <- p %>% layout(
        uirevision = "paga-registered-layout",
        font = fonts$global,
        title = list(text = display$title, font = fonts$title),
        margin = list(l = 38, r = 38, t = 40, b = 110, autoexpand = FALSE),
        xaxis = list(range = xr, title = list(text = "Layout Dimension 1", font = fonts$axis_title), domain = c(0, 1),
                     zeroline = FALSE, showgrid = FALSE, showticklabels = FALSE, ticks = "",
                     showline = FALSE, constrain = "domain"),
        yaxis = list(range = yr, title = list(text = "Layout Dimension 2", font = fonts$axis_title),
                     zeroline = FALSE, showgrid = FALSE, showticklabels = FALSE, ticks = "",
                     showline = FALSE, scaleanchor = "x", scaleratio = 1, constrain = "domain"),
        legend = list(title = list(text = display$title, font = fonts$legend_title, side = "top"),
                      orientation = "h", font = fonts$legend_text,
                      x = 0.5, xanchor = "center", y = -0.3, yanchor = "bottom",
                      itemsizing = "constant", tracegroupgap = 2)
      ) %>% plotly_islet_config(paste0("trajectory_", output_id))
      p <- trajectory_link_plot(p, ns)
      paired_plotly_guides(p, c(ns("paga_layout"), ns("paga_layout_right")))
    }
    output$paga_layout <- renderPlotly({
      paga_figure(input$paga_color_by %||% "pseudotime", "paga_layout")
    })
    output$paga_layout_right <- renderPlotly({
      paga_figure(input$paga_color_right %||% "donor_status", "paga_layout_right")
    })

    output$dl_paga_csv <- downloadHandler(
      filename = function() sprintf("paga_layout_%s.csv", format(Sys.time(), "%Y%m%d_%H%M%S")),
      content = function(file) {
        d <- paga_annotated()
        out <- paga_export(d)
        graph <- registered_ready()$display_graph
        write_islet_csv(file, trajectory_export_names(out), islet_csv_header(
          "Trajectory: display graph of the two half-scores (PAGA force-directed layout)",
          "Each row is an object on the registered axis.",
          trajectory_column_definitions(registered_ready()),
          trajectory_provenance()$method,
          sprintf("Display graph: %s nearest neighbours (%s) on the two half-scores | Leiden resolution %s, %s clusters | layout %s",
                  graph$neighbours %||% 15, graph$metric %||% "euclidean",
                  format(as.numeric(graph$leiden_resolution %||% 1)),
                  attr(d, "n_clusters") %||% graph$n_clusters %||% "NA",
                  attr(d, "layout_key") %||% graph$layout_key %||% "(n/a)"),
          "The layout draws the two half-scores in two dimensions. It does not order the objects and is not evidence for the score.",
          # deploy/browser/check-paired-paga.mjs reads this line as written, dash included.
          paste("Color by — left:", input$paga_color_by %||% "pseudotime",
                "| right:", input$paga_color_right %||% "donor_status"),
          "fa_1 / fa_2 are the positions as drawn in both panels. base_fa_1 / base_fa_2 are the registered positions. Nearby marks are moved apart by up to 2% of the longer axis span for display.",
          "The positions are layout coordinates without units. Only relative position is meaningful.",
          paste("Rows:", NROW(out), "objects")
        ))
      }
    )

  })
}
