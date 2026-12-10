# Export what the app's own Trajectory server computes, for comparison in notebooks 10-13.
#
#   Rscript export_trajectory.R <app shiny_app dir> <data root> <out dir>
#
# Sources the app's R/ files and runs trajectory_server under shiny::testServer: the same
# reactives the PubApp evaluates. Writes CSV files only; changes nothing in the app or data.
args <- commandArgs(trailingOnly = TRUE)
app <- normalizePath(args[1]); data_root <- normalizePath(args[2]); out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out)
Sys.setenv(ISLET_RUNTIME_MODE = "production", ISLET_DATA_SCHEMA = "5", ISLET_VERIFY_RELEASE_HASHES = "none",
           ISLET_DATA_ROOT = data_root, ISLET_WARM_TRAJECTORY = "0",
           ISLET_DUCKDB_TEMP_DIR = file.path(tempdir(), "duck"))
setwd(app)
suppressPackageStartupMessages({library(shiny); library(plotly); library(ggplot2); library(dplyr)})
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) {
  r <- try(sys.source(f, envir = globalenv()), silent = TRUE)
  if (inherits(r, "try-error")) message("SOURCE FAIL ", f)
}
w <- function(df, name) utils::write.csv(df, file.path(out, name), row.names = FALSE)
pd <- load_shared_prepared_data()
all_markers <- NULL

testServer(trajectory_server, args = list(prepared = reactive(pd), selected_islet = reactiveVal(NULL),
  forced_image = reactiveVal(NULL), active_tab = reactive("Trajectory"),
  macrophage_markers = reactiveVal("LGALS3")), {   # app.R: macrophage_markers <- reactiveVal("LGALS3")
  # The app's defaults (owner, 2026-12-09): Y axis = cell-type ratio (Beta cell, intra), trends by subject
  # status with the 95% CI band on. There is no cell-type fraction Y axis.
  session$setInputs(traj_y_mode = "ratio", traj_ratio_region = "core", traj_ratio_type = "Beta cell",
                    pt_scale = "percentile", traj_show_trend = "by_donor", traj_trend_ci = TRUE)
  ready <- workbook_analysis()$ready
  keep <- c("combined_islet_id", "case_id", "islet_key", "donor_status", "pt", "value", "numerator",
            "denominator", "total_cells", "islet_diam_um", "donor_weight", "leiden_0.3", "leiden_0.5",
            "leiden_0.8", "leiden_1.0")
  grab <- function(tag) {
    d <- tryCatch(traj_data_clean(), error = function(e) NULL)
    if (is.null(d) || !nrow(d)) { message("no rows for ", tag); return(NULL) }
    d <- as.data.frame(d)
    d <- d[, intersect(keep, names(d)), drop = FALSE]; d$feature <- tag; d
  }
  # A requested "fraction" Y axis (no longer offered) and the mode the server uses for it
  session$setInputs(traj_y_mode = "fraction")
  w(data.frame(requested = "fraction", used = y_mode()), "traj_y_mode_fallback.csv")
  session$setInputs(traj_y_mode = "ratio")
  # ratio mode, every region and type
  rat <- list()
  for (reg in c("core", "peri", "both")) for (ty in phenotype_selectable(barlow_ratio_types("LGALS3", reg))) {
    session$setInputs(traj_ratio_region = reg, traj_ratio_type = ty)
    rat[[paste(reg, ty)]] <- grab(paste0(reg, "|", ty))
  }
  w(do.call(rbind, rat), "traj_ratio_values.csv")
  # LOESS trends of the default Y (Beta cell ratio, intra), overall and per status, with the 95% band
  session$setInputs(traj_ratio_region = "core", traj_ratio_type = "Beta cell")
  d <- as.data.frame(traj_data_clean())
  tr <- list(overall = plot_loess_curve(d$pt, d$value, d$donor_weight, se = TRUE))
  for (s in c("ND", "Aab+", "T1D")) { m <- d$donor_status == s
    tr[[s]] <- plot_loess_curve(d$pt[m], d$value[m], d$donor_weight[m], se = TRUE) }
  w(do.call(rbind, lapply(names(tr), function(k) cbind(group = k, tr[[k]]))), "traj_loess_default.csv")
  # score scale
  session$setInputs(pt_scale = "score"); w(grab("core|Beta cell"), "traj_score_scale.csv")
  session$setInputs(pt_scale = "percentile")
  # marker mode, every marker
  session$setInputs(traj_y_mode = "marker")
  all_markers <<- traj()$var_names
  mk <- do.call(rbind, lapply(all_markers, function(m) { session$setInputs(traj_feature = m); grab(m) }))
  w(mk, "traj_marker_values.csv")
  # multi-feature heatmap: all markers, 20 bins (default) and 10 bins
  for (nb in c(20, 10)) {
    session$setInputs(multi_heatmap_markers = all_markers, multi_heatmap_nbins = nb)
    mm <- traj_multi_heatmap_matrix(); w(as.data.frame(mm$hm), sprintf("traj_multi_heatmap_%dbins.csv", nb))
  }
  session$setInputs(traj_y_mode = "ratio", traj_ratio_region = "core", traj_ratio_type = "Beta cell")
  # registered UMAP rows
  w(as.data.frame(registered_left()$data), "traj_umap_rows.csv")
  # PAGA display positions and the colourings the two PAGA panels offer
  session$setInputs(paga_show_layout = TRUE)
  w(as.data.frame(paga_data()), "traj_paga_positions.csv")
  w(data.frame(label = names(PAGA_COLOR_CHOICES), value = unname(PAGA_COLOR_CHOICES)), "traj_paga_color_choices.csv")
  writeLines(c(as.character(output$traj_status$html %||% output$traj_status), output$traj_umap_coverage),
             file.path(out, "traj_texts.txt"))
})
cat("trajectory export written to", out, "\n")
