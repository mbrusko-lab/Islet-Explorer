# Export the tables behind the Plot cards' added plot types for the default measure (intra Beta %), for
# notebook 21.
#
#   Rscript export_plot_types.R <app shiny_app dir> <data root> <out dir>
#
# Same session set-up as export_plot.R. Inside plot_server it takes the left card's kept rows (what every added
# plot type draws) and runs the app's own table and statistic helpers on them. Writes CSV only.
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
pd0 <- load_shared_prepared_data()
pd <- collapse_prepared_macrophages(filter_prepared_by_object_class(pd0, unname(OBJECT_CLASSES)), "LGALS3")
age <- range(pd$comp$age, na.rm = TRUE)

testServer(plot_server, args = list(prepared = reactive(pd), selected_islet = reactiveVal(NULL),
  active_tab = reactive("Plot"), prepared_all = reactive(pd0), macrophage_markers = reactiveVal("LGALS3")), {
  session$setInputs(mode = "Cell Populations", which = "prop_Beta cell", metric = "Percentage",
                    groups = c("ND", "Aab+", "T1D"), age_range = c(floor(age[1]), ceiling(age[2])),
                    gender_filter = sort(unique(pd$comp$gender)), binwidth = PLOT_AREA_BIN_DEFAULT, stat = "mean_se",
                    left_type = "donor_medians", right_type = "status", composition_region = "core",
                    axis_range = "bulk")
  session$flushReact()
  kept <- as.data.frame(card_kept_rows(card_rows("left")))
  cl <- clinical_choices()
  if (is.null(kept$islet_area_um2)) kept$islet_area_um2 <- object_area_um2(kept$islet_diam_um)
  base <- data.frame(case_id = kept$`Case ID`, islet_key = kept$islet_key, donor_status = kept$donor_status,
                     islet_diam_um = kept$islet_diam_um, islet_area_um2 = kept$islet_area_um2, value = kept$value)
  for (k in unname(cl)) base[[paste0("clin_", k)]] <- plot_clinical_values(kept, k)
  w(base, "types_kept_rows.csv")
  w(data.frame(label = names(cl), column = unname(cl)), "types_clinical_choices.csv")

  med <- donor_median_table(kept)
  kw <- stats::kruskal.test(med$median, factor(med$donor_status))$p.value
  w(transform(med, kruskal_p = kw), "types_donor_medians.csv")
  w(ecdf_table(kept), "types_ecdf.csv")
  curves <- donor_density_curves(kept)
  w(do.call(rbind, lapply(curves, function(d) if (!is.null(d$curve))
    data.frame(case_id = d$case_id, donor_status = d$donor_status, x = d$curve$x, y = d$curve$y))),
    "types_donor_curves.csv")

  # Against a donor clinical value: Spearman over donor medians, every clinical choice
  cres <- do.call(rbind, lapply(unname(cl), function(k) {
    r2 <- kept; r2$clinical <- plot_clinical_values(kept, k)
    m <- donor_median_table(r2, extra = "clinical")
    missing <- sum(!is.finite(m$clinical)); m <- m[is.finite(m$clinical), , drop = FALSE]
    s <- plot_spearman(m$clinical, m$median)
    data.frame(column = k, n_donors = nrow(m), missing = missing,
               rho = if (is.null(s)) NA else s$rho, p = if (is.null(s)) NA else s$p)
  }))
  w(cres, "types_clinical_spearman.csv")

  # Against another measure: the default x (first choice) and three proportions
  xs <- unlist(unname(x_measure_choices()))
  pick <- unique(c(xs[1], intersect(c("prop_Alpha cell", "peri_prop_Acinar_cell", "combined_prop_Alpha_cell"), xs)))
  xres <- list(); xval <- list()
  for (xc in pick) {
    x <- plot_x_values(kept, pd$comp, xc, pd$combined_pairs)
    r2 <- kept; r2$x <- x; r2 <- r2[is.finite(r2$x) & is.finite(r2$value), , drop = FALSE]
    m <- donor_median_table(transform(r2, value = x)); my <- donor_median_table(r2)
    m$y <- my$median[match(m$case_id, my$case_id)]
    so <- plot_spearman(r2$x, r2$value); sd <- plot_spearman(m$median, m$y)
    xres[[xc]] <- data.frame(x_col = xc, n_objects = so$n, rho_objects = so$rho, p_objects = so$p,
                             n_donors = sd$n, rho_donors = sd$rho, p_donors = sd$p)
    xval[[xc]] <- data.frame(x_col = xc, case_id = kept$`Case ID`, islet_key = kept$islet_key, x = x)
  }
  w(do.call(rbind, xres), "types_xy_spearman.csv")
  w(do.call(rbind, xval), "types_xy_values.csv")

  # Density against area: the grid and HDR thresholds plot_density_figure uses (linear axes, Axis range
  # "Fit 99% of objects"), on the object area in µm² (owner, 2026-12-09)
  rows <- kept[is.finite(kept$value) & is.finite(kept$islet_area_um2), , drop = FALSE]
  x_up <- plot_axis_upper(rows$islet_area_um2); y_up <- plot_axis_upper(rows$value)
  xl <- c(min(rows$islet_area_um2), if (is.null(x_up)) max(rows$islet_area_um2) else x_up)
  yl <- c(min(rows$value), if (is.null(y_up)) max(rows$value) else y_up)
  gx <- seq(xl[1], xl[2], length.out = 120); gy <- seq(yl[1], yl[2], length.out = 120)
  th <- list(); zz <- list()
  for (s in intersect(PLOT_STATUS_LEVELS, rows$donor_status)) {
    k <- rows$donor_status == s
    est <- plot_kde2d_hdr(rows$islet_area_um2[k], rows$value[k], gx, gy)
    th[[s]] <- data.frame(donor_status = s, n = sum(k), level = PLOT_DENSITY_LEVELS, threshold = est$thresholds,
                          bw_x = plot_kde_bandwidth(rows$islet_area_um2[k]), bw_y = plot_kde_bandwidth(rows$value[k]))
    zz[[s]] <- data.frame(donor_status = s, gx = rep(gx, times = length(gy)), gy = rep(gy, each = length(gx)),
                          z = as.vector(est$z))
  }
  w(do.call(rbind, th), "types_density_thresholds.csv")
  w(do.call(rbind, zz), "types_density_grid.csv")
  w(data.frame(x_lo = xl[1], x_hi = xl[2], y_lo = yl[1], y_hi = yl[2]), "types_density_limits.csv")
  # Axis-range fits of the main measure
  w(data.frame(value_upper = if (is.null(y_up)) NA else y_up, area_upper = if (is.null(x_up)) NA else x_up,
               n_value_beyond = sum(rows$value > (if (is.null(y_up)) Inf else y_up * 1.02))),
    "types_axis_upper.csv")
})
cat("plot types export written to", out, "\n")
# The workbook donor endpoints and contrasts as the app serves them (unclassified % recomputed from the cell table)
wb <- workbook_analysis()
w(as.data.frame(wb$endpoints), "types_workbook_endpoints.csv")
w(as.data.frame(wb$contrasts), "types_workbook_contrasts.csv")
cat("workbook tables written\n")
# The app's label rules, for the label sets a notebook needs: which cell labels count as unclassified, and how the
# composition card maps paired labels to its leaves.
con <- islet_duckdb_connection()
labs <- DBI::dbGetQuery(con, paste("SELECT DISTINCT phenotype FROM",
  islet_parquet_relation(data_path("spatial/cell_distance.parquet"), con)))$phenotype
w(data.frame(phenotype = labs, unclassified = phenotype_is_unclassified(labs), collapsed = unclassified_collapse(labs),
             profile = macrophage_profile(labs)), "types_label_rules.csv")
leaves <- phenotype_partition_labels(pd$combined_pairs$label)
w(data.frame(label = pd$combined_pairs$label, core_col = pd$combined_pairs$core_col,
             peri_col = pd$combined_pairs$peri_col, profile = macrophage_profile(pd$combined_pairs$label),
             leaf = macrophage_profile(pd$combined_pairs$label) %in% leaves), "types_composition_pairs.csv")
