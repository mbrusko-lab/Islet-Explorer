# Export what the app's own Plot server computes, for comparison in notebooks 20-24.
#
#   Rscript export_plot.R <app shiny_app dir> <data root> <out dir>
#
# Sources the app's R/ files, builds the per-session data as app.R does (both object classes,
# macrophages split by Gal3) and runs plot_server under shiny::testServer. Writes CSV only.
# Objects are measured by area (owner, 2026-12-09): the bin width is in µm² (default
# PLOT_AREA_BIN_DEFAULT) and the binned summary's diam_bin / diam_mid columns hold areas.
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
w(pd$combined_pairs, "combined_pairs.csv")
choices <- plot_composition_selection_choices(colnames(pd$comp), pd$combined_pairs, comp = pd$comp)
ch <- data.frame(value = unlist(choices, use.names = FALSE),
                 group = rep(names(choices), vapply(choices, length, 1L)))
w(ch, "composition_choices.csv")
micro <- unlist(microenvironment_selection_choices(pd), use.names = FALSE)
age <- range(pd$comp$age, na.rm = TRUE)

testServer(plot_server, args = list(prepared = reactive(pd), selected_islet = reactiveVal(NULL),
  active_tab = reactive("Plot"), prepared_all = reactive(pd0), macrophage_markers = reactiveVal("LGALS3")), {
  session$setInputs(mode = "Cell Populations", which = "prop_Beta cell", metric = "Percentage",
                    groups = c("ND", "Aab+", "T1D"), age_range = c(floor(age[1]), ceiling(age[2])),
                    gender_filter = sort(unique(pd$comp$gender)), binwidth = PLOT_AREA_BIN_DEFAULT, stat = "mean_se",
                    left_type = "diameter", right_type = "status", composition_region = "core")
  session$flushReact()
  grab <- function(tag) {
    r <- tryCatch(as.data.frame(raw_df_base()), error = function(e) NULL)
    if (is.null(r) || !nrow(r)) { message("no rows for ", tag); return(NULL) }
    data.frame(selection = tag, case_id = r$`Case ID`, islet_key = r$islet_key, donor_status = r$donor_status,
               islet_diam_um = r$islet_diam_um,
               islet_area_um2 = if (is.null(r$islet_area_um2)) object_area_um2(r$islet_diam_um) else r$islet_area_um2,
               value = r$value)
  }
  rows <- list()
  # Intra measures offer no Counts metric (owner, 2026-12-09: no "Cells per object, intra").
  for (m in c("Percentage", "Counts", "Density")) for (v in ch$value) {
    if (m == "Counts" && !startsWith(v, "peri_prop_") && !startsWith(v, "combined_prop_")) next
    session$setInputs(metric = m, which = v); session$flushReact()
    rows[[paste(m, v)]] <- transform(grab(v), metric = m)
  }
  w(do.call(rbind, rows), "cell_population_values.csv")
  session$setInputs(mode = "Microenvironment"); session$flushReact()
  mrows <- lapply(micro, function(v) { session$setInputs(which = v); session$flushReact(); grab(v) })
  w(do.call(rbind, mrows), "microenvironment_values.csv")
  # binned summaries of the default measure for three statistics and two bin widths
  session$setInputs(mode = "Cell Populations", which = "prop_Beta cell", metric = "Percentage"); session$flushReact()
  sm <- list()
  for (st in c("mean_se", "mean_sd", "median_iqr")) for (bw in c(PLOT_AREA_BIN_DEFAULT, PLOT_AREA_BIN_DEFAULT / 2)) {
    session$setInputs(stat = st, binwidth = bw); session$flushReact()
    sm[[paste(st, bw)]] <- transform(as.data.frame(summary_df()), stat = st, binwidth = bw)
  }
  w(do.call(rbind, lapply(sm, function(d) d[, c("donor_status", "diam_bin", "diam_mid", "n", "mean", "sd", "se",
                                                 "median", "q1", "q3", "y", "ymin", "ymax", "stat", "binwidth")])),
    "binned_summary_beta.csv")
  # donor medians and Kruskal-Wallis as the donor_medians card computes them
  session$setInputs(stat = "mean_se", binwidth = PLOT_AREA_BIN_DEFAULT); session$flushReact()
  r <- as.data.frame(raw_df_base()); med <- donor_median_table(r)
  w(as.data.frame(med), "donor_medians_beta.csv")
  # composition by donor, three regions
  for (reg in c("core", "peri", "both")) {
    session$setInputs(composition_region = reg); session$flushReact()
    w(as.data.frame(composition_table()), sprintf("donor_composition_%s.csv", reg))
  }
  w(as.data.frame(object_counts_data()), "object_counts.csv")
})
wb <- workbook_analysis()
w(as.data.frame(wb$endpoints), "workbook_endpoints_served.csv")
cat("plot export written to", out, "\n")
