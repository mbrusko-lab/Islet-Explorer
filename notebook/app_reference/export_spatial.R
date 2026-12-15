# Export the tables behind every Spatial-tab card, for notebooks 30-33.
#
#   Rscript export_spatial.R <app shiny_app dir> <data root> <out dir>
#
# Same session set-up as export_plot.R: the app's prepared data with every endocrine-object class and the app's
# default macrophage resolution ("LGALS3"). Inside spatial_server it sets the tab's default inputs, then reads the
# reactives each card draws from (tissue scatter, UMAP rows, cluster composition and membership, composition &
# enrichment, distance profile). Writes CSV only.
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
MARKERS <- "LGALS3"   # app.R: macrophage_markers <- reactiveVal("LGALS3")
pd0 <- load_shared_prepared_data()
pd <- collapse_prepared_macrophages(filter_prepared_by_object_class(pd0, unname(OBJECT_CLASSES)), MARKERS)
STAT <- c("ND", "Aab+", "T1D")
HIDE <- c("Acinar", "Ductal", "Endocrine", "T cell", "Unknown")  # mod_spatial_server.R PHENO_HIDE_DEFAULT

testServer(spatial_server, args = list(prepared = reactive(pd), selected_islet = reactiveVal(NULL),
  active_tab = reactive("Spatial"), macrophage_markers = reactiveVal(MARKERS), prepared_all = reactive(pd0)), {
  nbr <- get_nbr_columns(colnames(pd0$comp))
  default_res <- workbook_default_resolution(nbr$leiden, workbook_analysis())
  donors <- get_available_donors()
  session$setInputs(groups = STAT, leiden_res = default_res, donor = donors[1], region_filter = "all",
                    color_by = "phenotype", color_background = FALSE, cluster_view = "status",
                    umap_color_left = "leiden", umap_color_right = "donor_status")
  w(data.frame(leiden_columns = nbr$leiden, default = nbr$leiden == default_res), "sp_leiden_columns.csv")

  # ---- label rules: the cell labels each card sees ----
  con <- islet_duckdb_connection()
  raw <- unique(c(DBI::dbGetQuery(con, paste0("SELECT DISTINCT phenotype FROM ",
                  islet_parquet_relation(CELL_DISTANCE_PARQUET_PATH, con)))$phenotype,
                  unlist(lapply(donors, function(d) unique(load_donor_tissue(d)$phenotype)))))
  raw <- raw[!is.na(raw)]
  w(data.frame(phenotype = raw, collapsed = phenotype_collapse(raw, MARKERS), conflict = phenotype_is_conflict(raw),
               kept_after_collapse = phenotype_is_kept(phenotype_collapse(raw, MARKERS)),
               loader_keeps = raw %in% phenotype_filter_rows(data.frame(phenotype = raw))$phenotype),
    "sp_label_rules.csv")

  # ---- tissue scatter, every donor ----
  counts <- list(); summ <- list(); clus <- list(); filt <- NULL
  for (d in donors) {
    session$setInputs(donor = d)
    info <- pheno_choice_info()
    default_filter <- setdiff(info$phenos, HIDE)
    if (is.null(filt)) filt <- data.frame(phenotype = info$phenos, default_checked = info$phenos %in% default_filter)
    session$setInputs(pheno_filter = default_filter, color_by = "phenotype", region_filter = "all")
    cells <- donor_cells()
    loaded <- load_donor_tissue(d)
    counts[[d]] <- as.data.frame(table(case_id = rep(d, nrow(cells)), region = cells$cell_region,
                                       phenotype = cells$phenotype), stringsAsFactors = FALSE)
    sub_of <- function() { p <- try(spatial_tissue_scatter_plot(), silent = TRUE)
                           if (inherits(p, "try-error")) NA_character_ else as.character(p$labels$subtitle) }
    s_all <- sub_of()
    session$setInputs(region_filter = "core"); s_core <- sub_of()
    session$setInputs(region_filter = "all", color_by = "leiden")
    p <- try(spatial_tissue_scatter_plot(), silent = TRUE)
    if (!inherits(p, "try-error")) {
      fg <- p$layers[[length(p$layers)]]$data
      clus[[d]] <- as.data.frame(table(case_id = rep(d, nrow(fg)), cluster = as.character(fg$cluster)),
                                 stringsAsFactors = FALSE)
    }
    summ[[d]] <- data.frame(case_id = d, status = donor_status(), loaded = nrow(loaded), after_keys = nrow(cells),
                            object_keys = length(selected_tissue_keys()), subtitle_all = s_all, subtitle_core = s_core)
  }
  w(do.call(rbind, counts), "sp_tissue_counts.csv"); w(do.call(rbind, summ), "sp_tissue_summary.csv")
  w(do.call(rbind, clus), "sp_tissue_leiden_counts.csv"); w(filt, "sp_tissue_default_filter.csv")
  session$setInputs(color_by = "phenotype", donor = donors[1])

  # ---- UMAP rows and the cluster card ----
  ur <- spatial_umap_rows()
  keep <- c("Case ID", "Donor Status", "islet_key", "object_class", "qupath_object_id", ".umap1", ".umap2",
            "workbook_leiden", default_res, "area_um2", "frac_alpha", "frac_beta", "frac_delta", "frac_chga")
  w(ur[, intersect(keep, names(ur))], "sp_umap_rows.csv")
  session$setInputs(pheno_filter = setdiff(pheno_choice_info()$phenos, HIDE))
  cc <- plotly::plotly_build(cluster_composition_plot())$x$data
  w(do.call(rbind, lapply(cc, function(t) if (identical(t$type, "bar"))
    data.frame(phenotype = t$name, cluster = as.character(t$x), mean_prop = as.numeric(t$y)))), "sp_cluster_composition.csv")
  m <- cluster_membership_data()
  w(transform(m$by_status, cluster = as.character(cluster), status = as.character(status)), "sp_membership_status.csv")
  w(transform(m$donors, cluster = as.character(cluster), leiden_col = m$leiden_col), "sp_membership_donors.csv")

  # ---- composition & enrichment ----
  opts <- phenotype_options()
  w(do.call(rbind, lapply(opts, function(o) as.data.frame(lapply(o, function(v) if (is.null(v)) NA else v)))),
    "sp_phenotype_options.csv")
  labs <- enrich_labels()
  w(data.frame(label = labs), "sp_enrich_labels.csv")
  allp <- unique(c(names(opts), pheno_choice_info()$phenos))
  w(data.frame(label = allp, text = phenotype_text(allp)), "sp_phenotype_text.csv")
  ev <- list(); es <- list(); lim <- list()
  for (cfg in list(c("peri", "cohort"), c("peri", "own"), c("core", "cohort"), c("peri_prop", "cohort"))) {
    session$setInputs(enrich_region = cfg[1], enrich_baseline = cfg[2], enrich_phenos = labs)
    id <- paste(cfg, collapse = "_")
    dv <- enrich_donor_values(); ev[[id]] <- transform(dv, setting = id)
    for (st in c("Median", "Mean")) {
      session$setInputs(enrich_stat = st)
      s <- enrich_summary(); es[[paste(id, st)]] <- transform(s, setting = id, stat = st)
      ax <- enrichment_axis_limits(dv$value, c(s$z_summary, s$z_lo, s$z_hi), "bulk")
      mat <- tapply(dv$value, list(dv$case_id, dv$cell_type), function(v) v[1])
      cl <- enrichment_color_limit(mat, symmetric = cfg[1] == "peri")
      lim[[paste(id, st)]] <- data.frame(setting = id, stat = st, axis_lower = ax$lower %||% NA,
                                         axis_upper = ax$upper %||% NA, color_limit = cl$limit, color_clipped = cl$clipped)
    }
  }
  w(do.call(rbind, ev), "sp_enrich_donor_values.csv"); w(do.call(rbind, es), "sp_enrich_summary.csv")
  w(do.call(rbind, lim), "sp_enrich_limits.csv")

  # ---- distance profile ----
  session$setInputs(dist_mode = "phenotype"); items_ph <- dist_items()
  session$setInputs(dist_mode = "marker"); items_mk <- dist_items()
  w(rbind(data.frame(mode = "phenotype", item = items_ph), data.frame(mode = "marker", item = items_mk)), "sp_dist_items.csv")
  mem <- do.call(rbind, lapply(items_ph, function(i) data.frame(item = i, member = .cd_members(phenotype_keep(i)))))
  w(mem, "sp_dist_members.csv")
  mac <- items_ph[is_macrophage_label(items_ph)][1]
  settings <- list(
    list(id = "dens_all_prop", ptype = "density", mode = "phenotype", group = "__all__", norm = "prop", to = "signed_dist_islet", st = STAT),
    list(id = "dens_all_count", ptype = "density", mode = "phenotype", group = "__all__", norm = "count", to = "signed_dist_islet", st = STAT),
    list(id = "dens_cd8_prop", ptype = "density", mode = "phenotype", group = "CD8a Tcell", norm = "prop", to = "signed_dist_islet", st = STAT),
    list(id = "dens_cd8_prop_anyobj", ptype = "density", mode = "phenotype", group = "CD8a Tcell", norm = "prop", to = "signed_dist", st = STAT),
    list(id = "dens_mac_prop", ptype = "density", mode = "phenotype", group = mac, norm = "prop", to = "signed_dist_islet", st = STAT),
    list(id = "dens_cd3e_prop", ptype = "density", mode = "marker", group = "CD3e", norm = "prop", to = "signed_dist_islet", st = STAT),
    list(id = "dens_all_prop_ND_T1D", ptype = "density", mode = "phenotype", group = "__all__", norm = "prop", to = "signed_dist_islet", st = c("ND", "T1D")),
    list(id = "comp_pheno_prop", ptype = "composition", mode = "phenotype", items = items_ph, norm = "prop", to = "signed_dist_islet", st = STAT),
    list(id = "comp_pheno_count", ptype = "composition", mode = "phenotype", items = items_ph, norm = "count", to = "signed_dist_islet", st = STAT),
    list(id = "comp_marker_prop", ptype = "composition", mode = "marker",
         items = intersect(c("INS", "GCG", "CD3e", "CD8a", "CD68", "CD31"), items_mk), norm = "prop", to = "signed_dist_islet", st = STAT))
  hist <- list(); comp <- list(); meta <- list()
  for (s in settings) {
    session$setInputs(dist_ptype = s$ptype, dist_mode = s$mode, dist_norm = s$norm, dist_to = s$to, dist_status = s$st,
                      dist_group = s$group %||% "__all__", dist_comp_items = s$items %||% character(0))
    d <- dist_profile_data()
    meta[[s$id]] <- data.frame(id = s$id, ptype = s$ptype, mode = s$mode, item = s$group %||% paste(s$items, collapse = "|"),
                               norm = s$norm, dist_col = d$dist_col, statuses = paste(d$statuses, collapse = "|"),
                               lo = d$res$lo, hi = d$res$hi,
                               n_by_status = if (!is.null(d$res$n_by_status))
                                 paste(names(d$res$n_by_status), d$res$n_by_status, sep = "=", collapse = "|") else NA)
    if (s$ptype == "density") hist[[s$id]] <- transform(d$res$hist, id = s$id)
    else comp[[s$id]] <- transform(d$res$comp, id = s$id)
  }
  w(do.call(rbind, hist), "sp_dist_hist.csv"); w(do.call(rbind, comp), "sp_dist_comp.csv")
  w(do.call(rbind, meta), "sp_dist_settings.csv")
})
cat("spatial export done\n")
