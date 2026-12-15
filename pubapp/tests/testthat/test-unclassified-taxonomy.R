# Presentation taxonomy is separate from immutable source labels and scientific query lists.
.unclassified_env <- function() {
  env <- new.env(parent = globalenv())
  wanted <- c("UNCLASSIFIED_KEYS", "UNCLASSIFIED_PARENT", "UNCLASSIFIED_RAW_TO_KEY", "unclassified_collapse",
    "unclassified_collapse_comp", "phenotype_collapse", "phenotype_members", "MACROPHAGE_LABELS", "MACROPHAGE_LEGACY_LABELS",
    "macrophage_profile", "MACROPHAGE_LABEL_PATTERN", "MACROPHAGE_KEY_PATTERN", "MACROPHAGE_MARKERS",
    "macrophage_collapse", "is_macrophage_label", "PHENOTYPE_DISPLAY_NAMES", "phenotype_text",
    "PHENOTYPE_GROUP_AGGREGATES", "PHENOTYPE_GROUP_ORDER", "phenotype_group", "is_phenotype_aggregate",
    "phenotype_aggregate_members", "phenotype_partition_labels", "phenotype_aggregates_for",
    "add_phenotype_aggregate_columns", "phenotype_groups_split", "phenotype_grouped_choices",
    "phenotype_is_conflict", "phenotype_is_unclassified", "phenotype_selectable",
    "PHENOTYPE_RETIRED", "phenotype_retired", "phenotype_is_kept", "phenotype_keep",
    "phenotype_filter_rows", "phenotype_filter_conflict_columns", "write_islet_csv")
  for (expr in parse(.find_source("R/00_globals.R")))
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) && as.character(expr[[2]]) %in% wanted) eval(expr, env)
  env$TOP_MARKER_ORDER <- character(0)
  env$root_has_top_marker_labels <- function() FALSE
  env$root_has_marker_profile_labels <- function() TRUE
  env$root_cd45_is_rule_label <- function() FALSE
  env$root_phenotype_labels <- function() c(names(env$UNCLASSIFIED_RAW_TO_KEY), "Beta cell", "CD4 Tcell", "Conflict B/T")
  env
}

test_that("all unsupported phenotype aliases project to a single hidden class", {
  e <- .unclassified_env()
  hidden <- c(names(e$UNCLASSIFIED_RAW_TO_KEY), unname(e$UNCLASSIFIED_KEYS), e$UNCLASSIFIED_PARENT,
              "Panel undetected", "Panel undected", "No subtype", "Unresolved identity",
              "Unresolved — mixed signals", "Unclassified (all)", "Unclassified — Insufficient typing evidence",
              "Unresolved_identity", "Missing cell identity", "Other supported lineage",
              "Multiple eligible intra cells", "No eligible intra cells", "Immune", "Endocrine", "Endocrine, subtype undetermined",
              "Vascular", "Vascular, subtype undetermined")
  visible <- c("Beta cell", "CD4 Tcell", "Stromal")
  e$root_has_v33_review <- function() TRUE
  labels <- c(hidden, visible, NA_character_)
  expect_identical(e$unclassified_collapse(labels), c(rep("Unclassified", length(hidden)), visible, NA_character_))
  expect_identical(e$phenotype_text(hidden), rep("Unclassified", length(hidden)))
  expect_identical(e$phenotype_keep(labels), visible)
  expect_identical(e$phenotype_partition_labels(labels), visible)
  expect_setequal(unname(unlist(e$phenotype_grouped_choices(labels))), visible)
  expect_length(e$phenotype_members(hidden), 0)
  expect_length(e$phenotype_aggregates_for(hidden), 0)
  frame <- data.frame(phenotype = labels, source_row = seq_along(labels))
  shown <- e$phenotype_filter_rows(frame)
  expect_identical(shown$phenotype, visible)
  expect_identical(shown$source_row, match(visible, labels))
  expect_identical(frame$phenotype, labels)
})

test_that("broad-only endocrine and immune measurements stay in the correct lineage totals", {
  e <- .unclassified_env()
  e$root_phenotype_labels <- function() c("Beta cell", "Alpha cell", "Endocrine", "CD4 Tcell", "Immune")
  expect_setequal(e$phenotype_members("All endocrine cells"), c("Beta cell", "Alpha cell", "Endocrine"))
  expect_setequal(unname(unlist(e$phenotype_grouped_choices(c(e$root_phenotype_labels(), "All endocrine cells")))),
                  c("Beta cell", "Alpha cell", "CD4 Tcell", "All endocrine cells"))
  d <- data.frame(`prop_Beta cell` = .1, `prop_Alpha cell` = .2, prop_Endocrine = .05, prop_Immune = .02,
                  peri_prop_Beta_cell = .03, peri_prop_Alpha_cell = .02, peri_prop_Endocrine = .01,
                  peri_prop_Immune = .04, immune_count_core = 4, immune_count_peri = 5,
                  immune_frac_core = .08, immune_frac_peri = .10, n_endocrine_core = 7, check.names = FALSE)
  project <- function(input) e$unclassified_collapse_comp(e$add_phenotype_aggregate_columns(input))
  output <- project(d)
  expect_false(any(c("prop_Endocrine", "prop_Immune", "peri_prop_Endocrine", "peri_prop_Immune") %in% names(output)))
  expect_equal(output[["prop_All endocrine cells"]], .35)
  expect_equal(output$peri_prop_All_endocrine_cells, .06)
  original_totals <- c("immune_count_core", "immune_count_peri", "immune_frac_core", "immune_frac_peri", "n_endocrine_core")
  expect_identical(output[original_totals], d[original_totals])
  expect_identical(project(output), output)
  output$peri_prop_Endocrine <- .09
  expect_equal(project(output)$peri_prop_All_endocrine_cells, .14)
})

test_that("All T cells retains pan-T source measurements while individual hidden identities stay private", {
  e <- .unclassified_env()
  raw <- data.frame(total_cells_core = c(100, 100),
                    `prop_CD4 Tcell` = c(.1, NA), `prop_CD8a Tcell` = c(.2, NA),
                    `prop_T cell` = c(.3, NA), prop_Unclassified = c(.05, NA),
                    `prop_Hematopoietic CD45+` = c(.05, NA),
                    peri_prop_CD4_Tcell = c(.01, NA), peri_prop_CD8a_Tcell = c(.02, NA),
                    peri_prop_T_cell = c(.03, NA), peri_prop_Unresolved_identity = c(.12, NA),
                    enrich_z_Panel_undetected = c(-.8, NA), min_dist_Tissue = c(4, NA),
                    peri_count_All_unclassified_cells = c(10, NA), check.names = FALSE)
  original <- raw
  e$root_phenotype_labels <- function() c("CD4 Tcell", "CD8a Tcell", "T cell", "Hematopoietic CD45+", "Unresolved identity")
  expect_setequal(e$phenotype_members("All T cells"), c("CD4 Tcell", "CD8a Tcell", "T cell"))
  sys.source(.find_source("R/spatial_islet_immune.R"), e)
  source <- c("T cell", "CD4 Tcell", "CD8a Tcell", "Hematopoietic CD45+", "Beta cell", "CD68+CD163-Macrophage_LGALS3+CD4-")
  e$root_phenotype_labels <- function() source
  profile <- list(tissue = data.frame(case_id = "1", phenotype = source, n = c(1, 2, 2, 3, 1, 1)),
                  bins = data.frame(case_id = "1", donor_status = "ND", bin = "0-20",
                                    phenotype = source, n = c(1, 2, 3, 1, 2, 1)))
  tcell <- e$immune_gradient(profile, e$phenotype_members("All T cells"))
  expect_equal(tcell$count, 6)
  expect_equal(tcell$tissue_share, .5)
  immune <- e$immune_gradient(profile, e$IMMUNE_LABELS)
  expect_equal(immune$count, 8)
  expect_equal(immune$tissue_share, .9)
  expect_length(e$phenotype_members("T cell"), 0L)
  expect_false("T cell" %in% e$phenotype_selectable(e$root_phenotype_labels()))
  projected <- function(comp) e$unclassified_collapse_comp(e$add_phenotype_aggregate_columns(comp))
  shown <- projected(raw)
  expect_named(shown, c("total_cells_core", "prop_CD4 Tcell", "prop_CD8a Tcell", "peri_prop_CD4_Tcell",
                        "peri_prop_CD8a_Tcell", "prop_All T cells", "peri_prop_All_T_cells"))
  expect_equal(shown[["prop_All T cells"]], c(.6, NA))
  expect_equal(shown$peri_prop_All_T_cells, c(.06, NA))
  expect_identical(projected(shown), shown)
  # Rebuild only the region whose original pan-T source field is available.
  shown$peri_prop_T_cell <- c(.12, NA)
  refreshed <- projected(shown)
  expect_equal(refreshed[["prop_All T cells"]], c(.6, NA))
  expect_equal(refreshed$peri_prop_All_T_cells, c(.15, NA))
  expect_identical(shown$total_cells_core, raw$total_cells_core)
  expect_identical(raw, original)
})

test_that("CSV projection omits hidden phenotype rows and features and preserves source identifiers", {
  e <- .unclassified_env()
  frame <- data.frame(phenotype = c("Beta cell", "Tissue", "Beta cell", "Unresolved identity"),
                      feature_name = c("prop_Beta cell", "prop_Beta cell", "n_core_Panel_undetected", "prop_Tissue"),
                      count_Unclassified = 1:4, peri_prop_Unresolved_identity = 5:8,
                      source_id = paste0("source-", 1:4), total_cells = 987L, check.names = FALSE)
  original <- frame
  path <- withr::local_tempfile()
  e$write_islet_csv(path, frame)
  out <- read.csv(path, check.names = FALSE, comment.char = "#")
  expect_named(out, c("phenotype", "feature_name", "source_id", "total_cells"))
  expect_identical(out$phenotype, "Beta cell")
  expect_identical(out$source_id, "source-1")
  expect_identical(out$total_cells, 987L)
  expect_true(any(grepl("omitted 3 rows and 2 phenotype columns", readLines(path), fixed = TRUE)))
  expect_identical(frame, original)
})
