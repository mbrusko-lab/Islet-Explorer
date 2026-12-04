workbook_test_env <- function() {
  env <- new.env(parent=globalenv())
  sys.source(.find_source("R/workbook_analysis.R"),env)
  env$trajectory_link_key <- function(a,b) paste(a,b,sep="|")
  env
}

test_that("registered object keys, endocrine units and chosen Leiden resolution survive filtering", {
  env <- workbook_test_env()
  obj <- data.frame(object_uuid=c("a","b"),case_id=c("112","6521"),object_key="Cluster_1",
    leiden_cluster=c("10","2"), umap1=c(2,4),umap2=c(3,5),area_um2=c(110,52),
    frac_alpha=c(.25,.6),frac_beta=c(.5,.4),frac_delta=c(.25,0),frac_chga=c(0,0))
  w <- list(object_scores=obj,selected_resolution=.8)
  comp <- data.frame("Case ID"=c("6521","112","112"),islet_key=c("Cluster_1","Cluster_1","Islet_2"),
    qupath_object_id=c("b","a","unfitted"),check.names=FALSE)
  shown <- env$workbook_umap_data(comp,w)
  expect_identical(shown$workbook_leiden,c("2","10",NA_character_))
  expect_equal(shown$frac_beta,c(.4,.5,NA))
  expect_equal(shown$area_um2,c(52,110,NA))
  comp$qupath_object_id[1] <- "a"
  expect_error(env$workbook_umap_data(comp,w),"UUID")
  expect_equal(env$workbook_default_resolution(c("leiden_0.3","leiden_0.5","leiden_0.8","leiden_1.0"),w),"leiden_0.8")
})

test_that("partially registered workbook fails without silently falling back", {
  env <- workbook_test_env()
  dir <- tempfile("analysis-registry");dir.create(dir);on.exit(unlink(dir,recursive=TRUE))
  expect_null(env$workbook_analysis(dir))
  writeLines('{"artifacts":{"workbook_ready":{}}}',file.path(dir,"manifest.json"))
  expect_error(env$workbook_analysis(dir),"incomplete")
})

test_that("published full graph is reused only at its registered settings", {
  env <- workbook_test_env()
  w <- list(trajectory_scores=data.frame(object_uuid=c("id1","id2"),case_id=c("112","6505"),object_key=c("Islet_1","Cluster_1"),
            pseudotime_raw=c(0,.24),donor_status=c("ND","Aab+"),paga_cluster=c(1,2),leiden_cluster=c(10,15),
            paga_x=c(2,7),paga_y=c(0,12),is_dpt_root=c(TRUE,FALSE),total_cells_core=c(24,1)),
            ready=list(root_method="donor-balanced",root_uuid="id1",root_islet_id="112_Islet_1",features=c("A","B"),
            n_without_inputs=0L,layout_key="X_draw_graph_fa"))
  env$workbook_analysis <- function() w
  pts <- env$workbook_default_graph(1,Inf,NULL,layout=TRUE)
  expect_equal(pts$pseudotime,c(0,.24))
  expect_equal(pts$fa_1,c(2,7))
  expect_identical(pts$leiden,c("1","2"))
  expect_identical(attr(pts,"root_islet_id"),"112_Islet_1")
  expect_identical(pts$object_uuid[pts$is_dpt_root],attr(pts,"root_uuid"))
  sys.source(.find_source("R/paga_layout.R"),env)
  env$paga_available <- function() FALSE
  default_pt <- env$compute_scanpy_pseudotime(1, Inf)
  default_layout <- env$paga_result(1, Inf, age_weight=1)
  expect_identical(default_pt$pseudotime,default_layout$pseudotime)
  expect_identical(attr(default_pt,"root_uuid"),attr(default_layout,"root_uuid"))
  expect_identical(default_layout$fa_1,pts$fa_1)
  expect_true(all(default_layout$layout_age_weight==0))
  expect_null(env$workbook_default_graph(1,Inf,"Islet"))
  expect_null(env$workbook_default_graph(10,Inf,NULL))
  expect_null(env$workbook_default_graph(1,10,NULL))
})

test_that("only Plot and Trajectory have workbook cards", {
  env <- workbook_test_env()
  env$workbook_analysis <- function() list()
  expect_null(env$workbook_view_ui("workbook", "spatial"))
  expect_match(as.character(env$workbook_view_ui("workbook", "trajectory")), "Shared trajectory by donor", fixed = TRUE)
  panel <- as.character(env$workbook_view_ui("workbook", "plot"))
  expect_match(panel, "Unclassified and CHGA⁺ hormone-negative cells by donor", fixed = TRUE)
  for (id in c("donor_unclassified", "donor_chga_hormone_negative", "download_endpoints", "download_contrasts")) {
    expect_match(panel, paste0('id="workbook-', id, '"'), fixed = TRUE)
  }
  expect_false(grepl("<select|<table|Disease-group contrasts are in", panel))
  expect_true(all(c("marker_profiles", "cluster_composition") %in% names(env$WORKBOOK_COLUMNS)))
})

test_that("donor coloring generates a single legend entry per donor across filters", {
  env <- workbook_test_env()
  ids <- as.character(6001:6020)
  env$workbook_analysis <- function() list(donor_scores=data.frame(case_id=ids))
  pal <- env$workbook_donor_palette(rep(ids,length.out=5005))
  expect_identical(names(pal),ids)
  expect_identical(env$workbook_donor_palette(rep(rev(ids[1:4]),8)),pal[rev(ids[1:4])])
})

test_that("both donor plots retain counts, separate scales, matched donor positions and palette colors", {
  env <- workbook_test_env()
  env$plotly_islet_config <- function(p, ...) p
  d <- data.frame(case_id = rep(c("112", "6505", "6521", "6533"), 2),
    donor_status = rep(c("ND", "Aab+", "Aab+", "T1D"), 2),
    endpoint = rep(c("unclassified", "chga_hormone_negative"), each = 4),
    numerator = c(0, 1, 2, 8, 5, 2, 1, 3), denominator = 100L)
  d$percent <- d$numerator / d$denominator * 100
  colors <- c(ND = "#123456", "Aab+" = "#654321", T1D = "#456789")
  plots <- lapply(unique(d$endpoint), function(k) {
    plotly::plotly_build(env$workbook_donor_endpoint_plot(d, k, colors))$x
  })
  coordinates <- function(p, axis) {
    vals <- unlist(lapply(p$data, function(t) as.numeric(t[[axis]])), use.names = FALSE)
    names(vals) <- unlist(lapply(p$data, function(t) as.character(t$key)), use.names = FALSE)
    vals
  }
  expect_identical(coordinates(plots[[1]], "x"), coordinates(plots[[2]], "x"))
  expect_length(unique(coordinates(plots[[1]], "x")), 4L)
  expect_equal(unname(coordinates(plots[[1]], "y")), d$percent[1:4])
  expect_equal(unname(coordinates(plots[[2]], "y")), d$percent[5:8])
  expect_equal(plots[[1]]$layout$yaxis$range, c(0, 8))
  expect_equal(plots[[2]]$layout$yaxis$range, c(0, 5))
  expect_match(plots[[1]]$data[[1]]$text, "0 / 100 cells", fixed = TRUE)
  expect_identical(vapply(plots[[1]]$data, function(t) t$marker$color, character(1)), unname(colors))
})

test_that("empty and zero donor panels have finite positive percentage spans", {
  env <- workbook_test_env()
  env$plotly_islet_config <- function(p, ...) p
  colors <- c(ND = "#123456", "Aab+" = "#654321", T1D = "#456789")
  d <- data.frame(case_id = "112", donor_status = "ND", endpoint = "unclassified",
    percent = 0, denominator = 100L, numerator = 0L)
  build <- function(d) plotly::plotly_build(env$workbook_donor_endpoint_plot(d, "unclassified", colors))$x
  zero <- build(d)
  expect_equal(as.numeric(zero$data[[1]]$y), 0)
  expect_equal(zero$layout$yaxis$range, c(0, 1))
  d$percent <- NA_real_
  for (empty in list(d, d[FALSE, ])) {
    p <- build(empty)
    expect_equal(p$layout$yaxis$range, c(0, 1))
    expect_equal(p$layout$annotations[[1L]]$text, "No measured donor values")
  }
})

test_that("donor comparisons and their joint adjustment follow the displayed definitions", {
  env <- workbook_test_env()
  d <- data.frame(endpoint = "unclassified", donor_status = rep(c("ND", "Aab+", "T1D"), each = 3),
                  percent = c(2, 6, 3, 10, 6, 9, 1, 3, 2))
  template <- data.frame(endpoint = rep(c("chga_hormone_negative", "unclassified"), each = 3),
    group_a = rep(c("Aab+", "T1D", "T1D"), 2), group_b = rep(c("ND", "ND", "Aab+"), 2),
    p_value = c(.2, .3, .5, 1, 1, 1))
  result <- env$workbook_public_contrasts(template, d)
  expected <- t.test(c(10, 6, 9), c(2, 6, 3))
  expect_equal(result$estimate_pp[4], mean(c(10, 6, 9)) - mean(c(2, 6, 3)))
  expect_equal(result$p_value[4], expected$p.value)
  expect_equal(c(result$ci_low_pp[4], result$ci_high_pp[4]), as.vector(expected$conf.int))
  expect_equal(result$p_value[1:3], template$p_value[1:3])
  expect_equal(result$p_adj, p.adjust(result$p_value, method = "BH"))
})
