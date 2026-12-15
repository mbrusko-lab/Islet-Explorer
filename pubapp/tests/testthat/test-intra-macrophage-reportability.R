test_that("the percentage uses source review for current and historical macrophage selectors", {
  base <- data.frame(biological_intra_macrophage_fraction = c(NA_real_, 0.25),
                     intra_macrophage_reportability = c("Source-reviewed unreportable", "Standard measured endpoint"))
  for (alias in c("prop_All macrophages", "prop_Macrophage", "prop_All_macrophages")) {
    expect_identical(intra_macrophage_plot_fraction(base, alias, c(1, 0.25)), c(NA_real_, 0.25))
    expect_identical(intra_macrophage_plot_fraction(base, alias, c(1, 0.25), "Counts"), c(1, 0.25))
  }
  expect_false(intra_macrophage_selector("peri_prop_All_macrophages"))
  expect_false(intra_macrophage_selector("combined_prop_All_macrophages"))
})

test_that("object and summary downloads retain reviewed QC records without plotting the raw ratio", {
  input <- data.frame(case="6450", islet_key=c("Cluster_156", "Islet_1"), donor_status="Aab+",
    object_uuid=c("first","second"), qc_eligible_intra_cells=c(1L,4L), qc_measured_intra_macrophages=c(1L,1L),
    qc_measured_intra_macrophage_ratio=c(1,0.25), biological_intra_macrophage_fraction=c(NA_real_,0.25),
    intra_macrophage_reportability=c("Source-reviewed unreportable","Standard measured endpoint"),
    intra_macrophage_review_reason=c("Independent endocrine cell not verified.",""),check.names=FALSE)
  names(input)[1] <- "Case ID"
  points <- input[2,c("Case ID", "islet_key"),drop=FALSE]
  points$value <- 25
  saved <- intra_macrophage_qc_export(points, input)
  expect_setequal(saved$islet_key, input$islet_key)
  missing <- saved[saved$islet_key=="Cluster_156",]
  expect_true(is.na(missing$value) && is.na(missing$biological_intra_macrophage_percent))
  expect_equal(missing$qc_measured_intra_macrophage_ratio,1)
  expect_equal(missing$record_type,"Measured-cell QC by object")
  both <- intra_macrophage_qc_export(data.frame(mean_value=25),input)
  expect_equal(sum(both$record_type=="Measured-cell QC by object"),2)
})
