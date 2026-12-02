test_that("legacy donation and tissue columns stay out of selectable donor fields", {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/mod_spatial_server.R"), envir = env)
  sys.source(.find_source("R/plot_types.R"), envir = env)
  removed <- c("cause_of_death", "recovery_type", "ICU_days", "transit_time_min",
               "pancreas_weight_g", "RIN", "ABO_group")
  retained <- c("age", "HbA1c_percent", "C_peptide_ng_mL", "n_aab", "peak_glucose_mg_dL")
  cols <- c("Donor Status", "immune_frac_peri", retained, removed)
  choices <- env$spatial_umap_colour_choices(cols)
  expect_false("Donation and tissue" %in% names(choices))
  expect_setequal(unname(unlist(choices)), c("leiden", "donor", "donor_status", "immune_frac_peri", retained))
  expect_false(any(removed %in% env$PLOT_CLINICAL_CHOICES))
  expect_true(all(retained %in% env$PLOT_CLINICAL_CHOICES))
})
