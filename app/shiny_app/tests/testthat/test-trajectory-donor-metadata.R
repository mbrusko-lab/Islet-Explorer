source(.find_source("R/trajectory_donor_metadata.R"), local = TRUE)

test_that("trajectory joins curated donor metadata by normalized case ID without multiplying rows", {
  path <- tempfile(fileext = ".csv")
  writeLines(c("case_id,donor_type,age_years_npod,sex,C_peptide_ng_mL,C_peptide_censored,AAb_GADA,t1d_duration_years,narrative",
               "0112,No Diabetes,3.72,Female,2.5,False,False,,ignore",
               "6534,Type 1 Diabetes,12,Male,0.02,True,True,0,ignore"), path)
  m <- trajectory_donor_metadata(path)
  expect_equal(m$case_id, c("112", "6534"))
  expect_false(any(c("narrative", "AAb_GADA", "t1d_duration_years") %in% names(m)))
  d <- data.frame(case_id = c("6534", "0112", "not-an-ID", "6534"), age = c(12, 3, NA, 12))
  joined <- trajectory_join_donor_metadata(d, m)
  expect_identical(joined[names(d)], d)
  expect_equal(joined$gender, c("Male", "Female", NA, "Male"))
  expect_equal(trajectory_donor_display(joined, "C_peptide_ng_mL"), c("<0.02","2.5","Unavailable","<0.02"))
  expect_error(trajectory_join_donor_metadata(d, rbind(m, m[1, ])), "duplicate")
  expect_equal(trajectory_join_donor_metadata(d, trajectory_donor_metadata(tempfile())), d)
})

test_that("historical HbA1c sentinels and blank metadata remain unavailable", {
  path <- tempfile(fileext = ".csv")
  writeLines(c("case_id,sex,HbA1c_percent,n_aab,t1d_duration_years",
               "1, ,0,0,0",
               "2,Female,-1,1,1",
               "3,Male,5.1,2,2"), path)
  d <- trajectory_donor_metadata(path)
  expect_identical(d$HbA1c_percent, c(NA_real_, NA_real_, 5.1))
  expect_false(any(c("n_aab", "t1d_duration_years") %in% names(d)))
  expect_true(is.na(d$gender[1]))
  expect_equal(trajectory_donor_display(d, "gender")[1], "Unavailable")
})

test_that("legacy lab availability and censoring are independent", {
  path <- tempfile(fileext = ".csv")
  writeLines(c("case_id,C_peptide_ng_mL,HbA1c_percent,GADA,unknown_clinical",
               "1,< 0.02,0,1,private", "2,,6.1,0,private"), path)
  d <- trajectory_donor_metadata(path)
  expect_equal(trajectory_donor_display(d, "C_peptide_ng_mL"), c("<0.02", "Unavailable"))
  expect_equal(trajectory_donor_display(d, "HbA1c_percent"), c("Unavailable", "6.1"))
  expect_false(any(c("GADA", "unknown_clinical") %in% names(d)))
  expect_equal(reviewed_object_class(c("42_Single_2", "Cluster_3", "Islet_2", "unknown")),
               c("EndocrineSingle", "EndocrineCluster", "Islet", NA_character_))
})

test_that("legacy object CSV projections preserve measurements and reviewed populations", {
  x <- data.frame(islet_id = c("17_Cluster_1", "17_Single_4", "17_Islet_2"),
                  core_Beta = c(1, 0, 2), GADA = TRUE, donation_note = "remove")
  out <- project_reviewed_table(x, "barlow_islet_features.csv")
  expect_equal(out$object_class, c("EndocrineCluster", "Islet"))
  expect_equal(out$core_Beta, c(1, 2))
  expect_false(any(c("GADA", "donation_note") %in% names(out)))
})
