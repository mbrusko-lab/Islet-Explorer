test_that("anonymous side and native medoid are frozen before selecting an ND anatomical islet in the selected neighborhood", {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/barlow_pseudotime.R"), envir = env)
  dm <- matrix(0:99, ncol = 1)
  sub <- data.frame(qupath_object_id = sprintf("uuid_%03d", 0:99), case_id = "donor_a", object_class = "Islet", islet_id = paste0("obj_", 0:99))
  sub$case_id[4:5] <- c("donor_b", "donor_c")
  sub$case_id[96:100] <- "donor_d"
  fit <- function(sub) env$barlow_geometric_references(dm, .5, 1:100, data.table::as.data.table(sub))
  blind <- fit(sub)
  expect_identical(blind$selected_endpoint, "A")
  expect_identical(blind$geometric_reference_uuid, "uuid_003")
  expect_equal(blind$endpoints$A$n_donors_in_window, 3L)
  expect_null(blind$nearest_nd)
  sub$donor_status <- "T1D"
  sub$donor_status[c(4, 100)] <- "ND"
  sub$object_class[4] <- "EndocrineCluster"
  sub$frac_beta <- seq(1, 0, length.out = 100)
  outside <- fit(sub)
  expect_identical(outside$endpoints, blind$endpoints)
  expect_identical(outside$selected_medoid, blind$selected_medoid)
  expect_null(outside$nd_comparator_uuid)
  expect_null(outside$nearest_nd)
  sub$donor_status[c(3,5)] <- "ND"
  for (nd_donor in unique(sub$case_id)) {
    assigned <- transform(sub, donor_status = ifelse(case_id == nd_donor, "ND", "T1D"))
    ref <- fit(assigned)
    expect_identical(ref$selected_endpoint, blind$selected_endpoint)
    expect_identical(ref$selected_medoid, blind$selected_medoid)
  }
  tied <- fit(sub)
  expect_identical(tied$nd_comparator_uuid, "uuid_002")
  expect_equal(tied$nearest_nd$distance_to_medoid, 1)
  expect_true(tied$nearest_nd$in_selected_window)
})

test_that("diameter ties and shared profiles use native UUIDs and all-donor proximity", {
  env <- new.env(parent = globalenv())
  sys.source(.find_source("R/barlow_pseudotime.R"), envir = env)
  dm <- cbind(c(0,1,0,1), c(0,0,1,1))
  back <- c(1L,2L,3L,4L,4L)
  sub <- data.frame(qupath_object_id = c("d","b","c","a","x"), islet_id = paste0("obj_", 1:5), case_id = "donor")
  for (o in list(1:5, c(5,4,1,3,2))) {
    ref <- env$barlow_geometric_references(-dm, c(.5, .5), back[o], sub[o, ])
    expect_identical(ref$geometric_reference_uuid, "a")
    expect_identical(c(ref$endpoints$A$tip_uuid, ref$endpoints$B$tip_uuid), c("a", "d"))
    expect_identical(ref$endpoints$A$n_objects_in_window, 2L)
  }
  sub$qupath_object_id[2] <- "a"
  expect_error(env$barlow_geometric_references(dm, c(.5, .5), back, sub), "unique native")
  sub <- data.frame(qupath_object_id = sprintf("uuid_%03d", 0:39), case_id = "donor_a", object_class = "Islet", islet_id = paste0("obj_", 0:39))
  sub$case_id[c(3:4,39:40)] <- c("b","c","d","d")
  sub$qupath_object_id[c(1,40)] <- c("z","a")
  ref <- env$barlow_geometric_references(matrix(0:39, ncol = 1), .5, 1:40, sub)
  expect_identical(ref$selected_endpoint, "B")
  expect_identical(ref$endpoints$B$tip_uuid, "z")
})
