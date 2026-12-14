# Run from the project root.
library(testthat)
builder <- new.env(parent = globalenv())
sys.source("data/generation/build_release_data.R", envir = builder)
test_that("v33 public labels come from the reviewed vocabulary in release builds", {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  write_manifest <- function(labels, extra_groups = NULL, schema = "uniform.terminal_typing/33") {
    jsonlite::write_json(list(review_schema = schema, labels = labels,
                              label_groups = c(list(endocrine = list("Beta cell")), extra_groups)),
                         file.path(root, "uniform_release.json"), auto_unbox = TRUE)
  }
  validate <- function() builder$validate_release_label_groups(root, function(aggregate, labels) "Beta cell")
  write_manifest(c("Beta cell", "Stromal"))
  expect_true(validate()$applicable)
  for (word in c("Hematopoietic", "Mesenchymal", "Mesenchymal (subtype undetermined)", "hematopoietic lineage")) {
    write_manifest(c("Beta cell", word))
    expect_error(validate(), "Unapproved v33 cell labels")
    write_manifest(c("Beta cell", "Stromal"), list(immune = word))
    expect_error(validate(), "Unapproved v33 cell labels")
  }
  write_manifest(c("Beta cell", "Stromal"), list(Mesenchymal = "Stromal"))
  expect_error(validate(), "Unapproved v33 cell labels")
  write_manifest(c("Beta cell", "Stromal"))
  write.csv(data.frame(label = c("Beta cell", "Mesenchymal")), file.path(root, "protein_phenotype_rules.csv"),
            row.names = FALSE)
  expect_error(validate(), "phenotype definitions differ")
  write_manifest(c("Beta cell", "Mesenchymal"), schema = "uniform.terminal_typing/34")
  expect_error(validate(), "Unapproved v33 cell labels")
  write_manifest(c("Beta cell", "Hematopoietic CD45+"), schema = "uniform.terminal_typing/27")
  expect_true(validate()$applicable)
})

test_that("broad endocrine counts require a distinct registered named-type denominator", {
  builder <- new.env(parent = globalenv())
  sys.source("data/generation/build_release_data.R", envir = builder)
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  named <- c("Beta cell", "Alpha cell", "Delta cell", "CHGA+ hormone-negative")
  all <- c(named, "Endocrine")
  save <- function(declared) jsonlite::write_json(list(review_schema = "uniform.terminal_typing/33",
    labels = all, label_groups = list(endocrine = all, named_endocrine = declared)), file.path(root, "uniform_release.json"), auto_unbox = TRUE)
  save(named)
  result <- builder$validate_release_label_groups(root, function(aggregate, labels) all)
  expect_setequal(result$endocrine, all)
  save(all)
  expect_error(builder$validate_release_label_groups(root, function(aggregate, labels) all), "declared separately")
})

test_that("figure classes and immune totals use the registered vocabulary", {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  registry <- "pubapp/config/v33_cell_labels.json"
  source("pubapp/R/public_cell_labels.R", local = TRUE)
  classes <- jsonlite::fromJSON(registry)$figure_classes
  manifest <- list(review_schema = "uniform.terminal_typing/34", figure_classes = classes,
                   labels = c("Immune", "CD8a Tcell"),
                   label_groups = list(immune = c("CD8a Tcell", "Immune"), named_immune = "CD8a Tcell"))
  expect_silent(validate_v33_cell_labels(manifest, root, registry))
  invalid <- manifest
  invalid$figure_classes[4] <- "Hematopoietic"
  expect_error(validate_v33_cell_labels(invalid, root, registry), "figure classes")
  invalid <- manifest
  invalid$label_groups$named_immune <- "Immune"
  expect_error(validate_v33_cell_labels(invalid, root, registry), "separately")
  invalid <- manifest
  invalid$public_label_schema_sha256 <- paste(rep("0", 64), collapse = "")
  expect_error(validate_v33_cell_labels(invalid, root, registry), "different public vocabulary")
})
