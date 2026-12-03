source("scripts/verify_release_data.R",local=TRUE)
source("app/shiny_app/R/public_cell_labels.R",local=TRUE)
source("scripts/verify_release_parity.R",local=TRUE)
temp <- tempfile(fileext=".csv")
check <- function(rows) {
  writeLines(c("phenotype,public_broad_class",rows),temp)
  check_exported_csv_labels(temp,c("Acinar cell","Panel undetected"),"Acinar",check_v33_export_column)
}
check(c("Panel undetected,","Acinar cell,Acinar"))
for (invalid in c("Panel undetected,Hematopoietic",",Acinar","Invented,Acinar")) {
  stopifnot(inherits(try(check(invalid),silent=TRUE),"try-error"))
}
check(c("Panel undetected,","Acinar cell,Acinar"))
expected <- data.table::fread(temp,na.strings="",data.table=FALSE)
stored <- data.frame(phenotype=c("Panel undetected","Acinar cell"),public_broad_class=c(NA,"Acinar"))
stopifnot(parity_compare_frames(expected,stored,"phenotype")$rows==2L)
stored$public_broad_class[1L] <- "Acinar"
stopifnot(inherits(try(parity_compare_frames(expected,stored,"phenotype"),silent=TRUE),"try-error"))
unlink(temp)
writeLines(c("phenotype,public_broad_class,islet_name","Panel undetected,,","Acinar cell,Acinar,Islet_5"),temp)
typed <- parity_spatial_csv(temp)
stopifnot(is.na(typed$public_broad_class[[1L]]),identical(typed$islet_name[[1L]],""))
unlink(temp)
