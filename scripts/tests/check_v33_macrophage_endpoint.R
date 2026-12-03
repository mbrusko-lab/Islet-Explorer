args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(args[1]); app <- normalizePath(args[2]); destination <- file.path(normalizePath(dirname(args[3]),mustWork=TRUE),basename(args[3]))
Sys.setenv(ISLET_DATA_ROOT=root, ISLET_RUNTIME_MODE=if (file.exists(file.path(root,"manifest.json"))) "production" else "development")
setwd(app)
for (f in sort(list.files("R", pattern="[.]R$",full.names=TRUE))) sys.source(f,.GlobalEnv)
base <- load_shared_prepared_data(root)
raw_cases <- read_intra_macrophage_review(root)
stopifnot(nrow(raw_cases)==9763L, sum(raw_cases$qc_measured_intra_macrophage_ratio==1,na.rm=TRUE)==14L)
pd <- collapse_prepared_macrophages(base,"LGALS3")
stopifnot(nrow(pd$comp)==5025L)
record <- new.env()
shiny::testServer(plot_server,args=list(prepared=shiny::reactive(pd),selected_islet=shiny::reactiveVal(NULL)), {
  session$setInputs(mode="Cell Populations", which="prop_All macrophages", metric="Percentage",
                    groups=c("ND","Aab+","T1D"), age_range=c(0,150), gender_filter=unique(na.omit(as.character(pd$comp$gender))),
                    aab_flags=c("AAb_GADA","AAb_IA2A","AAb_ZnT8A","AAb_IAA","AAb_mIAA"),
                    left_type="status", right_type="status", binwidth=50)
  session$flushReact()
  actual <- raw_df_base(); qc <- attr(actual,"intra_macrophage_qc")
  stopifnot(intra_macrophage_selector(validated_selection()),nrow(actual)>0,nrow(qc)>nrow(actual),
            all(actual$value<100),!any(qc$biological_intra_macrophage_fraction==1,na.rm=TRUE),
            any(qc$intra_macrophage_reportability=="Source-reviewed unreportable"))
  record$main <- list(plotted_objects=nrow(actual), eligible_objects_considered=nrow(qc), max_percent=max(actual$value),
                      raw_100_percent=sum(qc$qc_measured_intra_macrophage_ratio==1,na.rm=TRUE))
  session$setInputs(which="prop_Macrophage"); session$flushReact()
  stopifnot(intra_macrophage_selector(validated_selection()), all(raw_df_base()$value<100))
  record$legacy_selector <- validated_selection()
  tmp <- tempfile(fileext=".csv");write_card_csv(tmp, "left")
  saved <- read.csv(tmp, comment.char="#", check.names=FALSE)
  stopifnot(any(saved$record_type=="Measured-cell QC by object"), !any(saved$value==100,na.rm=TRUE),
            any(saved$qc_measured_intra_macrophage_ratio==1,na.rm=TRUE))
  example <- saved[saved[["Case ID"]]==6450 & saved$islet_key=="Cluster_156",,drop=FALSE]
  stopifnot(nrow(example)==1L, is.na(example$value),is.na(example$biological_intra_macrophage_percent),
            example$qc_measured_intra_macrophages==1L,example$qc_eligible_intra_cells==1L)
  record$download <- list(records=nrow(saved),example=as.list(example[,c("record_type","qc_measured_intra_macrophages","qc_eligible_intra_cells","qc_measured_intra_macrophage_ratio","biological_intra_macrophage_percent")]))
})
note <- as.character(intra_macrophage_drilldown(list(case_id="6450",islet_key="Cluster_156")))
stopifnot(grepl("Biological fraction Unavailable",note,fixed=TRUE),grepl("Measured-cell QC",note,fixed=TRUE),grepl("100%",note,fixed=TRUE))
record$drilldown <- note
jsonlite::write_json(as.list(record),destination,pretty=TRUE,auto_unbox=TRUE,na="null")
