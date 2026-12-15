# Translate legacy analytical region names at the presentation and download boundaries.
public_region_text <- function(x) {
  if (is.null(x)) return(x)
  x <- as.character(x)
  replace_token <- function(text, token, replacement) {
    gsub(paste0("(?<![[:alnum:]])", token, "(?![[:alnum:]])"), replacement, text, perl = TRUE)
  }
  source <- x
  for (pair in list(
    c("Islet core", "Intra-islet"), c("islet core", "intra-islet"),
    c("Cluster core", "Intra-cluster"), c("cluster core", "intra-cluster"),
    c("CORES?", "INTRA"), c("Cores", "Intra regions"), c("cores", "intra regions"), c("Core", "Intra"), c("core", "intra"),
    c("RIMS?", "PERI"), c("Rims", "Peri regions"), c("rims", "peri regions"), c("Rim", "Peri"), c("rim", "peri")
  )) x <- replace_token(x, pair[1], pair[2])
  # Only a registered region label implies the default extent. Free text can describe other distances.
  x <- sub("^20 ?[µμu]m ([Pp]eri(?:-islet|-cluster)?)(?: region| band)?$", "\\1 (0–20 µm)", x, perl = TRUE)
  x[!is.na(source) & grepl("^20 ?[µμu]m band$", source)] <- "peri (0–20 µm)"
  x <- sub("^((?:[Ii]ntra\\s*\\+\\s*)?[Pp]eri(?:-islet|-cluster)?)(?: regions? band| band| region)?( only)?$",
           "\\1 (0–20 µm)\\2", x, perl = TRUE)
  provenance <- !is.na(source) & grepl("^\\s*(#\\s*)?Source column:", source)
  x[provenance] <- source[provenance]
  x
}

# Exported data may carry the original field names, object identifiers and evidence references.
region_source_identifier <- function(x) {
  grepl("(^|[_. ])(uuid|id|key|source|raw|ref|path|file|sha256|hash|version)([_. ]|$)", x, ignore.case = TRUE)
}

public_region_measurement_note <- function(x) {
  if (!is.data.frame(x) && !is.matrix(x)) return(character())
  fields <- colnames(x)
  measured <- if (is.matrix(x)) rep(is.numeric(x), length(fields)) else vapply(x, is.numeric, logical(1))
  fields <- fields[measured & !region_source_identifier(fields)]
  # Explicit physical windows in distance analyses carry their own definitions.
  has_distance <- grepl("[0-9]+[ _]*(µm|μm|um)([^[:alnum:]]|$)", fields, ignore.case = TRUE)
  if (!any(grepl("(^|[ _])(peri|rim|islet_band)([ _]|$)", fields[!has_distance], ignore.case = TRUE))) return(character())
  "Regional measurements use intra for the area within each islet or cluster and peri (0–20 µm) for the area outside its boundary."
}

public_region_table <- function(x) {
  if (!is.data.frame(x) && !is.matrix(x)) return(x)
  original <- colnames(x)
  if (is.null(original)) return(x)
  shown <- original
  display <- !region_source_identifier(original)
  shown[display] <- public_region_text(original[display])
  # A legacy name can coexist with its current equivalent. Keep both original keys in that case.
  collisions <- duplicated(shown) | duplicated(shown, fromLast = TRUE)
  shown[collisions] <- original[collisions]
  colnames(x) <- shown
  if (is.matrix(x)) return(x)

  # These are registered analytical selectors. Their union includes both measured regions.
  codes <- c(islet_core = "intra", islet_band = "peri (0–20 µm)", islet_union = "intra + peri (0–20 µm)",
             peri_islet = "peri (0–20 µm)", islet_20um = "intra + peri (0–20 µm)",
             "islet+20um" = "intra + peri (0–20 µm)", core_peri = "intra + peri (0–20 µm)")
  region_fields <- grepl("(^|[ _])(region|compartment|scope)([ _]|$)|^distance_bin", original, ignore.case = TRUE)
  caption_fields <- grepl("(^|[ _])(metric|feature|group|endpoint|description|measure|label|reason)([ _]|$)",
                          original, ignore.case = TRUE)
  for (i in which(display & (region_fields | caption_fields | tolower(original) == "type"))) {
    if (!is.character(x[[i]]) && !is.factor(x[[i]])) next
    source <- as.character(x[[i]])
    code <- tolower(source)
    known <- !is.na(code) & code %in% names(codes)
    if (tolower(original[i]) == "type" && !any(known)) next
    labels <- if (tolower(original[i]) == "type") source else public_region_text(source)
    if (region_fields[i]) {
      labels[!is.na(code) & code == "band"] <- "peri (0–20 µm)"
      labels[!is.na(code) & code == "union"] <- "intra + peri (0–20 µm)"
    }
    labels[known] <- unname(codes[code[known]])
    if (!identical(labels, source)) {
      x[[i]] <- labels
      # Retain the machine selector when the export actually contains such keys.
      companion <- paste0(original[i], "_source")
      if (any(known) && !(companion %in% names(x))) x[[companion]] <- source
    }
  }
  x
}

write_public_region_csv <- function(x, ...) utils::write.csv(public_region_table(x), ...)
write_public_region_table <- function(x, ...) utils::write.table(public_region_table(x), ...)
