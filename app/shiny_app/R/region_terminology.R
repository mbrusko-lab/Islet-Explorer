# Translate legacy analytical region names at the presentation and download boundaries.
public_region_text <- function(x) {
  if (is.null(x)) return(x)
  x <- as.character(x)
  replace_token <- function(text, token, replacement) {
    gsub(paste0("(?<![[:alnum:]])", token, "(?![[:alnum:]])"), replacement, text, perl = TRUE)
  }
  for (pair in list(
    c("Peri regions? band", "Peri region"), c("peri regions? band", "peri region"),
    c("Peri band", "Peri region"), c("peri band", "peri region"),
    c("20 ?[µμ]m band", "20 µm peri region"),
    c("Peri-[Ii]slet band", "Peri region"), c("peri-islet band", "peri region"),
    c("Peri-[Ii]slet", "Peri"), c("peri-islet", "peri"), c("Intra-[Ii]slet", "Intra"), c("intra-islet", "intra"),
    c("Islet core", "Intra region"), c("islet core", "intra region"),
    c("CORES?", "INTRA"), c("Cores", "Intra regions"), c("cores", "intra regions"), c("Core", "Intra"), c("core", "intra"),
    c("RIMS?", "PERI"), c("Rims", "Peri regions"), c("rims", "peri regions"), c("Rim", "Peri"), c("rim", "peri")
  )) x <- replace_token(x, pair[1], pair[2])
  x
}

public_region_table <- function(x) {
  if (!is.data.frame(x) && !is.matrix(x)) return(x)
  if (is.matrix(x)) {
    if (!is.null(colnames(x))) colnames(x) <- public_region_text(colnames(x))
    return(x)
  }
  # Public annotations may carry old region labels alongside raw scientific identifiers.
  region_field <- grepl("region|compartment|metric|feature|group|scope|endpoint|description|measure", names(x), ignore.case = TRUE)
  for (field in names(x)[region_field]) {
    if (is.character(x[[field]]) || is.factor(x[[field]])) x[[field]] <- public_region_text(x[[field]])
  }
  names(x) <- public_region_text(names(x))
  x
}

write_public_region_csv <- function(x, ...) utils::write.csv(public_region_table(x), ...)
write_public_region_table <- function(x, ...) utils::write.table(public_region_table(x), ...)
