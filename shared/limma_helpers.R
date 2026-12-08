clean_quoted <- function(x) {
  x <- trimws(x)
  sub('^"(.*)"$', '\\1', x)
}

extract_series_field <- function(lines, prefix) {
  hit <- grep(paste0("^", prefix, "\\t"), lines, value = TRUE)
  if (length(hit) != 1) stop("Expected exactly one GEO metadata line for ", prefix)
  clean_quoted(strsplit(hit, "\\t", fixed = FALSE)[[1]][-1])
}

collapse_rows_mean <- function(mat, groups) {
  summed <- rowsum(mat, group = groups, reorder = FALSE, na.rm = TRUE)
  counts <- as.numeric(table(factor(groups, levels = rownames(summed))))
  swept <- sweep(summed, 1, counts, "/")
  swept
}

