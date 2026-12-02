library(GCMSbenchmark)
read_exports <- getFromNamespace("read_mzmine_exports", "GCMSbenchmark")
out <- tempfile()
dir.create(out)
files <- c("sample_a.cdf", "sample_b.cdf")
group_file <- file.path(out, "aligned_quant.csv")
group_table <- data.frame("row ID" = c(1L, 2L), "sample_a.cdf Peak area" = c(10, 4),
                          "sample_b.cdf Peak area" = c(9, 0), check.names = FALSE)
utils::write.csv(group_table, group_file, row.names = FALSE)
for (i in seq_along(files)) {
  id <- if (i == 1L) c(2L, 1L) else 1L
  table <- data.frame("row ID" = id, "row m/z" = 44L + i, "row retention time" = id,
                      check.names = FALSE)
  table[[paste(files[i], "Peak area")]] <- group_table[[i + 1L]][id]
  utils::write.csv(table, file.path(out, paste0(i, "_quant.csv")), row.names = FALSE)
  spectra <- unlist(lapply(id, function(k)
    c("BEGIN IONS", paste0("FEATURE_ID=", k), paste(i + 44L, 100), "END IONS")))
  writeLines(spectra, file.path(out, paste0(i, ".mgf")))
}
rec <- read_exports(out, files, files, aligned = FALSE, group_table = group_file)
stopifnot(rec$shared == 2L, identical(rec$peaks$group, c("2", "1", "1")),
          identical(rec$peaks$area, c(4, 10, 9)),
          identical(vapply(rec$spectra, function(s) s[1, 1], 0), c(45, 45, 46)))
group_table[2L, 2L] <- 5
utils::write.csv(group_table, group_file, row.names = FALSE)
stopifnot(inherits(try(read_exports(out, files, files, FALSE, group_file), silent = TRUE), "try-error"))
