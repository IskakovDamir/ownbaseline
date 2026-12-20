# The authors' CytoTRACE function on chunks written by compare.py. Usage:
#   Rscript --vanilla run_r.R <CytoTRACE.R of 0.3.3> <private library> <chunk folder> <chunk name> ...
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(a[2], .libPaths()))
source(a[1])
for (name in a[-(1:3)]) {
  f <- file.path(a[3], name)
  d <- readBin(paste0(f, ".dim"), "integer", 3)                       # genes, cells, stored values
  i <- readBin(paste0(f, ".i"), "integer", d[3]); p <- readBin(paste0(f, ".p"), "integer", d[2] + 1)
  x <- readBin(paste0(f, ".x"), "double", d[3])
  mat <- matrix(0, d[1], d[2], dimnames = list(readLines(paste0(f, ".genes")), paste0("c", seq_len(d[2]))))
  mat[cbind(i + 1, rep(seq_len(d[2]), diff(p)))] <- x
  t0 <- Sys.time()
  r <- suppressWarnings(suppressMessages(CytoTRACE(mat, enableFast = FALSE)))
  write.csv(data.frame(cytotrace = r$CytoTRACE, rank = r$CytoTRACErank, gcs = r$GCS, counts = r$Counts),
            paste0(f, ".r.csv"), row.names = FALSE)
  writeLines(names(r$gcsGenes)[1:200], paste0(f, ".r.genes"))
  cat(name, "max count", max(mat), "seconds", round(as.numeric(Sys.time() - t0, units = "secs"), 1), "\n")
}
