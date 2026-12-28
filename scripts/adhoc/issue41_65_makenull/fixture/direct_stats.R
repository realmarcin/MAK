# Date: 2026-12-27
# Issue: realmarcin/MAK #41 and #65 (MakeNull never writes zeros for a failed or undefined score).
# Purpose: The direct R calculation the tests compare a null table with: the median and the
#          interquartile range of the values of each table cell, computed outside MAK.
# Inputs:  $1 a tab-separated file, one line per cell: gene size, experiment size, and the
#          values of the cell separated by commas, each in hexadecimal notation (as Java's
#          Double.toHexString writes it), which R reads back exactly. $2 the file to write.
# Outputs: $2, one line per cell: gene size, experiment size, median(values) and IQR(values),
#          tab separated, with 17 significant digits.
# Usage:   Rscript --vanilla direct_stats.R CELLS.tsv STATS.tsv
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
out <- character(0)
for (line in readLines(args[1])) {
  f <- strsplit(line, "\t")[[1]]
  vals <- as.numeric(strsplit(f[3], ",")[[1]])
  out <- c(out, paste(f[1], f[2], sprintf("%.17g", median(vals)), sprintf("%.17g", IQR(vals)), sep = "\t"))
}
writeLines(out, args[2])
