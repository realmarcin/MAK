# Date: 2026-12-27, extended 2026-12-28
# Issue: realmarcin/MAK #41 and #65 (MakeNull never writes zeros for a failed or undefined score),
#        and the review finding #104.
# Purpose: The direct R calculation the tests compare a null table with: the median and the
#          interquartile range of the values of each table cell, computed outside MAK. With a
#          sample count it also computes what the mean and SD code of MakeNull computes: the
#          sum of the absolute values over that count, and the root of the summed squared
#          distances from that over the count less one.
# Inputs:  $1 a tab-separated file, one line per cell: gene size, experiment size, and the
#          values of the cell separated by commas, each in hexadecimal notation (as Java's
#          Double.toHexString writes it), which R reads back exactly. $2 the file to write.
#          $3 optional: the sample count.
# Outputs: $2, one line per cell: gene size, experiment size, median(values) and IQR(values),
#          and with a sample count the two further numbers, tab separated, with 17
#          significant digits.
# Usage:   Rscript --vanilla direct_stats.R CELLS.tsv STATS.tsv [SAMPLES]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(2, 3))
out <- character(0)
for (line in readLines(args[1])) {
  f <- strsplit(line, "\t")[[1]]
  vals <- as.numeric(strsplit(f[3], ",")[[1]])
  nums <- c(median(vals), IQR(vals))
  if (length(args) == 3) {
    n <- as.numeric(args[3])
    m <- sum(abs(vals)) / n
    nums <- c(nums, m, sqrt(sum((vals - m)^2) / (n - 1)))
  }
  out <- c(out, paste(c(f[1], f[2], sprintf("%.17g", nums)), collapse = "\t"))
}
writeLines(out, args[2])
