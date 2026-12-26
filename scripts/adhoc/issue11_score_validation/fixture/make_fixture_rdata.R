# Date: 2026-12-25
# Issue: realmarcin/MAK #11 (score validation and failure propagation).
# Purpose: Turn a committed text fixture into the files a MAK run reads: the Rdata file holding
#          expr_data, and the gene and experiment label files. Run at test time; nothing
#          generated is committed.
# Inputs:  $1 text matrix (tab separated, header "ids" then experiment names, one gene per row,
#          NA for missing), $2 output directory.
# Outputs: OUT/<name>.txt (copy), OUT/<name>.Rdata, OUT/<name>_geneids.txt, OUT/<name>_expids.txt.
# Usage:   Rscript --vanilla make_fixture_rdata.R FIXTURE.txt OUT_DIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
src <- args[1]
out <- args[2]
stem <- sub("\\.txt$", "", basename(src))
tab <- read.table(src, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE,
                  na.strings = "NA", quote = "\"")
expr_data <- as.matrix(tab)
storage.mode(expr_data) <- "double"
stopifnot(file.copy(src, file.path(out, paste0(stem, ".txt")), overwrite = TRUE))
save(expr_data, file = file.path(out, paste0(stem, ".Rdata")))
write.table(data.frame(rownames(expr_data)), file.path(out, paste0(stem, "_geneids.txt")),
            sep = "\t", quote = TRUE, col.names = FALSE)
write.table(data.frame(colnames(expr_data)), file.path(out, paste0(stem, "_expids.txt")),
            sep = "\t", quote = TRUE, col.names = FALSE)
cat("fixture", stem, nrow(expr_data), "x", ncol(expr_data), "missing", sum(is.na(expr_data)), "\n")
