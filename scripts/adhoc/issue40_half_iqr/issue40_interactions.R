# Date: 2026-12-31
# Issue: realmarcin/MAK #40 (the scale of the null tables is half the interquartile range).
# Purpose: R methods file for blocks that are scored with an interaction table. Critp.final compares the whole
#          vector useNull in a condition for the interactions, which is an error in R 4.3 and later. This file
#          sources the Miner.R under test and hands it one value, that all places have in a run with a single criterion.
#          The data of these tests have no interactions, so it also makes a table of them, interact_data.
#          Nothing else is changed: the calibration is that of Miner.R. MAK takes this file through R_METHODS_PATH.
# Inputs:  environment ISSUE40_MINER_R (the Miner.R under test)
# Outputs: none
local(source(Sys.getenv("ISSUE40_MINER_R")))
interact_data <- outer(1:200, 1:200, function(x, y) ((x * y) %% 7) / 10)
issue40 <- new.env()
issue40$real <- Critp.final
Critp.final <- function(..., useNull) {
  stopifnot(length(unique(useNull)) == 1)
  issue40$real(..., useNull = useNull[1])
}
