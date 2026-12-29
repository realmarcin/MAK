# Date: 2026-12-29
# Issue: realmarcin/MAK #148 (one rule for the value of a sample on both paths of MakeNull).
# Purpose: R methods file for the tests of that issue. It sources the real Miner.R and wraps
#          Critp.final so that the raw criteria of a block have values in slots that the real
#          function leaves at zero. No criterion that can be passed today gives such values,
#          and the two rules of before differ only for them. The values depend on the block
#          alone, so the same block has the same raw criteria on both paths.
# Inputs:  environment: ISSUE149_MINER_R path of the real Miner.R; ISSUE149_SLOTS the slots to
#          fill, counted from 1 and separated by commas.
# Outputs: Critp.final in the global environment.
# Usage:   MakeNull -source two_slots.R ..., started by Issue149NullSettings.
source(Sys.getenv("ISSUE149_MINER_R"))
issue149 <- new.env()
issue149$real <- Critp.final
issue149$slots <- as.integer(strsplit(Sys.getenv("ISSUE149_SLOTS"), ",", fixed = TRUE)[[1]])
stopifnot(length(issue149$slots) > 0, !anyNA(issue149$slots))
Critp.final <- function(Ic, Jc, ...) {
  res <- issue149$real(Ic, Jc, ...)
  for (k in issue149$slots) for (v in 1:2) res[[v]][k] <- (sum(Ic) + k * sum(Jc)) / 64
  res
}
