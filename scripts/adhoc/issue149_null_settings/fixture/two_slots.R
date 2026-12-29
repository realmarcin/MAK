# Date: 2026-12-29
# Issue: realmarcin/MAK #148 (one rule for the value of a sample on both paths of MakeNull);
#        #157 (a limit above 20 redraws for a criterion that R scores).
# Purpose: R methods file for the tests of that issue. It sources the real Miner.R and wraps
#          Critp.final so that the raw criteria of a block have values in slots that the real
#          function leaves at zero. No criterion that can be passed today gives such values,
#          and the two rules of before differ only for them. The values depend on the block
#          alone, so the same block has the same raw criteria on both paths.
# Inputs:  environment: ISSUE149_MINER_R path of the real Miner.R; ISSUE149_SLOTS the slots to
#          fill, counted from 1 and separated by commas.
#          Or, in place of the slots, ISSUE149_FAILS: nan or error, a colon and a number k. A
#          block whose gene and experiment numbers add up to a multiple of k then has no
#          score: its raw criteria are NaN, or R raises an error. That is about one in k.
# Outputs: Critp.final in the global environment.
# Usage:   MakeNull -source two_slots.R ..., started by Issue149NullSettings.
source(Sys.getenv("ISSUE149_MINER_R"))
issue149 <- new.env()
issue149$real <- Critp.final
issue149$fails <- strsplit(Sys.getenv("ISSUE149_FAILS"), ":", fixed = TRUE)[[1]]
issue149$slots <- as.integer(strsplit(Sys.getenv("ISSUE149_SLOTS"), ",", fixed = TRUE)[[1]])
if (length(issue149$fails) == 0) {
  stopifnot(length(issue149$slots) > 0, !anyNA(issue149$slots))
} else {
  stopifnot(length(issue149$fails) == 2, issue149$fails[1] %in% c("nan", "error"), length(issue149$slots) == 0)
}
Critp.final <- function(Ic, Jc, ...) {
  if (length(issue149$fails) == 2 && (sum(Ic) + sum(Jc)) %% as.integer(issue149$fails[2]) == 0) {
    if (issue149$fails[1] == "error") stop("issue 149 block without a score")
    return(lapply(issue149$real(Ic, Jc, ...), function(v) replace(v, seq_along(v), NaN)))
  }
  res <- issue149$real(Ic, Jc, ...)
  for (k in issue149$slots) for (v in 1:2) res[[v]][k] <- (sum(Ic) + k * sum(Jc)) / 64
  res
}
