# Date: 2026-12-25
# Issue: realmarcin/MAK #11 (score validation and failure propagation).
# Purpose: R methods file for the child-process tests. It sources the real Miner.R and then,
#          depending on the environment, overrides one function so that a failure happens at a
#          known point of a real RunMiner run. No test hook exists in production code: a test
#          selects this file through R_METHODS_PATH.
# Inputs:  environment MAK_ISSUE11_MINER_R (path of the real Miner.R), MAK_ISSUE11_INJECT
#          (none, score-error, score-error-full, score-nan, draw-na or sparse) and
#          MAK_ISSUE11_AT (which evaluation of Critp.final, or which rbinom draw, is affected;
#          score-error-full ignores it and fails the first full-criterion score of a candidate).
# Outputs: marker lines on standard output, each starting with ISSUE11, so that a test can
#          prove the override was loaded and fired.
# Usage:   name this file as R_METHODS_PATH in the parameter file of a RunMiner run and set
#          the environment variables above. Issue11ChildRuns does both.
local({
  real <- Sys.getenv("MAK_ISSUE11_MINER_R")
  if (!nzchar(real)) stop("MAK_ISSUE11_MINER_R is not set")
  source(real)
})
issue11 <- new.env()
issue11$mode <- Sys.getenv("MAK_ISSUE11_INJECT", "none")
issue11$at <- as.integer(Sys.getenv("MAK_ISSUE11_AT", "0"))
issue11$calls <- 0L
issue11$draws <- 0L
issue11$done <- FALSE
issue11$start <- NULL
issue11$real <- Critp.final
issue11$block <- function(Ic, Jc) paste0(paste(Ic, collapse = ","), "/", paste(Jc, collapse = ","))

Critp.final <- function(Ic, Jc, ...) {
  issue11$calls <- issue11$calls + 1L
  if (is.null(issue11$start)) issue11$start <- issue11$block(Ic, Jc)
  # The full criterion of the main fixture is the only one with a regression part. The argument
  # is read from the call without evaluating the others: the null-data arguments name
  # variables that need not exist, and the real function never touches them.
  if (issue11$mode == "score-error-full" && !issue11$done &&
      eval(match.call(expand.dots = FALSE)[["..."]][["ERegindex"]]) != -1 &&
      issue11$block(Ic, Jc) != issue11$start) {
    issue11$done <- TRUE
    cat("ISSUE11 INJECTION FIRED score-error-full evaluation", issue11$calls, "block", issue11$block(Ic, Jc), "\n")
    stop("issue 11 injected scoring error")
  }
  if (issue11$calls == issue11$at && issue11$mode == "score-error") {
    cat("ISSUE11 INJECTION FIRED score-error evaluation", issue11$calls, "block", issue11$block(Ic, Jc), "\n")
    stop("issue 11 injected scoring error")
  }
  if (issue11$calls == issue11$at && issue11$mode == "score-nan") {
    cat("ISSUE11 INJECTION FIRED score-nan evaluation", issue11$calls, "block", issue11$block(Ic, Jc), "\n")
    x <- rep(NaN, 10)
    return(list(critvec = x, critvecRaw = x))
  }
  issue11$real(Ic, Jc, ...)
}

if (issue11$mode == "draw-na") {
  rbinom <- function(n, size, prob) {
    issue11$draws <- issue11$draws + 1L
    if (issue11$draws == issue11$at) {
      cat("ISSUE11 INJECTION FIRED draw-na draw", issue11$draws, "\n")
      return(NA_integer_)
    }
    stats::rbinom(n, size, prob)
  }
}

if (issue11$mode == "sparse") {
  # no failure is injected here: this only shows that the real call reaches FEModel.block and
  # which experiments it receives
  issue11$fem <- FEModel.block
  FEModel.block <- function(data, Ii, Jj, ...) {
    cat("ISSUE11 INJECTION FIRED sparse FEModel.block block", issue11$block(Ii, Jj), "\n")
    issue11$fem(data, Ii, Jj, ...)
  }
}
cat("ISSUE11 INJECT FILE LOADED mode", issue11$mode, "at", issue11$at, "\n")
