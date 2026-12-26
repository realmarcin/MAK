# Date: 2026-12-25, extended 2026-12-26
# Issue: realmarcin/MAK #11 (score validation and failure propagation), and #48, #49, #50.
# Purpose: R methods file for the child-process tests. It sources the real Miner.R and then,
#          depending on the environment, overrides one function so that a failure happens at a
#          known point of a real RunMiner run. No test hook exists in production code: a test
#          selects this file through R_METHODS_PATH.
# Inputs:  environment MAK_ISSUE11_MINER_R (path of the real Miner.R), MAK_ISSUE11_INJECT (the
#          mode, see below) and MAK_ISSUE11_AT (which evaluation of Critp.final, or which
#          rbinom draw, is affected).
#          Modes that use MAK_ISSUE11_AT:
#            score-error    that evaluation raises an R error
#            score-nan      that evaluation returns a vector of NaN
#            score-inf      that evaluation returns a vector of Inf
#            score-huge     that evaluation returns a vector too large for a small Java heap
#            draw-na        that rbinom draw returns NA
#          Modes that choose the evaluation themselves:
#            score-error-full    the first full-criterion score of a candidate raises an R error
#            score-nan-full      the first full-criterion score of a candidate is a vector of NaN
#            score-error-stage2  the first evaluation that can only belong to the second stage of
#                                the main fixture raises an R error
#          Other modes:
#            none           nothing is overridden
#            sparse         nothing fails; FEModel.block reports the block it receives
#            startup-error  load() does nothing, so the data are missing when MAK reads them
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
issue11$fullrun <- 0L
issue11$real <- Critp.final
issue11$block <- function(Ic, Jc) paste0(paste(Ic, collapse = ","), "/", paste(Jc, collapse = ","))
issue11$fired <- function(Ic, Jc) cat("ISSUE11 INJECTION FIRED", issue11$mode, "evaluation", issue11$calls, "block", issue11$block(Ic, Jc), "\n")

Critp.final <- function(Ic, Jc, ...) {
  issue11$calls <- issue11$calls + 1L
  if (is.null(issue11$start)) issue11$start <- issue11$block(Ic, Jc)
  # The full criterion of the main fixture is the only one with a regression part. The argument
  # is read from the call without evaluating the others: the null-data arguments name
  # variables that need not exist, and the real function never touches them.
  isfull <- eval(match.call(expand.dots = FALSE)[["..."]][["ERegindex"]]) != -1
  issue11$fullrun <- if (isfull) issue11$fullrun + 1L else 0L
  candidate <- issue11$block(Ic, Jc) != issue11$start
  at <- issue11$calls == issue11$at
  if (at && issue11$mode == "score-error") {
    issue11$fired(Ic, Jc)
    stop("issue 11 injected scoring error")
  }
  if (at && issue11$mode %in% c("score-nan", "score-inf")) {
    issue11$fired(Ic, Jc)
    x <- rep(if (issue11$mode == "score-nan") NaN else Inf, 10)
    return(list(critvec = x, critvecRaw = x))
  }
  if (at && issue11$mode == "score-huge") {
    issue11$fired(Ic, Jc)
    return(list(critvec = numeric(as.numeric(Sys.getenv("MAK_ISSUE11_SIZE", "12000000"))), critvecRaw = numeric(10)))
  }
  if (!issue11$done && isfull && candidate && issue11$mode %in% c("score-error-full", "score-nan-full")) {
    issue11$done <- TRUE
    issue11$fired(Ic, Jc)
    if (issue11$mode == "score-error-full") stop("issue 11 injected scoring error")
    x <- rep(NaN, 10)
    return(list(critvec = x, critvecRaw = x))
  }
  # In the first stage of the main fixture (s) the preliminary criterion is a different one, and
  # at most five full-criterion scores (the shortlist) follow each other. In the second stage
  # (S) every score uses the full criterion, so eight in a row can only happen there.
  if (!issue11$done && issue11$mode == "score-error-stage2" && issue11$fullrun >= 8L) {
    issue11$done <- TRUE
    issue11$fired(Ic, Jc)
    stop("issue 11 injected scoring error")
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

if (issue11$mode == "startup-error") {
  # MAK loads the data file after this file. With load() doing nothing, expr_data is missing
  # when the Java side reads its dimensions, after R has started and outside the search.
  load <- function(...) {
    cat("ISSUE11 INJECTION FIRED startup-error load skipped\n")
    invisible(NULL)
  }
}
cat("ISSUE11 INJECT FILE LOADED mode", issue11$mode, "at", issue11$at, "\n")
