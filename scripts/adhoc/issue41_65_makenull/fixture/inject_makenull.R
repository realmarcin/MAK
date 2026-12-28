# Date: 2026-12-27
# Issue: realmarcin/MAK #41 and #65 (MakeNull never writes zeros for a failed or undefined score).
# Purpose: R methods file for the child-process tests of MakeNull. It sources the real Miner.R
#          and then wraps Critp.final. The wrapper counts the evaluations, records each one
#          (the block, both returned vectors, and whether R's random seed changed) and, on the
#          evaluations a test chooses, raises an R error, puts NaN into one slot of the result
#          or returns vectors of the wrong length. It can also lock a variable, so that an
#          assign from Java fails, and replace median or IQR, so that a summary fails. No test
#          hook exists in production code: a test selects this file through -source.
# Inputs:  environment
#            MAKENULL_TEST_MINER_R  path of the real Miner.R
#            MAKENULL_TEST_LOG      file that gets one line per evaluation of Critp.final
#            MAKENULL_TEST_INJECT   none (default), error, nan, length, or stub
#                                   error   the chosen evaluations raise an R error
#                                   nan     the chosen evaluations return the real result with
#                                           NaN in slot MAKENULL_TEST_SLOT of both vectors
#                                   length  the chosen evaluations return two vectors of length 9
#                                   stub    no evaluation calls the real function: each returns
#                                           zeros with the evaluation number divided by 1000 in
#                                           slot MAKENULL_TEST_SLOT (NaN there on the chosen
#                                           evaluations). For a criterion whose real call
#                                           cannot succeed on the fixture.
#            MAKENULL_TEST_WHEN     which evaluations are chosen:
#                                   all            every evaluation
#                                   calls:7,9-11   evaluations by number; 65- means from 65 on
#                                   cells:3x3:20,4x5:11   the first 20 evaluations of a block of
#                                                  3 genes by 3 experiments, the first 11 of a
#                                                  block of 4 genes by 5 experiments
#            MAKENULL_TEST_SLOT     slot of the vectors, counted from 1 (for nan and stub)
#            MAKENULL_TEST_LOCK     variables to create and lock, separated by commas (Ic, Jc
#                                   or vals): an assign to a locked variable fails
#            MAKENULL_TEST_SUMMARY  median:error, IQR:error, or IQR:two (IQR returns two numbers)
# Outputs: the log named by MAKENULL_TEST_LOG, tab separated: evaluation number, genes,
#          experiments, what happened (real, error, nan, length, stub, or rerror when the real
#          function raised an error itself), the first vector, the second vector, whether the
#          random seed was the same after the evaluation as before it, and R's message for
#          rerror. Marker lines on standard output, each starting with MAKENULL TEST.
# Usage:   java ... DataMining.MakeNull -source inject_makenull.R ... with the environment above.
#          Issue4165MakeNullRuns does this.
local({
  real <- Sys.getenv("MAKENULL_TEST_MINER_R")
  if (!nzchar(real)) stop("MAKENULL_TEST_MINER_R is not set")
  source(real)
})
mnt <- new.env()
mnt$log <- Sys.getenv("MAKENULL_TEST_LOG")
if (!nzchar(mnt$log)) stop("MAKENULL_TEST_LOG is not set")
mnt$mode <- Sys.getenv("MAKENULL_TEST_INJECT", "none")
mnt$when <- Sys.getenv("MAKENULL_TEST_WHEN", "")
mnt$slot <- as.integer(Sys.getenv("MAKENULL_TEST_SLOT", "0"))
mnt$calls <- 0L
mnt$seen <- list()
mnt$real <- Critp.final
mnt$fmt <- function(x) paste(sprintf("%.17g", x), collapse = ",")
mnt$seed <- function() if (exists(".Random.seed", envir = globalenv())) paste(get(".Random.seed", envir = globalenv()), collapse = ".") else "none"
mnt$write <- function(Ic, Jc, what, v1, v2, same, msg) {
  cat(mnt$calls, paste(Ic, collapse = ","), paste(Jc, collapse = ","), what, v1, v2, same, msg, sep = "\t", file = mnt$log, append = TRUE)
  cat("\n", file = mnt$log, append = TRUE)
}
# whether this evaluation is one the test chose
mnt$chosen <- function(Ic, Jc) {
  w <- mnt$when
  if (w == "all") return(TRUE)
  if (startsWith(w, "calls:")) {
    for (part in strsplit(sub("^calls:", "", w), ",")[[1]]) {
      if (grepl("-$", part)) {
        if (mnt$calls >= as.integer(sub("-$", "", part))) return(TRUE)
      } else if (grepl("-", part)) {
        r <- as.integer(strsplit(part, "-")[[1]])
        if (mnt$calls >= r[1] && mnt$calls <= r[2]) return(TRUE)
      } else if (mnt$calls == as.integer(part)) return(TRUE)
    }
    return(FALSE)
  }
  if (startsWith(w, "cells:")) {
    cell <- paste0(length(Ic), "x", length(Jc))
    n <- if (is.null(mnt$seen[[cell]])) 1L else mnt$seen[[cell]] + 1L
    mnt$seen[[cell]] <- n
    for (part in strsplit(sub("^cells:", "", w), ",")[[1]]) {
      f <- strsplit(part, ":")[[1]]
      if (f[1] == cell && n <= as.integer(f[2])) return(TRUE)
    }
    return(FALSE)
  }
  FALSE
}

Critp.final <- function(Ic, Jc, ...) {
  mnt$calls <- mnt$calls + 1L
  chosen <- mnt$mode != "none" && mnt$chosen(Ic, Jc)
  block <- paste0(paste(Ic, collapse = ","), "/", paste(Jc, collapse = ","))
  if (chosen && mnt$mode == "error") {
    cat("MAKENULL TEST INJECTION FIRED error evaluation", mnt$calls, "block", block, "\n")
    mnt$write(Ic, Jc, "error", "", "", "TRUE", "")
    stop("issue 41 and 65 injected scoring error")
  }
  if (chosen && mnt$mode == "length") {
    cat("MAKENULL TEST INJECTION FIRED length evaluation", mnt$calls, "block", block, "\n")
    mnt$write(Ic, Jc, "length", mnt$fmt(numeric(9)), mnt$fmt(numeric(9)), "TRUE", "")
    return(list(critvec = numeric(9), critvecRaw = numeric(9)))
  }
  if (mnt$mode == "stub") {
    x <- numeric(10)
    x[mnt$slot] <- if (chosen) NaN else mnt$calls / 1000
    if (chosen) cat("MAKENULL TEST INJECTION FIRED stub nan evaluation", mnt$calls, "block", block, "\n")
    mnt$write(Ic, Jc, if (chosen) "nan" else "stub", mnt$fmt(x), mnt$fmt(x), "TRUE", "")
    return(list(critvec = x, critvecRaw = x))
  }
  before <- mnt$seed()
  res <- tryCatch(mnt$real(Ic, Jc, ...), error = function(e) e)
  same <- before == mnt$seed()
  if (inherits(res, "error")) {
    mnt$write(Ic, Jc, "rerror", "", "", same, gsub("[\r\n\t]+", " ", conditionMessage(res)))
    stop(res)
  }
  if (chosen && mnt$mode == "nan") {
    cat("MAKENULL TEST INJECTION FIRED nan evaluation", mnt$calls, "block", block, "\n")
    res[[1]][mnt$slot] <- NaN
    res[[2]][mnt$slot] <- NaN
    mnt$write(Ic, Jc, "nan", mnt$fmt(res[[1]]), mnt$fmt(res[[2]]), same, "")
    return(res)
  }
  mnt$write(Ic, Jc, "real", mnt$fmt(res[[1]]), mnt$fmt(res[[2]]), same, "")
  res
}

if (nzchar(Sys.getenv("MAKENULL_TEST_LOCK"))) {
  for (v in strsplit(Sys.getenv("MAKENULL_TEST_LOCK"), ",")[[1]]) {
    assign(v, -1L, envir = globalenv())
    lockBinding(v, globalenv())
  }
  cat("MAKENULL TEST LOCKED", Sys.getenv("MAKENULL_TEST_LOCK"), "\n")
}
if (Sys.getenv("MAKENULL_TEST_SUMMARY") == "median:error") {
  median <- function(...) stop("issue 41 and 65 injected summary error")
}
if (Sys.getenv("MAKENULL_TEST_SUMMARY") == "IQR:error") {
  IQR <- function(...) stop("issue 41 and 65 injected summary error")
}
if (Sys.getenv("MAKENULL_TEST_SUMMARY") == "IQR:two") {
  IQR <- function(...) c(1, 2)
}
cat("MAKENULL TEST INJECT FILE LOADED mode", mnt$mode, "when", mnt$when, "slot", mnt$slot, "summary", Sys.getenv("MAKENULL_TEST_SUMMARY", "none"), "\n")
