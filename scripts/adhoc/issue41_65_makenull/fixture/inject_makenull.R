# Date: 2026-12-27, extended 2026-12-28
# Issue: realmarcin/MAK #41 and #65 (MakeNull never writes zeros for a failed or undefined score),
#        and the review findings #94, #95, #104, #105, #106 and #110.
# Purpose: R methods file for the child-process tests of MakeNull. It sources the real Miner.R
#          and then wraps Critp.final. The wrapper counts the evaluations, records each one
#          (the block, both returned vectors, whether R's random seed changed, and the
#          arguments that tell one criterion from another) and, on the evaluations a test
#          chooses, makes the evaluation fail or return a result of another shape. It can also
#          lock a variable, so that an assign from Java fails, and replace median or IQR, so
#          that a summary fails or returns something that is not one finite plain number. No
#          test hook exists in production code: a test selects this file through -source.
# Inputs:  environment
#            MAKENULL_TEST_MINER_R  path of the real Miner.R
#            MAKENULL_TEST_LOG      file that gets one line per evaluation of Critp.final
#            MAKENULL_TEST_INJECT   what the chosen evaluations do; none by default
#                                   error      raise an R error
#                                   nan        the real result with NaN in slot
#                                              MAKENULL_TEST_SLOT of both vectors
#                                   nanother   the same, recorded under its own name: for a
#                                              slot that does not enter the combined value
#                                   inf        the real result with Inf in that slot
#                                   nanlock    as nan, and nullRegData is locked from then on,
#                                              so that clearing it for the next block fails
#                                   length     two vectors of length 9
#                                   null       NULL
#                                   vector     a bare numeric vector of length 10
#                                   dataframe  a data frame of two numeric columns of length 10
#                                   listdim    the list of two vectors with a dim attribute
#                                   listclass  the list of two vectors with a class attribute
#                                   partdim    a list whose first vector is a 1 by 10 matrix
#                                   partclass  a list whose first vector has a class attribute
#                                   int        two integer vectors, 2 in the slot, 0 elsewhere
#                                   intna      two integer vectors, NA in the slot, 0 elsewhere
#                                   stub       no evaluation calls the real function: each
#                                              returns zeros with the evaluation number divided
#                                              by 1000 in the slot (NaN there on the chosen
#                                              evaluations). For a criterion whose real call
#                                              cannot succeed on the fixture.
#            MAKENULL_TEST_WHEN     which evaluations are chosen:
#                                   all            every evaluation
#                                   calls:7,9-11   evaluations by number; 65- means from 65 on
#                                   cells:3x3:20,4x5:11   the first 20 evaluations of a block of
#                                                  3 genes by 3 experiments, the first 11 of a
#                                                  block of 4 genes by 5 experiments
#                                   blocks:7       every evaluation of the 7th block. Evaluations
#                                                  that follow each other with the same block
#                                                  are one block, however often it is asked for.
#                                   args:ERegindex=2,ARCind=-1   every evaluation whose
#                                                  recorded arguments hold each of these fields
#                                                  (name=value, separated by commas; a field is
#                                                  compared whole, so ERegindex=2 is not
#                                                  ERegindex=20). All fourteen fields select
#                                                  one criterion.
#                                   argsblock:ERegindex=2:7   every evaluation of the 7th block
#                                                  among the evaluations with these fields
#            MAKENULL_TEST_SLOT     slot of the vectors, counted from 1
#            MAKENULL_TEST_INJECT_B, MAKENULL_TEST_WHEN_B   a second rule of the same kind, with
#                                   the same slot; the first rule wins where both choose
#            MAKENULL_TEST_LOCK     variables to create and lock, separated by commas (Ic, Jc,
#                                   vals or nullRegData): an assign to a locked variable fails
#            MAKENULL_TEST_SUMMARY  median or IQR, a colon, and what it does instead:
#                                   error (raises an R error), two (two numbers), na (NA),
#                                   nan (NaN), inf (Inf), intna (an integer NA), matrix (a 1 by
#                                   1 matrix), classed (a number with a class attribute)
# Outputs: the log named by MAKENULL_TEST_LOG, tab separated: evaluation number, genes,
#          experiments, what happened (real, or the name of what was injected, or rerror when
#          the real function raised an error itself), the first vector, the second vector,
#          whether the random seed was the same after the evaluation as before it, R's message
#          for rerror, and the scalar arguments of the call that select the criterion.
#          Marker lines on standard output, each starting with MAKENULL TEST.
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
mnt$modeB <- Sys.getenv("MAKENULL_TEST_INJECT_B", "none")
mnt$whenB <- Sys.getenv("MAKENULL_TEST_WHEN_B", "")
mnt$slot <- as.integer(Sys.getenv("MAKENULL_TEST_SLOT", "0"))
mnt$calls <- 0L
mnt$seen <- list()
mnt$lastblock <- ""
mnt$blocks <- 0L
mnt$lastblockby <- list()
mnt$blocksby <- list()
mnt$real <- Critp.final
mnt$fmt <- function(x) paste(sprintf("%.17g", x), collapse = ",")
mnt$seed <- function() if (exists(".Random.seed", envir = globalenv())) paste(get(".Random.seed", envir = globalenv()), collapse = ".") else "none"
mnt$write <- function(Ic, Jc, what, v1, v2, same, msg, args) {
  cat(mnt$calls, paste(Ic, collapse = ","), paste(Jc, collapse = ","), what, v1, v2, same, msg, args, sep = "\t", file = mnt$log, append = TRUE)
  cat("\n", file = mnt$log, append = TRUE)
}
# the scalar arguments that select the criterion, as name=value
mnt$names <- c("ECindex", "ERegindex", "KendARCind", "Corindex", "Eucindex", "Spearindex", "UseExprMean", "MeanARCind", "ARCind", "RegARCind", "BinaryARCind", "InterI", "Invert", "meanOnly")
mnt$args <- function(dots) paste(vapply(mnt$names, function(n) paste0(n, "=", if (is.null(dots[[n]])) "missing" else paste(eval(dots[[n]]), collapse = " ")), ""), collapse = ",")
# whether the recorded arguments hold every field of a rule, each compared whole
mnt$fields <- function(rule, args) all(strsplit(rule, ",", fixed = TRUE)[[1]] %in% strsplit(args, ",", fixed = TRUE)[[1]])
# whether a rule chooses this evaluation; st holds what is known about it
mnt$chosen <- function(w, st) {
  if (w == "all") return(TRUE)
  if (startsWith(w, "calls:")) {
    for (part in strsplit(sub("^calls:", "", w), ",")[[1]]) {
      if (grepl("-$", part)) {
        if (st$call >= as.integer(sub("-$", "", part))) return(TRUE)
      } else if (grepl("-", part)) {
        r <- as.integer(strsplit(part, "-")[[1]])
        if (st$call >= r[1] && st$call <= r[2]) return(TRUE)
      } else if (st$call == as.integer(part)) return(TRUE)
    }
    return(FALSE)
  }
  if (startsWith(w, "cells:")) {
    for (part in strsplit(sub("^cells:", "", w), ",")[[1]]) {
      f <- strsplit(part, ":")[[1]]
      if (f[1] == st$cell && st$incell <= as.integer(f[2])) return(TRUE)
    }
    return(FALSE)
  }
  if (startsWith(w, "blocks:")) return(st$block %in% as.integer(strsplit(sub("^blocks:", "", w), ",")[[1]]))
  if (startsWith(w, "argsblock:")) {
    f <- strsplit(sub("^argsblock:", "", w), ":")[[1]]
    return(mnt$fields(f[1], st$args) && st$blockby == as.integer(f[2]))
  }
  if (startsWith(w, "args:")) return(mnt$fields(sub("^args:", "", w), st$args))
  FALSE
}

Critp.final <- function(Ic, Jc, ...) {
  mnt$calls <- mnt$calls + 1L
  block <- paste0(paste(Ic, collapse = ","), "/", paste(Jc, collapse = ","))
  args <- mnt$args(match.call(expand.dots = FALSE)[["..."]])
  cell <- paste0(length(Ic), "x", length(Jc))
  mnt$seen[[cell]] <- if (is.null(mnt$seen[[cell]])) 1L else mnt$seen[[cell]] + 1L
  if (block != mnt$lastblock) mnt$blocks <- mnt$blocks + 1L
  mnt$lastblock <- block
  if (is.null(mnt$blocksby[[args]])) { mnt$blocksby[[args]] <- 0L; mnt$lastblockby[[args]] <- "" }
  if (block != mnt$lastblockby[[args]]) mnt$blocksby[[args]] <- mnt$blocksby[[args]] + 1L
  mnt$lastblockby[[args]] <- block
  st <- list(call = mnt$calls, cell = cell, incell = mnt$seen[[cell]], block = mnt$blocks, args = args, blockby = mnt$blocksby[[args]])
  mode <- "none"
  if (mnt$mode != "none" && mnt$chosen(mnt$when, st)) mode <- mnt$mode
  else if (mnt$modeB != "none" && mnt$chosen(mnt$whenB, st)) mode <- mnt$modeB
  chosen <- mode != "none"
  fired <- function() cat("MAKENULL TEST INJECTION FIRED", mode, "evaluation", mnt$calls, "block", block, "\n")
  if (mnt$mode == "stub") {
    x <- numeric(10)
    x[mnt$slot] <- if (chosen) NaN else mnt$calls / 1000
    if (chosen) fired()
    mnt$write(Ic, Jc, if (chosen) "nan" else "stub", mnt$fmt(x), mnt$fmt(x), "TRUE", "", args)
    return(list(critvec = x, critvecRaw = x))
  }
  if (mode == "error") {
    fired()
    mnt$write(Ic, Jc, "error", "", "", "TRUE", "", args)
    stop("issue 41 and 65 injected scoring error")
  }
  # results of another shape, made without the real function
  shaped <- NULL
  v <- numeric(10)
  if (mode == "length") shaped <- list(critvec = numeric(9), critvecRaw = numeric(9))
  if (mode == "vector") shaped <- v
  if (mode == "dataframe") shaped <- data.frame(critvec = v, critvecRaw = v)
  if (mode == "listdim") { shaped <- list(v, v); dim(shaped) <- c(1L, 2L) }
  if (mode == "listclass") shaped <- structure(list(critvec = v, critvecRaw = v), class = "makenulltest")
  if (mode == "partdim") shaped <- list(critvec = matrix(v, nrow = 1), critvecRaw = v)
  if (mode == "partclass") shaped <- list(critvec = structure(v, class = "makenulltest"), critvecRaw = v)
  if (mode %in% c("int", "intna")) {
    x <- integer(10)
    x[mnt$slot] <- if (mode == "int") 2L else NA_integer_
    shaped <- list(critvec = x, critvecRaw = x)
  }
  if (mode == "null" || !is.null(shaped)) {
    fired()
    listed <- mode %in% c("length", "int", "intna")
    mnt$write(Ic, Jc, mode, if (listed) mnt$fmt(shaped[[1]]) else "", if (listed) mnt$fmt(shaped[[2]]) else "", "TRUE", "", args)
    return(shaped)
  }
  before <- mnt$seed()
  res <- tryCatch(mnt$real(Ic, Jc, ...), error = function(e) e)
  same <- before == mnt$seed()
  if (inherits(res, "error")) {
    mnt$write(Ic, Jc, "rerror", "", "", same, gsub("[\r\n\t]+", " ", conditionMessage(res)), args)
    stop(res)
  }
  if (mode %in% c("nan", "nanother", "inf", "nanlock")) {
    fired()
    res[[1]][mnt$slot] <- if (mode == "inf") Inf else NaN
    res[[2]][mnt$slot] <- if (mode == "inf") Inf else NaN
    if (mode == "nanlock") {
      if (!exists("nullRegData", envir = globalenv(), inherits = FALSE)) assign("nullRegData", NULL, envir = globalenv())
      lockBinding("nullRegData", globalenv())
      cat("MAKENULL TEST LOCKED nullRegData at evaluation", mnt$calls, "\n")
    }
    mnt$write(Ic, Jc, mode, mnt$fmt(res[[1]]), mnt$fmt(res[[2]]), same, "", args)
    return(res)
  }
  mnt$write(Ic, Jc, "real", mnt$fmt(res[[1]]), mnt$fmt(res[[2]]), same, "", args)
  res
}

if (nzchar(Sys.getenv("MAKENULL_TEST_LOCK"))) {
  for (v in strsplit(Sys.getenv("MAKENULL_TEST_LOCK"), ",")[[1]]) {
    assign(v, -1L, envir = globalenv())
    lockBinding(v, globalenv())
  }
  cat("MAKENULL TEST LOCKED", Sys.getenv("MAKENULL_TEST_LOCK"), "\n")
}
local({
  s <- strsplit(Sys.getenv("MAKENULL_TEST_SUMMARY"), ":")[[1]]
  if (length(s) == 2) {
    f <- switch(s[2],
      error = function(...) stop("issue 41 and 65 injected summary error"),
      two = function(...) c(1, 2),
      na = function(...) NA_real_,
      nan = function(...) NaN,
      inf = function(...) Inf,
      intna = function(...) NA_integer_,
      matrix = function(...) matrix(1.5, 1, 1),
      classed = function(...) structure(1.5, class = "makenulltest"),
      stop("unknown MAKENULL_TEST_SUMMARY"))
    stopifnot(s[1] %in% c("median", "IQR"))
    assign(s[1], f, envir = globalenv())
  }
})
cat("MAKENULL TEST INJECT FILE LOADED mode", mnt$mode, "when", mnt$when, "second", mnt$modeB, "when", mnt$whenB, "slot", mnt$slot, "summary", Sys.getenv("MAKENULL_TEST_SUMMARY", "none"), "\n")
