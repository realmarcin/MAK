# Date: 2026-12-28
# Issue: realmarcin/MAK #54 (checked output files and the failure report of the miners).
# Purpose: R methods file for the child-process tests of this issue. It sources the real
#          Miner.R and wraps Critp.final, so that something happens at a known evaluation of a
#          real run: an R error, an R error whose text holds semicolons, or the output
#          directory of the run is made read-only or removed while the search goes on. Every
#          evaluation is counted and passed on to the real function unless the mode raises an
#          error. No test hook exists in production code: a test selects this file through
#          R_METHODS_PATH.
# Inputs:  environment MAK_ISSUE54_MINER_R (path of the real Miner.R), MAK_ISSUE54_INJECT (the
#          mode), MAK_ISSUE54_AT (which evaluation of Critp.final is affected) and, for the two
#          modes that touch it, MAK_ISSUE54_OUTDIR (the output directory of the run).
#          Modes:
#            none                    nothing happens
#            score-error             that evaluation raises an R error
#            score-error-semicolon   that evaluation raises an R error with semicolons in its text
#            outdir-readonly         at that evaluation the output directory is made read-only
#            outdir-removed          at that evaluation the output directory is removed
# Outputs: marker lines on standard output, each starting with ISSUE54: one when the file is
#          loaded, one for each evaluation with its number, and one when the mode fired.
# Usage:   name this file as R_METHODS_PATH in the parameter file of a run and set the
#          environment variables above. Issue54OutputRuns does both.
local({
  real <- Sys.getenv("MAK_ISSUE54_MINER_R")
  if (!nzchar(real)) stop("MAK_ISSUE54_MINER_R is not set")
  source(real)
})
issue54 <- new.env()
issue54$mode <- Sys.getenv("MAK_ISSUE54_INJECT", "none")
issue54$at <- as.integer(Sys.getenv("MAK_ISSUE54_AT", "0"))
issue54$outdir <- Sys.getenv("MAK_ISSUE54_OUTDIR", "")
issue54$calls <- 0L
issue54$real <- Critp.final
issue54$block <- function(Ic, Jc) paste0(paste(Ic, collapse = ","), "/", paste(Jc, collapse = ","))

Critp.final <- function(Ic, Jc, ...) {
  issue54$calls <- issue54$calls + 1L
  cat("ISSUE54 EVALUATION", issue54$calls, "\n")
  if (issue54$calls == issue54$at && issue54$mode != "none") {
    cat("ISSUE54 INJECTION FIRED", issue54$mode, "evaluation", issue54$calls, "block", issue54$block(Ic, Jc), "\n")
    if (issue54$mode == "score-error") stop("issue 54 injected scoring error")
    if (issue54$mode == "score-error-semicolon") stop("issue 54 injected error; with a semicolon; and a second one")
    if (issue54$mode %in% c("outdir-readonly", "outdir-removed")) {
      if (!nzchar(issue54$outdir) || !dir.exists(issue54$outdir)) stop("MAK_ISSUE54_OUTDIR is not a directory")
      if (issue54$mode == "outdir-readonly") Sys.chmod(issue54$outdir, "555")
      else unlink(issue54$outdir, recursive = TRUE)
    }
  }
  issue54$real(Ic, Jc, ...)
}
cat("ISSUE54 INJECT FILE LOADED mode", issue54$mode, "at", issue54$at, "\n")
