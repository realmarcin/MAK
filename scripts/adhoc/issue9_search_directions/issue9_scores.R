# Date: 2026-12-31
# Issue: realmarcin/MAK #9, #30, #66, #67, #69 and #72.
# Purpose: R methods file for the search tests. It sources the Miner.R under test and then takes the score
#          of a block from a table, so that a test knows the score of every block. It writes down what the
#          search asks R for: scores, draws and batches. In three cases it also does one thing more:
#          it sleeps once, it answers BatchCreate with groups of the test, or both. MAK selects this file
#          through R_METHODS_PATH; there is no hook in the program.
# Inputs:  environment ISSUE9_MINER_R (the Miner.R under test), ISSUE9_TABLE (lines of a block, a tab and its
#          score; a block is genes/experiments), ISSUE9_LOG (the file to write), and, optional, ISSUE9_SLEEP
#          (seconds, slept once at the first score of a block other than the first) and ISSUE9_GROUPS
#          (an R expression for the groups, in terms of Ii, Jj, Ig and Ia).
# Outputs: ISSUE9_LOG with one line per call: S block, D probability value, B gene addition genes experiments groups
local(source(Sys.getenv("ISSUE9_MINER_R")))
issue9 <- new.env()
issue9$scores <- local({
  t <- read.table(Sys.getenv("ISSUE9_TABLE"), sep = "\t", colClasses = c("character", "numeric"))
  list2env(as.list(setNames(t[[2]], t[[1]])), envir = new.env(hash = TRUE, size = nrow(t)))
})
issue9$first <- NULL
issue9$sleep <- as.numeric(Sys.getenv("ISSUE9_SLEEP", "0"))
issue9$say <- function(...) cat(..., "\n", file = Sys.getenv("ISSUE9_LOG"), append = TRUE)
issue9$block <- function(Ic, Jc) paste0(paste(sort(Ic), collapse = ","), "/", paste(sort(Jc), collapse = ","))

Critp.final <- function(Ic, Jc, ...) {
  b <- issue9$block(Ic, Jc)
  issue9$say("S", b)
  if (is.null(issue9$first)) issue9$first <- b
  if (issue9$sleep > 0 && b != issue9$first) {
    Sys.sleep(issue9$sleep)
    issue9$sleep <- 0
  }
  v <- get0(b, envir = issue9$scores, inherits = FALSE)
  if (is.null(v)) stop("issue 9: no score for the block ", b)
  x <- numeric(10)
  x[3] <- v
  list(critvec = x, critvecRaw = x)
}

rbinom <- function(n, size, prob) {
  v <- stats::rbinom(n, size, prob)
  issue9$say("D", format(prob), v)
  v
}

issue9$batch <- BatchCreate
BatchCreate <- function(Dmat, missvec, Ii, Jj, Ig, Ia, ...) {
  given <- Sys.getenv("ISSUE9_GROUPS")
  g <- if (nzchar(given)) eval(parse(text = given)) else issue9$batch(Dmat, missvec, Ii, Jj, Ig, Ia, ...)
  issue9$say("B", Ig, Ia, length(Ii), length(Jj), paste(vapply(g, paste, "", collapse = ","), collapse = ";"))
  g
}
