# Date: 2026-12-31
# Issue: realmarcin/MAK #40 (the scale of the null tables is half the interquartile range).
# Purpose: R methods file for the runs of MakeNull with known scores. It sources the Miner.R under test. Then
#          the scores of a block size are 1, 2, 3, 4, 1, 2, ... in the order in which they are asked for, in
#          every place of the result that is not zero. The interaction score gets them without a call of the real
#          function, which R 4.3 and later cannot make for it. With four samples for a cell the median is 2.5, the
#          interquartile range 1.5 and half of it 0.75. MakeNull takes this file through -source.
# Inputs:  environment ISSUE40_MINER_R (the Miner.R under test)
# Outputs: none
local(source(Sys.getenv("ISSUE40_MINER_R")))
issue40 <- new.env()
issue40$real <- Critp.final
issue40$asked <- list()
Critp.final <- function(Ic, Jc, ...) {
  inter <- isTRUE(match.call(expand.dots = FALSE)[["..."]]$InterI)
  r <- if (inter) list(critvec = as.numeric(1:10 == 8), critvecRaw = as.numeric(1:10 == 8)) else issue40$real(Ic, Jc, ...)
  size <- paste(length(Ic), length(Jc))
  n <- if (is.null(issue40$asked[[size]])) 0 else issue40$asked[[size]]
  issue40$asked[[size]] <- n + 1
  for (i in 1:2)
    r[[i]][!is.na(r[[i]]) & r[[i]] != 0] <- n %% 4 + 1
  r
}
