Date: 2026-12-27
Issue: realmarcin/MAK #41 and #65 (MakeNull never writes zeros for a failed or undefined score).
Purpose: Files for the MakeNull tests. Nothing here is real data.
Usage: the files are read by issue41_65_run_tests.sh and Issue4165MakeNullRuns, one directory up.
       Each run of MakeNull goes through Issue4165Launch, which calls MakeNull's main method and
       says at exit whether R was ended.

The data
    The tests use the synthetic matrix of the issue 11 tests,
    ../../issue11_score_validation/fixture/expr_main.txt: 14 genes by 12 experiments, four
    values missing. make_fixture_rdata.R in that directory turns it into the Rdata file at
    test time. The feature criterion reads feat_main.txt from the same directory. Nothing
    generated is committed.

The runs
    Every run asks for gene sizes 3 to 6 and experiment sizes 3 to 6 with four samples for a
    cell, and seed 1234. That gives four by four table cells and 64 samples for a criterion,
    and a run takes about a second. A size range must be at least 3 wide: with a narrower one
    MakeNull's set-up (initSampling) never ends and prints without end. The tests therefore
    stop a run by its output size as well as by its time.
    The criteria are single labels, because MakeNull splits -crits at every underscore:
    MSER_FEMR is a run of two criteria, MSER and then FEMR. Labels that contain "nonull" are
    skipped by the unchunked path and are not used.

inject_makenull.R
    R methods file for the runs, passed to MakeNull with -source. It sources the real Miner.R
    and wraps Critp.final: the wrapper counts the evaluations, writes one line for each to a
    record (the block, both vectors R returned, whether R's random seed changed), and makes
    the evaluations a test chooses fail: an R error, NaN in one slot, or vectors of the wrong
    length. It can lock Ic, Jc or vals, so that an assign from Java fails, and replace median
    or IQR, so that a summary fails. Its header lists the environment variables.
    In the mode "stub" no evaluation reaches the real function. It is used for the
    interaction criterion: MakeNull has no way to load interaction data (-ininter is not
    read), so the real call raises an R error for every block.

direct_stats.R
    The direct R calculation: median() and IQR() of the values of each table cell, computed
    outside MAK. The values are handed over in hexadecimal notation, which R reads back
    exactly; R's reading of a decimal number with 17 digits can be one unit in the last place
    off, which would show as a difference that is not there.

What the tests record without changing it
    The chunked path computes a cell from the values of all cells so far, and in a chunked
    run only the first criterion is sampled at the largest gene size, so the last column of
    the tables of every later criterion stays 0. Both are so on every jar. The tests compare
    the chunked tables between jars and do not compare them with a direct calculation.
