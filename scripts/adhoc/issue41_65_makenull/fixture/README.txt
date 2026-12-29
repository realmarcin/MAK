Date: 2026-12-27, extended 2026-12-28
Issue: realmarcin/MAK #41 and #65 (MakeNull never writes zeros for a failed or undefined score),
       and the review findings #94, #95, #104, #105, #106 and #110.
Purpose: Files for the MakeNull tests. Nothing here is real data.
Usage: the files are read by issue41_65_run_tests.sh and Issue4165MakeNullRuns, one directory up.
       Each run of MakeNull goes through Issue4165Launch, which calls MakeNull's main method and
       says at exit whether R was ended.

The data
    The tests use the synthetic matrix of the issue 11 tests,
    ../../issue11_score_validation/fixture/expr_main.txt: 14 genes by 12 experiments, four
    values missing. make_fixture_rdata.R in that directory turns it into the Rdata file at
    test time, with the gene labels. The feature criterion reads feat_main.txt and the TF
    criterion tf_map.txt from the same directory. Nothing generated is committed.

The runs
    Every run asks for gene sizes 3 to 6 and experiment sizes 3 to 6 with four samples for a
    cell, and seed 1234. That gives four by four table cells and 64 samples for a criterion,
    and a run takes about a second. A few runs ask for no sample or one sample for a cell, or
    for gene sizes from 1, and a few use a long output prefix, of up to 223 bytes, in place
    of "null": the file names of those runs have up to 255 bytes, which is the most a common
    file system takes. A size range must be at least 3 wide: with a narrower one
    MakeNull's set-up (initSampling) never ends and prints without end. The tests therefore
    stop a run by its output size as well as by its time.
    The criteria are single labels, because MakeNull splits -crits at every underscore:
    MSER_FEMR is a run of two criteria, MSER and then FEMR. Labels that contain "nonull" are
    passed by on both paths: no table is written for them.

inject_makenull.R
    R methods file for the runs, passed to MakeNull with -source. It sources the real Miner.R
    and wraps Critp.final: the wrapper counts the evaluations, writes one line for each to a
    record (the block, both vectors R returned, whether R's random seed changed, and the
    arguments that select the criterion), and makes the evaluations a test chooses fail or
    return a result of another shape: an R error, NaN or Inf in one slot, vectors of the wrong
    length, NULL, a bare vector, a data frame, a dim or class attribute, integer vectors. It
    can lock Ic, Jc, vals or nullRegData, so that an assign from Java fails (nullRegData also
    from a chosen evaluation on, so that a run fails there after a redraw), and replace
    median or IQR, so that a summary fails or returns something that is not one finite plain
    number. Its header lists the environment variables.
    A criterion is chosen by the recorded arguments, compared field by field.
    A test chooses evaluations by block or by criterion rather than by number where it can:
    an older jar asks R for the same block several times, so the seventh evaluation is not
    the seventh block there.
    In the mode "stub" no evaluation reaches the real function. It is used for the
    interaction criterion: MakeNull has no way to load interaction data (-ininter is not
    read), so the real call raises an R error for every block.

direct_stats.R
    The direct R calculation: median() and IQR() of the values of each table cell, computed
    outside MAK. The values are handed over in hexadecimal notation, which R reads back
    exactly; R's reading of a decimal number with 17 digits can be one unit in the last place
    off, which would show as a difference that is not there. With a sample count it also
    computes what the mean and SD code of MakeNull computes; the tests of the chunked path
    in ../../issue75_chunked_tables use that.

What changed with issues 75, 76, 96 and 100
    These tests used to record, without changing it, what the chunked path did on every jar:
    a cell was computed from the values of all cells so far, the median and the IQR went
    into the tables named mean and sd and the mean and SD into the tables named median and
    0.5IQR, and only the first criterion was sampled at the largest gene size. The chunked
    path now gives the tables of the unchunked path, and the tests expect that: the clean
    chunked run of MSER is compared with the direct calculation, the second of two criteria
    has all its samples, a special criterion has its vector tables under the names of the
    unchunked path, and a label with "nonull" is passed by. The tests of those issues are in
    ../../issue75_chunked_tables.

What changed with issue 77
    Two things these tests used to record are now refused at start-up, and the tests expect
    that: fewer than two samples for a cell (issue 108), and a prefix that makes the name of
    a table too long for the file system (issue 77). The tests of those issues are in
    ../../issue77_makenull_inputs.
