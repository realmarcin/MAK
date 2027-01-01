Date: 2026-12-25, extended 2026-12-26
Issue: realmarcin/MAK #11 (score validation and failure propagation), with part of #4, and
       #58, #59, #60, #62.
Purpose: Synthetic fixture for the issue 11 regression tests. Nothing here is real data.
Usage: the files are read by issue11_run_tests.sh and the tests it runs, one directory up.

expr_main.txt
    14 genes by 12 experiments, tab separated, in the layout MAK reads: a header line "ids"
    followed by the experiment names, then one line per gene, NA for a missing value. Genes
    1-6 by experiments 1-5 hold a planted block (a row effect plus a column effect plus small
    noise); every other value is standard normal noise. Four values outside the planted block
    are missing. The values were drawn once in R with a fixed seed and rounded to three
    decimals; this text is the fixture, not a generator.

expr_sparse.txt
    10 genes by 8 experiments in the same layout. Genes 1-5 hold a pattern across all eight
    experiments. Within genes 1-5, experiment 4 (an interior column) and experiment 8 (the last
    data column) each have exactly one observed value. This is the sparse-column case: the
    Java side keeps such a column when the missing-value limits allow it, and FEModel.block in
    Miner.R drops it from its copy of the data (issue 19).

make_fixture_rdata.R
    Run at test time. Turns one of the text matrices into the Rdata file holding expr_data and
    the two label files that a run reads. Nothing it writes is committed.

params_main.template.txt, params_sparse.template.txt
    Parameter files for the two fixtures. __OUTDIR__, __FIXDIR__ and __RMETHODS__ are filled in
    at test time. Both use criteria with nonull labels (MSECnonull and FEMCnonull), so no null
    table is needed, and both set every size limit and OVERRIDE_SHAVING explicitly. The main
    fixture runs the sequence sS: a stage with a separate preliminary criterion, then a stage
    that uses the full criterion throughout. The sparse fixture starts on genes 1-5 and
    experiments 1, 2 and 8, with missing-value limits that keep experiment 8.

feat_main.txt
    14 genes by 4 binary features, in the layout MAK reads for FEAT_DATA_PATH. Genes 1-6 share
    three of the four features. Used by the feature-criterion runs (feat and featnonull).

tf_map.txt
    14 genes by 3 transcription factors, values between 0 and 1, in the layout MAK reads for
    TFTARGETMAP_PATH. Used by the two runs with a TF map.

null_table_mean.txt, null_table_halfIQR.txt
    A null table of twelve rows, one value per row: MAK reads the first column, and row k is
    for a block of IMIN + k - 1 genes. The mean values lie between 0.30 and 0.41, the standard
    deviations between 0.05 and 0.072.
    The same two files serve as the feature and as the TF null table. The values are made up;
    the tests only need a table that loads. A run "without a null table" names two empty
    files instead, which the tests create in the run directory: a parameter file must name
    both paths, and an empty file leaves MAK without a table.

regulons.txt
    Regulon file for RunMinerSeries in the layout it reads: a header line, then one line per
    factor with its genes. REGA has six genes and is run; REGB has two and is skipped, because
    the series only runs regulons of six to 94 genes.

inject_miner.R
    R methods file for the child-process tests. It sources the real Miner.R and wraps
    Critp.final, and in some modes replaces one more function, according to the environment,
    so that a failure happens at a known point.
