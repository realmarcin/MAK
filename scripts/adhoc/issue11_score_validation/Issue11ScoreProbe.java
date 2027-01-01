// Date: 2026-12-25, extended 2026-12-26 (three times)
// Issue: realmarcin/MAK #11 (score validation and failure propagation), with part of #4, and
//        #47, #49, #50, #58, #59, #61, #62, #63, #64, #78, #79, #80, #81, #82, #83.
// Purpose: Site-level regression probe with real JRI. It starts R through MAK's own start-up on
//        the synthetic fixture, then calls the real ComputeCrit.compute and the real runCrit,
//        getTopList and doPlateau of Miner and MinerFast (private methods by reflection) while
//        Critp.final in R is replaced by a function returning a fixed result. It reads the TF
//        and the feature p-value while pcauchy in R is replaced the same way, and scores
//        featnonull and feat with the real null-value object and the real pcauchy. It also
//        scores the sparse-column fixture with the real Critp.final, and pins the present
//        behaviour of ValueBlockPre.reconcileCritVals. On a jar that has the failure type it
//        first runs the fixture search once in this JVM, with Miner.run, and then starts the
//        same miner again in a way that fails: those runs write their output files and the
//        failure report into the output directory of the parameter file.
// Inputs: -Dissue11.params=FILE (parameter file for the main fixture, made by the runner),
//        -Dissue11.sparseRdata=FILE (Rdata of the sparse fixture), -Dissue11.fixtureDir=DIR
//        (the committed fixture directory, for the null table that is loaded), optional
//        -Dissue11.expected.jar=PATH (the probe fails unless the classes under test are loaded
//        from exactly that jar). A MAK jar and JRI.jar on the class path, libjri on
//        java.library.path, R_HOME, and R_LIBS if the R packages MAK loads are not in the
//        default library.
// Outputs: a log on standard output with one PASS or FAIL line per check and a summary line.
//        Exit status 0 when every check passes, 1 when a check fails, 2 when the probe itself
//        could not run.
// Run it through issue11_run_tests.sh in this directory.
package DataMining;

import mathy.SimpleMatrix;
import org.rosuda.JRI.REXP;

import java.lang.reflect.Field;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.util.Arrays;

import static DataMining.Issue11Checks.check;
import static DataMining.Issue11Checks.failed;
import static DataMining.Issue11Checks.line;
import static DataMining.Issue11Checks.need;
import static DataMining.Issue11Checks.sanity;

public class Issue11ScoreProbe {

    /* One way of asking for a score: ComputeCrit.compute, Miner.runCrit or MinerFast.runCrit. */
    interface Scorer {
        String name();

        double[][] score(Criterion crit, int[] genes, int[] exps) throws Throwable;
    }

    static RunMinerBack back;
    static InitRandVar irv;
    static Scorer[] scorers;
    static Miner mainMiner;

    public static void main(String[] args) {
        Throwable error = null;
        try {
            run();
        } catch (Throwable t) {
            error = t;
        }
        Issue11Checks.finish("SCORE PROBE", error);
    }

    static void run() throws Throwable {
        Issue11Checks.origins(
                new Class[]{Issue11ScoreProbe.class, ComputeCrit.class, Miner.class, MinerFast.class, MoveParams.class,
                        RunMiner.class, RunMinerFast.class, ValueBlockPre.class, InitRandVar.class, org.rosuda.JRI.Rengine.class},
                new Class[]{ComputeCrit.class, Miner.class, MinerFast.class, MoveParams.class, RunMiner.class, RunMinerFast.class});

        System.out.println("== MAK start-up on the main fixture ==");
        back = new RunMinerBack(System.getProperty("issue11.params"), false);
        irv = back.irv;
        Issue11Checks.R = irv.Rengine;
        sanity(need("is.function(Critp.final)").asBool().isTRUE(), "MAK start-up defined Critp.final");
        sanity(Arrays.equals(need("dim(expr_data)").asIntArray(), new int[]{14, 12}), "MAK start-up loaded the 14 x 12 fixture");
        need("{ issue11_original <- Critp.final; issue11_calls <- 0L; TRUE }");

        wholeRuns();
        describeNothing();

        final Miner miner = new Miner(back);
        miner.initStoreVarforRun();
        mainMiner = miner;
        RunMinerBackFast backFast = new RunMinerBackFast();
        backFast.irv = irv;
        backFast.orig_prm = back.orig_prm;
        backFast.expr_matrix = back.expr_matrix;
        backFast.gene_labels = back.gene_labels;
        backFast.exp_labels = back.exp_labels;
        final MinerFast minerFast = new MinerFast(backFast);
        minerFast.initStoreVarforRun();
        final Method minerRunCrit = privateMethod(Miner.class, "runCrit", Criterion.class, int[].class, int[].class);
        final Method fastRunCrit = privateMethod(MinerFast.class, "runCrit", Criterion.class, int[].class, int[].class);
        scorers = new Scorer[]{
                new Scorer() {
                    public String name() { return "ComputeCrit.compute"; }
                    public double[][] score(Criterion crit, int[] genes, int[] exps) {
                        return ComputeCrit.compute(irv, genes, exps, irv.prm, crit, back.gene_labels, null, false);
                    }
                },
                new Scorer() {
                    public String name() { return "Miner.runCrit"; }
                    public double[][] score(Criterion crit, int[] genes, int[] exps) throws Throwable {
                        return (double[][]) invoke(minerRunCrit, miner, crit, genes, exps);
                    }
                },
                new Scorer() {
                    public String name() { return "MinerFast.runCrit"; }
                    public double[][] score(Criterion crit, int[] genes, int[] exps) throws Throwable {
                        return (double[][]) invoke(fastRunCrit, minerFast, crit, genes, exps);
                    }
                }};

        fixedResults();
        sparseColumn();
        scalarResults();
        featureWithoutNullTable();
        record();
        callSites();
        reconcilePin();

        need("{ Critp.final <- issue11_original; TRUE }");
        check(need("identical(Critp.final, issue11_original)").asBool().isTRUE(), "probe restored the real Critp.final");
    }

    static Method privateMethod(Class c, String name, Class... types) throws Exception {
        Method m = c.getDeclaredMethod(name, types);
        m.setAccessible(true);
        return m;
    }

    static Object invoke(Method m, Object target, Object... a) throws Throwable {
        try {
            return m.invoke(target, a);
        } catch (InvocationTargetException e) {
            throw e.getCause();
        }
    }

    /* Replaces Critp.final by a function that counts its evaluations and returns a fixed result. */
    static void fix(String body) {
        need("{ issue11_calls <- 0L; Critp.final <- function(...) { issue11_calls <<- issue11_calls + 1L; " + body + " }; TRUE }");
    }

    static int calls() {
        return need("issue11_calls").asIntArray()[0];
    }

    /* ---- fixed results through the three scorers ---- */
    static void fixedResults() throws Throwable {
        final int[] genes = {1, 2, 3, 4};
        final int[] exps = {1, 2, 3};
        final String block = "block=1,2,3,4/1,2,3";
        final Criterion crit = irv.prm.precrit;

        System.out.println("== Failed results end the scoring call, after exactly one evaluation ==");
        String[][] rejected = {
                {"an R error", "stop('issue 11 probe forced error')"},
                {"NULL", "NULL"},
                // the malformed results hold values other than zero, so that a jar which answers
                // them with zeros is seen to have made the zeros up
                {"a bare numeric vector", "as.double(1:10)"},
                {"a one-element list", "list(as.double(1:10))"},
                {"a three-element list", "list(as.double(1:10), as.double(1:10), as.double(1:10))"},
                {"vectors of length 9", "list(as.double(1:9), as.double(1:9))"},
                {"vectors of length 11", "list(as.double(1:11), as.double(1:11))"},
                {"a second vector of length 9", "list(as.double(1:10), as.double(1:9))"},
                {"character vectors", "list(as.character(1:10), as.character(1:10))"},
                {"a list of lists", "list(as.list(1:10), as.list(1:10))"},
                {"logical vectors", "list(rep(TRUE, 10), rep(TRUE, 10))"},
                {"a matrix as the first element", "list(matrix(1:10, 2, 5), as.double(1:10))"},
                {"a matrix as the second element", "list(as.double(1:10), matrix(as.double(1:10), 1, 10))"},
                {"a one-dimensional array as an element", "list(array(as.double(1:10), 10), as.double(1:10))"},
                {"a data frame of two numeric columns", "data.frame(a = as.double(1:10), b = as.double(1:10))"},
                {"a list with dimensions", "structure(list(as.double(1:10), as.double(1:10)), dim = c(1L, 2L))"},
                {"a list with a class", "structure(list(as.double(1:10), as.double(1:10)), class = 'issue78')"},
                {"a vector with a class as an element", "list(structure(as.double(1:10), class = 'Date'), as.double(1:10))"},
        };
        for (int c = 0; c < rejected.length; c++) {
            for (int s = 0; s < scorers.length; s++) {
                fix(rejected[c][1]);
                Throwable thrown = null;
                double[][] got = null;
                try {
                    got = scorers[s].score(crit, genes, exps);
                } catch (Throwable t) {
                    thrown = t;
                }
                boolean ok = failed(thrown, "call=Critp.final(Ic,Jc,", block);
                if (c == 0)
                    ok = ok && line(thrown).contains("R error=Error in Critp.final(") && line(thrown).contains("issue 11 probe forced error");
                String seen = thrown == null ? "returned " + show(got) : line(thrown);
                check(ok, scorers[s].name() + " fails on " + rejected[c][0] + " (" + rejected[c][1] + ") [" + seen + "]");
                check(calls() == 1, scorers[s].name() + " evaluates once for " + rejected[c][0] + " [evaluations " + calls() + "]");
            }
        }

        System.out.println("== Valid results are returned as R gave them, after exactly one evaluation ==");
        final double nan = Double.NaN;
        String[][] accepted = {
                {"a non-zero result", "list(c(0.11,0.22,0.33,0.44,0.55,0.66,0.77,0.88,0.99,0.5), c(1.5,2.5,3.5,4.5,5.5,6.5,7.5,8.5,9.5,10.5))"},
                {"an all-zero result", "list(numeric(10), numeric(10))"},
                {"integer vectors", "list(1:10, 0:9)"},
                {"NaN in one slot", "list(c(0.5, NaN, 0, 0, 0, 0, 0, 0, 0, 0), c(1.5, NaN, 0, 0, 0, 0, 0, 0, 0, 0))"},
                {"NA_integer_ in one slot", "list(c(NA_integer_, 2:10), 0:9)"},
                {"named vectors in a named list", "list(critvec = c(a=1,b=2,c=3,d=4,e=5,f=6,g=7,h=8,i=9,j=10), critvecRaw = 0:9)"},
        };
        double[][][] want = {
                {{0.11, 0.22, 0.33, 0.44, 0.55, 0.66, 0.77, 0.88, 0.99, 0.5}, {1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5}},
                {new double[10], new double[10]},
                {{1, 2, 3, 4, 5, 6, 7, 8, 9, 10}, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}},
                {{0.5, nan, 0, 0, 0, 0, 0, 0, 0, 0}, {1.5, nan, 0, 0, 0, 0, 0, 0, 0, 0}},
                {{nan, 2, 3, 4, 5, 6, 7, 8, 9, 10}, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}},
                {{1, 2, 3, 4, 5, 6, 7, 8, 9, 10}, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}},
        };
        for (int c = 0; c < accepted.length; c++) {
            for (int s = 0; s < scorers.length; s++) {
                fix(accepted[c][1]);
                Throwable thrown = null;
                double[][] got = null;
                try {
                    got = scorers[s].score(crit, genes, exps);
                } catch (Throwable t) {
                    thrown = t;
                }
                boolean ok = thrown == null && got != null && got.length == 2 && Arrays.equals(got[0], want[c][0]) && Arrays.equals(got[1], want[c][1]);
                check(ok, scorers[s].name() + " returns " + accepted[c][0] + " unchanged [" + (thrown == null ? show(got) : String.valueOf(thrown)) + "]");
                check(calls() == 1, scorers[s].name() + " evaluates once for " + accepted[c][0] + " [evaluations " + calls() + "]");
            }
        }
        need("{ Critp.final <- issue11_original; TRUE }");
    }

    static String show(double[][] d) {
        if (d == null) return "null";
        StringBuffer sb = new StringBuffer();
        for (int i = 0; i < d.length; i++)
            sb.append(i == 0 ? "" : " | ").append(d[i] == null ? "null" : Arrays.toString(d[i]));
        return sb.toString();
    }

    /* ---- sparse column, real Critp.final ---- */
    // One selected column has exactly one observed value within the block's rows. FEModel.block
    // drops such a column from its copy of the data and then shifts the selected indices
    // (issue 19). This test does not fix or judge that: it records what R does for the column
    // at the end of the data and in the interior, and checks that MAK reports an R error as a
    // failure naming the call and the block, and otherwise returns exactly what R returned.
    static void sparseColumn() throws Throwable {
        System.out.println("== Sparse column with the real Critp.final (FEMCnonull) ==");
        if (!irv.Rengine.assign("issue11_file", System.getProperty("issue11.sparseRdata")))
            throw new IllegalStateException("cannot pass the sparse fixture path to R");
        need("{ load(issue11_file); TRUE }");
        sanity(Arrays.equals(need("dim(expr_data)").asIntArray(), new int[]{10, 8}), "R holds the 10 x 8 sparse fixture");
        need("{ issue11_fem_real <- FEModel.block; issue11_fem_calls <- 0L; " +
                "FEModel.block <- function(...) { issue11_fem_calls <<- issue11_fem_calls + 1L; issue11_fem_real(...) }; TRUE }");
        final Criterion crit = irv.prm.crit;
        sanity("FEMCnonull".equals(MINER_STATIC.CRIT_LABELS[crit.crit - 1]), "the full criterion of the fixture is FEMCnonull");
        final int[] genes = {1, 2, 3, 4, 5};
        final int[][] columns = {{1, 2, 8}, {1, 4, 6}};
        final String[] where = {"last data column", "interior column"};
        try {
            for (int k = 0; k < columns.length; k++) {
                final int[] exps = columns[k];
                final String block = "1,2,3,4,5/" + exps[0] + "," + exps[1] + "," + exps[2];
                int sparse = exps[k == 0 ? 2 : 1];
                sanity(need("sum(!is.na(expr_data[1:5, " + sparse + "]))").asIntArray()[0] == 1,
                        "column " + sparse + " has exactly one observed value in genes 1-5");
                // R's own evaluation of the same call
                if (!irv.Rengine.assign("Ic", genes) || !irv.Rengine.assign("Jc", exps))
                    throw new IllegalStateException("cannot assign the block");
                irv.onv.setCurNull(genes, exps, crit);
                String rcall = ComputeCrit.buildCritCallTotal(crit.neednull, crit.usemean, 0, crit);
                need("{ issue11_fem_calls <- 0L; issue11_direct <- tryCatch(" + rcall + ", error = function(e) conditionMessage(e)); TRUE }");
                boolean raises = need("is.character(issue11_direct)").asBool().isTRUE();
                sanity(need("issue11_fem_calls").asIntArray()[0] >= 1, "the call reaches FEModel.block for the " + where[k]);
                String rtext = raises ? need("issue11_direct").asString() : null;
                double[] direct0 = raises ? null : need("as.numeric(issue11_direct[[1]])").asDoubleArray();
                double[] direct1 = raises ? null : need("as.numeric(issue11_direct[[2]])").asDoubleArray();
                System.out.println("OBSERVED sparse " + where[k] + " block " + block + ": R " +
                        (raises ? "raises: " + rtext : "raises nothing and returns " + Arrays.toString(direct0) + " | " + Arrays.toString(direct1)));
                for (int s = 0; s < scorers.length; s++) {
                    Throwable thrown = null;
                    double[][] got = null;
                    try {
                        got = scorers[s].score(crit, genes, exps);
                    } catch (Throwable t) {
                        thrown = t;
                    }
                    if (raises) {
                        boolean ok = failed(thrown, "call=Critp.final(Ic,Jc,", "block=" + block, "R error=Error in ", rtext);
                        check(ok, scorers[s].name() + " reports the R error for the sparse " + where[k] + " with call and block ["
                                + (thrown == null ? "returned " + show(got) : line(thrown)) + "]");
                    } else {
                        // R scores a neighbouring column here: see issue 19. Not changed by this fix.
                        boolean ok = thrown == null && got != null && Arrays.equals(got[0], direct0) && Arrays.equals(got[1], direct1);
                        check(ok, scorers[s].name() + " returns R's own result for the sparse " + where[k] + " ["
                                + (thrown == null ? show(got) : String.valueOf(thrown)) + "]");
                    }
                }
            }
        } finally {
            need("{ FEModel.block <- issue11_fem_real; TRUE }");
        }
    }

    /* ---- undefined scores at the call sites ---- */
    // A small controlled search step: five genes and five experiments, n candidate experiment
    // additions, and a replaced Critp.final whose score depends on the block. The preliminary and
    // the full criterion are different types, so each shortlisted candidate is scored twice.
    static final class Step {
        final boolean fast;
        final String label;
        final Parameters p;
        Object miner;
        MoveParams moves;
        ValueBlock block;

        Step(boolean fast) {
            this.fast = fast;
            this.label = fast ? "MinerFast " : "Miner ";
            this.p = irv.prm;
        }

        void setup(int n, int limit) throws Throwable {
            setup(n, limit, true, false);
        }

        /* weigh: the WEIGH_EXPR parameter. tf: both criteria carry a TF part, read through
           pcauchy from a small TF map. */
        void setup(int n, int limit, boolean weigh, boolean tf) throws Throwable {
            int[] ids = {1, 2, 3, 4, 5};
            double[][] data = new double[5 + n][5 + n];
            p.IMIN = p.JMIN = 1;
            p.IMAX = p.JMAX = 200;
            p.PERCENT_ALLOWED_MISSING_GENES = p.PERCENT_ALLOWED_MISSING_EXP = 0.25;
            p.PERCENT_ALLOWED_MISSING_IN_BLOCK = 0.25;
            p.DATA_LEN_GENES = p.DATA_LEN_EXPS = data.length;
            p.FIX_GENES = p.FIX_EXPS = p.OVERRIDE_SHAVING = false;
            p.GENE_GROW = p.EXP_GROW = false;
            p.PBATCH = 0;
            p.SIZE_PRECRIT_LIST = limit;
            p.WEIGH_EXPR = weigh;
            irv.TFtargetmap = tf ? tfMap(data.length) : null;
            p.PRECRIT_TYPE_INDEX = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("MEANnonull") + 1;
            p.CRIT_TYPE_INDEX = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("MEAN") + 1;
            if (p.PRECRIT_TYPE_INDEX == 0 || p.CRIT_TYPE_INDEX == 0)
                throw new IllegalStateException("missing mean criterion");
            p.precrit = new Criterion(p.PRECRIT_TYPE_INDEX, true, true, new int[]{0, 0, 0}, tf, false);
            p.crit = new Criterion(p.CRIT_TYPE_INDEX, true, true, new int[]{0, 0, 0}, tf, false);
            // the scores are controlled, so no null table is consulted
            irv.onv = new ObtainNullValues(irv.Rengine, p, false) {
                public void setCriteriaNull() {
                }

                public void setPreCriteriaNull() {
                }

                public void setCurNull(int[] g, int[] e, Criterion crit) {
                }
            };
            block = new ValueBlock(ids, ids);
            moves = new MoveParams();
            moves.possible_move_types = new int[]{1, 2, 3, 4};
            ValueBlock seed = new ValueBlock(ids, ids);
            if (fast) {
                RunMinerBackFast b = new RunMinerBackFast();
                b.irv = irv;
                b.expr_matrix = new SimpleMatrix(data);
                b.gene_labels = labels(data.length);
                MinerFast m = new MinerFast(b);
                m.initStoreVarforRun();
                m.move_params = moves;
                m.VBPCandidate = block;
                m.VBPInitial = seed;
                m.VBPInitialSTART = block;
                miner = m;
            } else {
                RunMinerBack b = new RunMinerBack();
                b.irv = irv;
                b.expr_matrix = new SimpleMatrix(data);
                b.gene_labels = labels(data.length);
                Miner m = new Miner(b);
                m.initStoreVarforRun();
                m.move_params = moves;
                m.VBPCandidate = block;
                m.VBPInitial = seed;
                m.VBPInitialSTART = block;
                miner = m;
            }
            // The candidates are set directly, so the step does not depend on how a jar reads
            // the move-direction draws: n single experiment additions, 6, 7, ...
            moves.move_type = MINER_STATIC.MOVE_TYPES[3];
            if (!"experiment+".equals(moves.move_type))
                throw new IllegalStateException("unexpected move type " + moves.move_type);
            moves.pMoveStrings = new java.util.ArrayList();
            for (int k = 1; k <= n; k++)
                moves.pMoveStrings.add("1,2,3,4,5/1,2,3,4,5," + (5 + k));
        }

        /* cur: score of the current block; pre and full: scores of the candidates adding
           experiment 6, 7, ...; unused: value put into the last slot (TF) of every result. The
           combined score of a criterion without a TF part never reads that slot. slot4: values
           put into the fourth slot (Kendall) of the candidates' preliminary results. The mean
           criteria do not use that slot, but the combined score adds every expression slot. */
        void scores(String cur, String pre, String full, String unused) {
            scores(cur, pre, full, unused, "0, 0, 0");
        }

        void scores(String cur, String pre, String full, String unused, String slot4) {
            need("{ issue11_log <- character(); Critp.final <- function(Ic, Jc, ..., useNull) { " +
                    "isfull <- isTRUE(useNull[1]); k <- if (length(Jc) > 5L) max(Jc) - 5L else 0L; " +
                    "issue11_log <<- c(issue11_log, paste0(if (isfull) 'F' else 'P', k)); " +
                    "score <- if (k == 0L) " + cur + " else if (isfull) c(" + full + ")[k] else c(" + pre + ")[k]; " +
                    "x <- c(score, numeric(9)); x[10] <- " + unused + "; if (k > 0L && !isfull) x[4] <- c(" + slot4 + ")[k]; list(x, x) }; TRUE }");
        }

        ValueBlockList top() throws Throwable {
            return (ValueBlockList) invoke(miner.getClass().getMethod("getTopList"), miner);
        }

        String log() {
            String[] l = need("if (length(issue11_log)) issue11_log else ''").asStringArray();
            StringBuffer sb = new StringBuffer();
            for (int i = 0; i < l.length; i++) sb.append(i == 0 ? "" : " ").append(l[i]);
            return sb.toString();
        }

        /* number of skipped candidates, or -1 when the jar does not count them */
        int skipped() {
            try {
                Field f = miner.getClass().getDeclaredField("undefined_candidates");
                f.setAccessible(true);
                return f.getInt(miner);
            } catch (Throwable t) {
                return -1;
            }
        }

        boolean ranked(String id) throws Exception {
            Field f = miner.getClass().getDeclaredField("vls");
            f.setAccessible(true);
            ValueListSet vls = (ValueListSet) f.get(miner);
            ValueBlockList[] lists = {vls.expr_top100, vls.full_top100};
            for (int l = 0; l < lists.length; l++)
                for (int i = 0; i < lists[l].size(); i++)
                    if (((ValueBlockPre) lists[l].get(i)).blockId().equals(id)) return true;
            return false;
        }

        ValueBlockList[] rankings() throws Exception {
            Field f = miner.getClass().getDeclaredField("vls");
            f.setAccessible(true);
            ValueListSet vls = (ValueListSet) f.get(miner);
            return new ValueBlockList[]{vls.expr_top100, vls.full_top100};
        }

        /* the block is in the preliminary and in the full ranking, each time with a preliminary
           score, a full score and both score vectors of exactly zero */
        boolean rankedWithZeroScores(String id) throws Exception {
            ValueBlockList[] lists = rankings();
            for (int l = 0; l < lists.length; l++) {
                boolean found = false;
                for (int i = 0; i < lists[l].size(); i++) {
                    ValueBlock b = (ValueBlock) lists[l].get(i);
                    if (!b.blockId().equals(id)) continue;
                    found = true;
                    if (b.pre_criterion != 0.0 || b.full_criterion != 0.0 || !Arrays.equals(b.all_criteria, new double[10])
                            || !Arrays.equals(b.all_precriteria, new double[10])) return false;
                }
                if (!found) return false;
            }
            return true;
        }

        /* The plateau step for the current block, with room for two more genes. Returns the
           genes of the block it leaves. */
        int[] plateau() throws Throwable {
            p.PLATEAU_PERC = 0.5;
            Field tf = miner.getClass().getField("trajectory");
            ((ValueBlockList) tf.get(miner)).add(new ValueBlock(block));
            invoke(privateMethod(miner.getClass(), "doPlateau"), miner);
            Field vf = miner.getClass().getDeclaredField("VBPInitial");
            vf.setAccessible(true);
            return ((ValueBlockPre) vf.get(miner)).genes;
        }

        /* the one block returned holds a preliminary and a full score of exactly zero */
        boolean zeroScores(ValueBlockList top) {
            if (top == null || top.size() != 1) return false;
            ValueBlock b = (ValueBlock) top.get(0);
            return b.pre_criterion == 0.0 && b.full_criterion == 0.0 && Arrays.equals(b.all_criteria, new double[10]);
        }

        boolean winner(ValueBlockList top, int added) {
            return top != null && top.size() == 1 && Arrays.equals(((ValueBlock) top.get(0)).exps, new int[]{1, 2, 3, 4, 5, added});
        }
    }

    static void callSites() throws Throwable {
        System.out.println("== Undefined scores at the call sites: a candidate is skipped and counted, the current block fails ==");
        final String cand = "1,2,3,4,5/1,2,3,4,5,";
        final String[] undefined = {"NaN", "NA_real_", "Inf", "-Inf"};
        for (int f = 0; f <= 1; f++) {
            Step t = new Step(f == 1);

            // all scores defined: the shape of the step, on every jar
            t.setup(3, 2);
            t.scores("0.3", "0.5, 0.6, 0.9", "0.5, 0.6, 0.9", "0");
            ValueBlockList top = t.top();
            sanity(t.log().equals("P0 P1 P2 P3 F3 F2") && t.winner(top, 8),
                    t.label + "controlled step scores every candidate, then the shortlist [" + t.log() + "]");
            check(t.skipped() == 0, t.label + "counts no skipped candidate when every score is defined [count " + t.skipped() + "]");

            for (int u = 0; u < undefined.length; u++) {
                // preliminary score of a candidate
                t.setup(3, 2);
                t.scores("0.3", undefined[u] + ", 0.6, 0.9", "0.5, 0.6, 0.9", "0");
                top = t.top();
                check(t.log().equals("P0 P1 P2 P3 F3 F2") && t.winner(top, 8) && !t.ranked(cand + "6") && t.skipped() == 1,
                        t.label + "skips and counts a candidate whose preliminary score is " + undefined[u]
                                + " [" + t.log() + ", count " + t.skipped() + "]");

                // full score of a shortlisted candidate
                t.setup(3, 2);
                t.scores("0.3", "0.5, 0.6, 0.9", "0.5, 0.6, " + undefined[u], "0");
                top = t.top();
                check(t.log().equals("P0 P1 P2 P3 F3 F2") && t.winner(top, 7) && !t.ranked(cand + "8") && t.skipped() == 1,
                        t.label + "skips and counts a shortlisted candidate whose full score is " + undefined[u]
                                + " [" + t.log() + ", count " + t.skipped() + ", ranked " + t.ranked(cand + "8") + "]");

                // full score of every shortlisted candidate
                t.setup(3, 2);
                t.scores("0.3", "0.5, 0.6, 0.9", "0.5, " + undefined[u] + ", " + undefined[u], "0");
                top = t.top();
                check(top != null && top.isEmpty() && !t.ranked(cand + "7") && !t.ranked(cand + "8") && t.skipped() == 2,
                        t.label + "returns no move when every shortlisted full score is " + undefined[u]
                                + " [" + t.log() + ", count " + t.skipped() + "]");

                // preliminary score of the current block
                t.setup(3, 2);
                t.scores(undefined[u], "0.5, 0.6, 0.9", "0.5, 0.6, 0.9", "0");
                Throwable thrown = null;
                try {
                    t.top();
                } catch (Throwable e) {
                    thrown = e;
                }
                check(failed(thrown, "is undefined", "call=Critp.final(Ic,Jc,", "block=1,2,3,4,5/1,2,3,4,5;") && t.log().equals("P0"),
                        t.label + "fails when the score of the current block is " + undefined[u] + " [" + line(thrown) + "; " + t.log() + "]");
            }

            // NaN in the one slot the combined score does not read: the candidate stays
            t.setup(3, 2);
            t.scores("0.3", "0.5, 0.6, 0.9", "0.5, 0.6, 0.9", "NaN");
            top = t.top();
            check(t.log().equals("P0 P1 P2 P3 F3 F2") && t.winner(top, 8),
                    t.label + "keeps candidates with NaN in the slot the combined score does not read [" + t.log() + "]");
            check(t.skipped() == 0, t.label + "counts no skipped candidate for NaN in that slot [count " + t.skipped() + "]");

            // NaN in an expression slot the criterion does not use. The combined score adds
            // every expression slot whatever the criterion, so by the rule "undefined means the
            // combined value is not finite" this candidate is skipped too. R itself pads the
            // slots a criterion does not use with zero, so this needs a misbehaving R function.
            t.setup(3, 2);
            t.scores("0.3", "0.95, 0.6, 0.9", "0.95, 0.6, 0.9", "0", "NaN, 0, 0");
            top = t.top();
            check(t.log().equals("P0 P1 P2 P3 F3 F2") && t.winner(top, 8) && !t.ranked(cand + "6") && t.skipped() == 1,
                    t.label + "skips and counts a candidate with NaN in an expression slot its criterion does not use ["
                            + t.log() + ", count " + t.skipped() + "]");

            // a real all-zero score is a valid score
            t.setup(3, 2);
            t.scores("0", "0, 0, 0", "0, 0, 0", "0");
            top = t.top();
            check(t.log().equals("P0 P1 P2 P3 F1 F2") && top != null && top.size() == 1,
                    t.label + "keeps candidates whose score is exactly zero [" + t.log() + "]");
            check(t.zeroScores(top), t.label + "returns a block whose preliminary and full scores are exactly zero ["
                    + (top != null && top.size() == 1 ? ((ValueBlock) top.get(0)).pre_criterion + ", " + ((ValueBlock) top.get(0)).full_criterion : "no block") + "]");
            check(t.skipped() == 0, t.label + "counts no skipped candidate for scores of zero [count " + t.skipped() + "]");
            // the two shortlisted candidates are in both rankings, not only the one returned
            check(t.rankedWithZeroScores(cand + "6") && t.rankedWithZeroScores(cand + "7"),
                    t.label + "ranks both shortlisted zero-score candidates in the preliminary and the full ranking, with score vectors of zero [6: "
                            + t.rankedWithZeroScores(cand + "6") + ", 7: " + t.rankedWithZeroScores(cand + "7") + "]");

            // The plateau step reads the preliminary ranking. After candidates were skipped for an
            // undefined full score that ranking can be empty or short (issue 59). The candidates
            // here add experiments, so no gene is available either way: the step must leave the
            // block as it is.
            for (int v = 0; v < 2; v++) {
                t.setup(3, 2);
                t.scores("0.3", "0.5, 0.6, 0.9", v == 0 ? "0.5, NaN, NaN" : "0.5, 0.6, NaN", "0");
                t.top();
                int ranked = t.rankings()[0].size();
                Throwable plateauThrown = null;
                int[] left = null;
                try {
                    left = t.plateau();
                } catch (Throwable e) {
                    plateauThrown = e;
                }
                check(plateauThrown == null && Arrays.equals(left, new int[]{1, 2, 3, 4, 5}) && ranked == v,
                        t.label + "plateau step with " + (v == 0 ? "no ranked candidate" : "one ranked candidate") + " left after undefined full scores adds no gene and does not fail ["
                                + (plateauThrown == null ? "genes " + Arrays.toString(left) : String.valueOf(plateauThrown)) + ", ranking size " + ranked + "]");
            }

            // A short ranking that does offer a gene: one ranked block with one gene the current
            // block lacks, while the step asks for two. The step must add that gene and stop at
            // the end of the ranking. A step that returned at once would add nothing.
            t.setup(3, 2);
            t.rankings()[0].add(new ValueBlock(new int[]{1, 2, 3, 4, 5, 6}, new int[]{1, 2, 3, 4, 5}));
            Throwable offerThrown = null;
            int[] grown = null;
            try {
                grown = t.plateau();
            } catch (Throwable e) {
                offerThrown = e;
            }
            check(offerThrown == null && Arrays.equals(grown, new int[]{1, 2, 3, 4, 5, 6}) && t.rankings()[0].size() == 1,
                    t.label + "plateau step with a ranking of one block that offers one new gene, when two are asked for, adds that gene and stops ["
                            + (offerThrown == null ? "genes " + Arrays.toString(grown) : String.valueOf(offerThrown)) + ", ranking size " + t.rankings()[0].size() + "]");

            // A failure while a candidate is being prepared (issue 62). The second entry of the
            // candidate list is not a block id at all, so reading it throws before that
            // candidate is known. The failure must not be reported for the first candidate,
            // which was scored without a problem.
            t.setup(1, 2);
            t.moves.pMoveStrings.add(Integer.valueOf(0));
            t.scores("0.3", "0.5", "0.5", "0");
            Throwable prepThrown = null;
            try {
                t.top();
            } catch (Throwable e) {
                prepThrown = e;
            }
            String prepLine = Issue11Checks.described(t.miner, prepThrown);
            check(prepThrown != null && !Issue11Checks.isFailure(prepThrown) && t.log().equals("P0 P1")
                            && prepLine.contains("; stage=candidate pre-criterion; ") && prepLine.contains("; call=none; ") && prepLine.contains("; block=1,2,3,4,5/1,2,3,4,5; "),
                    t.label + "reports a failure while the next candidate is prepared for the current block, not for the candidate scored before [" + prepLine + "; " + t.log() + "]");

            // Without WEIGH_EXPR the full score is the sum of all ten slots, and that sum
            // (mathy.stat.sumEntries) leaves NaN entries out. So NaN in any slot is dropped and
            // never makes the score undefined; an infinite value does. The shortlist always
            // weighs, so it does not read the TF slot. These three checks pin that behaviour.
            t.setup(3, 2, false, false);
            t.scores("0.3", "0.5, 0.6, 0.9", "0.5, 0.6, 0.9", "NaN");
            top = t.top();
            check(t.log().equals("P0 P1 P2 P3 F3 F2") && t.winner(top, 8) && t.skipped() == 0,
                    t.label + "without WEIGH_EXPR keeps candidates with NaN in the TF slot: the sum leaves NaN out [" + t.log() + ", count " + t.skipped() + "]");

            t.setup(3, 2, false, false);
            t.scores("0.3", "0.5, 0.6, 0.9", "0.5, 0.6, 0.9", "Inf");
            top = t.top();
            check(t.log().equals("P0 P1 P2 P3 F3 F2") && top != null && top.isEmpty() && !t.ranked(cand + "7") && !t.ranked(cand + "8") && t.skipped() == 2,
                    t.label + "without WEIGH_EXPR skips shortlisted candidates with an infinite value in the TF slot [" + t.log() + ", count " + t.skipped() + "]");

            t.setup(3, 2, false, false);
            t.scores("0.3", "0.5, 0.6, 0.9", "0.5, 0.6, NaN", "0");
            top = t.top();
            check(t.log().equals("P0 P1 P2 P3 F3 F2") && t.winner(top, 7) && t.ranked(cand + "8") && t.skipped() == 0,
                    t.label + "without WEIGH_EXPR does not treat a NaN full score as undefined: the sum reads it as zero and the candidate is ranked ["
                            + t.log() + ", count " + t.skipped() + ", ranked " + t.ranked(cand + "8") + "]");

            // An undefined TF value of the current block: the failure names the pcauchy call that
            // gave it, after the Critp.final call, and not a rebuilt Critp.final call alone.
            t.setup(3, 2, true, true);
            t.scores("0.3", "0.5, 0.6, 0.9", "0.5, 0.6, 0.9", "0");
            need("{ pcauchy <- function(...) NaN; TRUE }");
            Throwable tfThrown = null;
            try {
                t.top();
            } catch (Throwable e) {
                tfThrown = e;
            } finally {
                need("{ rm(pcauchy); TRUE }");
                irv.TFtargetmap = null;
            }
            check(failed(tfThrown, "is undefined", "call=Critp.final(Ic,Jc,", ") then pcauchy(", "block=1,2,3,4,5/1,2,3,4,5;"),
                    t.label + "names the pcauchy call for an undefined TF value of the current block [" + line(tfThrown) + "]");
        }
        irv.TFtargetmap = null;
        irv.prm.WEIGH_EXPR = true;
        need("{ Critp.final <- issue11_original; TRUE }");
    }

    /* a TF map with n genes, labelled like labels(n), and three TFs */
    static SimpleMatrix tfMap(int n) {
        double[][] ranks = new double[n][3];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < 3; j++)
                ranks[i][j] = ((i * 7 + j * 3) % 10) / 10.0;
        return new SimpleMatrix(ranks);
    }

    /* gene labels 1 to n, the labels SimpleMatrix gives a matrix without names */
    static String[] labels(int n) {
        String[] l = new String[n];
        for (int i = 0; i < n; i++) l[i] = String.valueOf(i + 1);
        return l;
    }

    /* ---- TF and feature p-values (issue 47) ---- */
    // After Critp.final the TF and the feature criterion each ask R for one p-value, with
    // pcauchy. Here Critp.final returns a valid zero result and pcauchy is replaced in R's
    // global environment by a function returning a fixed result. Only one numeric value is a
    // valid p-value; zero is one.
    static void scalarResults() throws Throwable {
        System.out.println("== TF and feature p-values: one numeric value or a failed score ==");
        final int[] genes = {1, 2, 3, 4};
        final int[] exps = {1, 2, 3};
        final String block = "block=1,2,3,4/1,2,3;";
        final ObtainNullValues realNulls = irv.onv;
        irv.onv = new ObtainNullValues(irv.Rengine, irv.prm, false) {
            public void setCriteriaNull() {
            }

            public void setPreCriteriaNull() {
            }

            public void setCurNull(int[] g, int[] e, Criterion crit) {
            }
        };
        final int mean = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("MEANnonull") + 1;
        // the calibrated feature criterion: featnonull asks R for no p-value (issue 58)
        final int feat = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("feat") + 1;
        if (mean == 0 || feat == 0) throw new IllegalStateException("missing criterion label");
        final Criterion tfCrit = new Criterion(mean, true, true, new int[]{0, 0, 0}, true, false);
        final Criterion featCrit = new Criterion(feat, true, true, new int[]{0, 0, 0}, false, false);
        sanity(tfCrit.isTFCrit && featCrit.isFeatureCrit, "the two criteria carry a TF part and a feature part");
        final int[][] features = new int[14][4];
        for (int i = 0; i < 14; i++)
            for (int j = 0; j < 4; j++)
                features[i][j] = (i + j) % 2;
        String[][] rejected = {
                {"an R error", "stop('issue 47 probe forced error')"},
                {"NULL", "NULL"},
                {"an empty vector", "numeric(0)"},
                {"a character value", "'0.5'"},
                {"two values", "c(0.2, 0.3)"},
                {"a 1 by 1 matrix", "matrix(0.5, 1, 1)"},
                {"a one-element array", "array(0.5, 1)"},
                {"a value with a class", "structure(0.5, class = 'Date')"},
        };
        // An integer is read as that number. Before issue 47 was fixed JRI's asDouble gave 0.0
        // for any integer result, so an integer one read as zero.
        String[][] accepted = {
                {"a real zero", "0", "0"},
                {"a p-value of 0.25", "0.25", "0.25"},
                {"an integer zero", "0L", "0"},
                {"an integer one", "1L", "1"},
                {"a named value", "c(p = 0.25)", "0.25"},
        };
        try {
            for (int k = 0; k < 2; k++) {
                final boolean tf = k == 0;
                final String what = tf ? "TF" : "feature";
                final Criterion crit = tf ? tfCrit : featCrit;
                final int slot = tf ? ValueBlock_STATIC.TF_IND : ValueBlock_STATIC.feat_IND;
                irv.TFtargetmap = tf ? tfMap(14) : null;
                for (int c = 0; c < rejected.length + accepted.length; c++) {
                    boolean reject = c < rejected.length;
                    String[] cs = reject ? rejected[c] : accepted[c - rejected.length];
                    fix("x <- numeric(10); list(x, x)");
                    need("{ pcauchy <- function(...) " + cs[1] + "; TRUE }");
                    Throwable thrown = null;
                    double[][] got = null;
                    try {
                        got = ComputeCrit.compute(irv, genes, exps, irv.prm, crit, labels(14), tf ? null : features, false);
                    } catch (Throwable t) {
                        thrown = t;
                    } finally {
                        need("{ rm(pcauchy); TRUE }");
                    }
                    // For the feature criterion computeOne hands the two vectors back swapped, so
                    // the p-value sits in the second one. That swap is issue 22 and is not changed.
                    double p = got == null ? Double.NaN : got[tf ? 0 : 1][slot];
                    String seen = thrown == null ? "returned " + (got == null ? "null" : String.valueOf(p)) : line(thrown);
                    if (reject) {
                        boolean ok = failed(thrown, "call=pcauchy(", block);
                        if (c == 0)
                            ok = ok && line(thrown).contains("R error=Error in pcauchy(") && line(thrown).contains("issue 47 probe forced error");
                        check(ok, "the " + what + " p-value read fails on " + cs[0] + " (" + cs[1] + ") [" + seen + "]");
                    } else {
                        check(thrown == null && got != null && p == Double.parseDouble(cs[2]),
                                "the " + what + " p-value read returns " + cs[0] + " unchanged [" + seen + "]");
                    }
                }
            }
        } finally {
            irv.TFtargetmap = null;
            irv.onv = realNulls;
            need("{ Critp.final <- issue11_original; TRUE }");
        }
        check(need("identical(pcauchy, stats::pcauchy)").asBool().isTRUE(), "probe left R's pcauchy in place");
    }

    /* the inverted mean pairwise Hamming distance of the feature rows of the genes, as the
       feature criterion defines its raw score */
    static double rawFeatureScore(int[] genes, int[][] features) {
        int pairs = 0;
        int sum = 0;
        for (int i = 0; i < genes.length; i++)
            for (int j = i + 1; j < genes.length; j++) {
                int[] a = features[genes[i] - 1];
                int[] b = features[genes[j] - 1];
                for (int k = 0; k < a.length; k++)
                    if (a[k] != b[k]) sum++;
                pairs++;
            }
        return 1.0 / ((double) sum / pairs + 1.0);
    }

    /* ---- feature criteria with no feature null table (issue 58) ---- */
    // Nothing is replaced here: the real Critp.final, the real null-value object of the start-up
    // and R's own pcauchy. The fixture names no feature null table, so R holds
    // nullFeatData <- NULL. featnonull expects no table: it is scored with the raw value and R
    // is not asked for a p-value. The calibrated criterion feat expects a table: without one
    // its p-value cannot be read, and that is a failed score.
    static void featureWithoutNullTable() throws Throwable {
        System.out.println("== Feature criteria with no feature null table: featnonull is scored, feat fails ==");
        final int[] genes = {1, 2, 3, 4};
        final int[] exps = {1, 2, 3};
        final int nonull = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("featnonull") + 1;
        final int calibrated = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("feat") + 1;
        if (nonull == 0 || calibrated == 0) throw new IllegalStateException("missing criterion label");
        final Criterion noNullCrit = new Criterion(nonull, false, true, new int[]{0, 0, 0}, false, false);
        final Criterion calibratedCrit = new Criterion(calibrated, false, true, new int[]{0, 0, 0}, false, false);
        final int[][] features = new int[14][4];
        for (int i = 0; i < 14; i++)
            for (int j = 0; j < 4; j++)
                features[i][j] = (i * (j + 1)) % 3 == 0 ? 1 : 0;
        final double raw = rawFeatureScore(genes, features);
        sanity(noNullCrit.isFeatureCrit && calibratedCrit.isFeatureCrit && irv.onv.meanFeatNull == null
                        && need("identical(pcauchy, stats::pcauchy)").asBool().isTRUE() && need("identical(Critp.final, issue11_original)").asBool().isTRUE(),
                "both criteria carry a feature part, no feature null table is loaded, and nothing in R is replaced");
        sanity(raw > 0 && raw < 1, "the genes differ in their features, so the raw feature score is below one [" + raw + "]");

        Throwable thrown = null;
        double[][] got = null;
        try {
            got = ComputeCrit.compute(irv, genes, exps, irv.prm, noNullCrit, labels(14), features, false);
        } catch (Throwable t) {
            thrown = t;
        }
        // computeOne hands the two vectors back swapped for a feature criterion (issue 22, not
        // changed): the raw score is in the first vector, where the combined score reads it.
        check(thrown == null && got != null && got[0][ValueBlock_STATIC.feat_IND] == raw && got[1][ValueBlock_STATIC.feat_IND] == 0.0,
                "featnonull with no feature null table is scored with the raw feature value " + raw + " ["
                        + (thrown == null ? show(got) : line(thrown)) + "]");

        need("{ issue11_pcauchy <- 0L; pcauchy <- function(...) { issue11_pcauchy <<- issue11_pcauchy + 1L; stats::pcauchy(...) }; TRUE }");
        int asked = -1;
        Throwable countedThrown = null;
        try {
            ComputeCrit.compute(irv, genes, exps, irv.prm, noNullCrit, labels(14), features, false);
        } catch (Throwable t) {
            countedThrown = t;
        } finally {
            asked = need("issue11_pcauchy").asIntArray()[0];
            need("{ rm(pcauchy); TRUE }");
        }
        // zero calls only count if the evaluation completed: one that failed early asks nothing either
        check(countedThrown == null && asked == 0, "featnonull completes without asking R for a p-value [pcauchy calls " + asked
                + (countedThrown == null ? "" : ", the evaluation failed: " + line(countedThrown)) + "]");

        thrown = null;
        got = null;
        try {
            got = ComputeCrit.compute(irv, genes, exps, irv.prm, calibratedCrit, labels(14), features, false);
        } catch (Throwable t) {
            thrown = t;
        }
        // since issue 178 the missing table is named before R is asked
        check(failed(thrown, "no calibration for feat in the criterion feat at 4 genes: no null table of feat is loaded", "block=1,2,3,4/1,2,3;"),
                "the calibrated criterion feat with no feature null table is a failed score, and the message names the table ["
                        + (thrown == null ? "returned " + show(got) : line(thrown)) + "]");
        check(need("identical(pcauchy, stats::pcauchy)").asBool().isTRUE(), "probe left R's pcauchy in place after the feature checks");

        // The same two criteria with a feature null table that loads (issue 81). The table is
        // the committed fixture, read by a new null-value object as a run would read it.
        System.out.println("== Feature criteria with a feature null table that loads: both returned vectors ==");
        final String fixtureDir = System.getProperty("issue11.fixtureDir");
        if (fixtureDir == null) throw new IllegalStateException("missing -Dissue11.fixtureDir");
        final ObtainNullValues noTable = irv.onv;
        final String keepMean = irv.prm.MEANFEAT_PATH, keepSd = irv.prm.SDFEAT_PATH;
        try {
            irv.prm.MEANFEAT_PATH = fixtureDir + "/null_table_mean.txt";
            irv.prm.SDFEAT_PATH = fixtureDir + "/null_table_halfIQR.txt";
            // The constructor loads the table. The expression null tables of the run's own
            // criteria are not needed here and are not looked up again.
            irv.onv = new ObtainNullValues(irv.Rengine, irv.prm, false) {
                public void setCriteriaNull() {
                }

                public void setPreCriteriaNull() {
                }
            };
            sanity(irv.onv.meanFeatNull != null && irv.onv.sdFeatNull != null && irv.onv.meanFeatNull.length == 12
                            && irv.onv.meanFeatNull[2] == 0.32 && irv.onv.sdFeatNull[2] == 0.054,
                    "the feature null table of the fixture loads, with the values of the fixture");
            irv.onv.setCurNull(genes, exps, calibratedCrit);
            final double p = need("pcauchy(" + raw + ", nullFeatData[1], nullFeatData[2])").asDoubleArray()[0];
            sanity(p > 0 && p < 1 && p != raw, "R's p-value of the raw score against the loaded table is a number between 0 and 1 [" + p + "]");
            final double[] rawOnly = new double[10];
            rawOnly[ValueBlock_STATIC.feat_IND] = raw;
            final double[] pOnly = new double[10];
            pOnly[ValueBlock_STATIC.feat_IND] = p;

            need("{ issue11_pcauchy <- 0L; pcauchy <- function(...) { issue11_pcauchy <<- issue11_pcauchy + 1L; stats::pcauchy(...) }; TRUE }");
            thrown = null;
            got = null;
            asked = -1;
            try {
                got = ComputeCrit.compute(irv, genes, exps, irv.prm, noNullCrit, labels(14), features, false);
            } catch (Throwable t) {
                thrown = t;
            } finally {
                asked = need("issue11_pcauchy").asIntArray()[0];
                need("{ rm(pcauchy); TRUE }");
            }
            // Before issue 58 was fixed the second vector held R's p-value in the feature slot
            // when a table was loaded. Nothing reads that slot. It is zero now, as without a table.
            check(thrown == null && got != null && Arrays.equals(got[0], rawOnly) && Arrays.equals(got[1], new double[10]) && asked == 0,
                    "featnonull with a loaded feature null table returns the raw value in the first vector, zeros in the second, and asks R for no p-value ["
                            + (thrown == null ? show(got) : line(thrown)) + ", pcauchy calls " + asked + "]");

            thrown = null;
            got = null;
            try {
                got = ComputeCrit.compute(irv, genes, exps, irv.prm, calibratedCrit, labels(14), features, false);
            } catch (Throwable t) {
                thrown = t;
            }
            check(thrown == null && got != null && Arrays.equals(got[0], rawOnly) && Arrays.equals(got[1], pOnly),
                    "feat with a loaded feature null table returns the raw value in the first vector and R's p-value in the second ["
                            + (thrown == null ? show(got) : line(thrown)) + "]");
        } finally {
            irv.prm.MEANFEAT_PATH = keepMean;
            irv.prm.SDFEAT_PATH = keepSd;
            irv.onv = noTable;
        }
        check(need("identical(pcauchy, stats::pcauchy)").asBool().isTRUE(), "probe left R's pcauchy in place after the loaded-table checks");
    }

    /* ---- the record of the block and the R calls of a score (issue 62) ---- */
    static void record() throws Throwable {
        System.out.println("== The record of a score: one evaluation, its own copy of the block, cleared once read ==");
        final ObtainNullValues realNulls = irv.onv;
        irv.onv = new ObtainNullValues(irv.Rengine, irv.prm, false) {
            public void setCriteriaNull() {
            }

            public void setPreCriteriaNull() {
            }

            public void setCurNull(int[] g, int[] e, Criterion crit) {
            }
        };
        final int mean = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("MEANnonull") + 1;
        final int feat = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("feat") + 1;
        final Criterion plain = new Criterion(mean, true, true, new int[]{0, 0, 0}, false, false);
        final Criterion featCrit = new Criterion(feat, true, true, new int[]{0, 0, 0}, false, false);
        final int[][] features = new int[14][4];
        try {
            fix("x <- numeric(10); list(x, x)");

            // A Java exception after an R call that succeeded: the feature data are empty, so
            // the feature part throws after Critp.final has returned. No R call is in progress.
            Throwable thrown = null;
            try {
                ComputeCrit.compute(irv, new int[]{1, 2, 3, 4}, new int[]{1, 2, 3}, irv.prm, featCrit, labels(14), new int[0][], false);
            } catch (Throwable t) {
                thrown = t;
            }
            String described = Issue11Checks.described(mainMiner, thrown);
            check(thrown != null && !Issue11Checks.isFailure(thrown) && calls() == 1 && described.contains("; call=none; ") && described.contains("; block=1,2,3,4/1,2,3; "),
                    "a Java exception after Critp.final has returned is reported for its block and with no R call [" + described + "]");
            String left = Issue11Checks.callsFor(new int[]{1, 2, 3, 4}, new int[]{1, 2, 3});
            check(left == null, "the record is cleared once the failure has been described [" + left + "]");

            // The record holds its own copy of the block.
            int[] g = {1, 2, 3, 4};
            int[] e = {1, 2, 3};
            ComputeCrit.compute(irv, g, e, irv.prm, plain, labels(14), null, false);
            String recorded = Issue11Checks.callsFor(g, e);
            g[0] = 9;
            String changed = Issue11Checks.callsFor(g, e);
            check(recorded != null && recorded.startsWith("Critp.final(Ic,Jc,") && changed == null,
                    "the calls of a score are not returned for the caller's array after it was changed to another block [before: "
                            + (recorded == null ? "null" : recorded.substring(0, Math.min(recorded.length(), 18))) + "..., after: " + changed + "]");

            // A direct call of the feature helper has no record of its own and must not add its
            // call to the record of the block scored before it.
            int[] g2 = {1, 2, 3, 4};
            ComputeCrit.compute(irv, g2, e, irv.prm, plain, labels(14), null, false);
            String before = Issue11Checks.callsFor(g2, e);
            // The helper must also have done its work (issue 83): a helper that did nothing would
            // leave the record alone too. pcauchy is replaced by a function that counts its calls
            // and returns 0.25; the three genes have the same features, so the raw value is 1.
            need("{ issue11_pcauchy <- 0L; pcauchy <- function(...) { issue11_pcauchy <<- issue11_pcauchy + 1L; 0.25 }; TRUE }");
            Throwable helperThrown = null;
            double[][] helped = null;
            int helperAsked = -1;
            try {
                java.util.ArrayList data = new java.util.ArrayList();
                data.add(new double[10]);
                data.add(new double[10]);
                Method helper = ComputeCrit.class.getMethod("computeFeatWithNull", InitRandVar.class, java.util.ArrayList.class, int[].class, int[].class, int[][].class, boolean.class);
                helped = (double[][]) invoke(helper, null, irv, data, new int[]{5, 6, 7}, new int[]{1, 2}, features, false);
            } catch (Throwable t) {
                helperThrown = t;
            } finally {
                helperAsked = need("issue11_pcauchy").asIntArray()[0];
                need("{ rm(pcauchy); TRUE }");
            }
            String after = Issue11Checks.callsFor(g2, e);
            check(helperThrown == null && helperValues(helped) && helperAsked == 1 && before != null && before.equals(after) && !after.contains("pcauchy("),
                    "a direct call of the feature helper returns the feature value from one call of pcauchy and adds nothing to the record of the block scored before ["
                            + (helperThrown != null ? String.valueOf(helperThrown) : helperShown(helped, helperAsked) + ", pcauchy in the record: " + (after != null && after.contains("pcauchy("))) + "]");

            // The same after an evaluation that failed and whose failure the caller caught itself,
            // as the scoring tools do (issue 79). No miner has described the failure, so the
            // record of the failed block is still there. The direct call must leave it alone.
            int[] g3 = {1, 2, 3, 4};
            fix("stop('issue 79 probe forced error')");
            Throwable failedScore = null;
            try {
                ComputeCrit.compute(irv, g3, e, irv.prm, plain, labels(14), null, false);
            } catch (Throwable t) {
                failedScore = t;
            }
            String beforeFailed = Issue11Checks.callsFor(g3, e);
            need("{ issue11_pcauchy <- 0L; pcauchy <- function(...) { issue11_pcauchy <<- issue11_pcauchy + 1L; 0.25 }; TRUE }");
            Throwable helperThrown2 = null;
            double[][] helped2 = null;
            int helperAsked2 = -1;
            try {
                java.util.ArrayList data = new java.util.ArrayList();
                data.add(new double[10]);
                data.add(new double[10]);
                Method helper = ComputeCrit.class.getMethod("computeFeatWithNull", InitRandVar.class, java.util.ArrayList.class, int[].class, int[].class, int[][].class, boolean.class);
                helped2 = (double[][]) invoke(helper, null, irv, data, new int[]{5, 6, 7}, new int[]{1, 2}, features, false);
            } catch (Throwable t) {
                helperThrown2 = t;
            } finally {
                helperAsked2 = need("issue11_pcauchy").asIntArray()[0];
                need("{ rm(pcauchy); TRUE }");
            }
            String afterFailed = Issue11Checks.callsFor(g3, e);
            check(Issue11Checks.isFailure(failedScore) && helperThrown2 == null && helperValues(helped2) && helperAsked2 == 1
                            && beforeFailed != null && beforeFailed.startsWith("Critp.final(Ic,Jc,")
                            && beforeFailed.equals(afterFailed) && !afterFailed.contains("pcauchy("),
                    "after a failed evaluation that the caller caught, a direct call of the feature helper returns the feature value from one call of pcauchy and adds nothing to the record of the failed block ["
                            + (helperThrown2 != null ? String.valueOf(helperThrown2) : helperShown(helped2, helperAsked2) + ", pcauchy in the record: " + (afterFailed != null && afterFailed.contains("pcauchy("))) + "]");
        } finally {
            irv.onv = realNulls;
            need("{ Critp.final <- issue11_original; TRUE }");
        }
    }

    /* What the direct call of the feature helper must return: the p-value from the replaced
       pcauchy in the first vector and the raw value in the second, both in the feature slot. */
    static boolean helperValues(double[][] got) {
        return got != null && got.length == 2 && got[0] != null && got[1] != null && got[0].length == 10 && got[1].length == 10
                && got[0][ValueBlock_STATIC.feat_IND] == 0.25 && got[1][ValueBlock_STATIC.feat_IND] == 1.0;
    }

    static String helperShown(double[][] got, int asked) {
        return (got == null || got.length != 2 || got[0] == null || got[1] == null ? "no values"
                : "p-value " + got[0][ValueBlock_STATIC.feat_IND] + ", raw value " + got[1][ValueBlock_STATIC.feat_IND]) + ", pcauchy calls " + asked;
    }

    /* ---- the description of a missing throwable (issue 83) ---- */
    // MinerFailure.describe is public and is given whatever a caller caught. With no throwable
    // it must return a fixed text, and a failure made from none must still give its line.
    static void describeNothing() {
        System.out.println("== The description of a missing throwable ==");
        String got;
        String line;
        try {
            Class failure = Class.forName(Issue11Checks.FAILURE_CLASS);
            got = String.valueOf(invoke(failure.getMethod("describe", Throwable.class), null, (Object) null));
            line = Issue11Checks.line((Throwable) invoke(failure.getMethod("from", Throwable.class, String.class, String.class, String.class, int[].class, int[].class),
                    null, null, null, "probe", null, new int[]{1, 2}, new int[]{3}));
        } catch (Throwable t) {
            got = "threw " + t;
            line = "none";
        }
        check("null".equals(got) && line.equals("MAK FAILED exit=1; sequence=none; stage=probe; reason=null; call=none; block=1,2/3; R error=none; start=none; report=none"),
                "a missing throwable is described by the fixed text null, and a failure made from it gives its line [" + got + "; " + line + "]");
    }

    /* ---- whole runs in this JVM: a miner used again, and a block with no experiments ---- */
    // Issues 61 and 62. These run the real Miner.run. They are only run on a jar that has the
    // failure type: older code handles an exception in run differently, and the two failed
    // starts below are made by taking away what run needs, which is not safe to try there.
    static void wholeRuns() throws Throwable {
        System.out.println("== Whole runs: a miner that is used again, and a block with no experiments ==");
        final String[] names = {
                "a failed start of a miner that completed a run before names no block of the earlier run",
                "a failed start of a miner used again writes the report with the same line and no trajectory",
                "a failure on a block with no experiments gives the failure line with the original reason and the block",
                "a failure on a block with no experiments writes the report with the same line",
                "a block with no experiments or no genes is formatted with an empty side",
                "a failure whose cause cannot describe itself still gives the failure line, with the stage and the block",
                "a failure whose cause cannot describe itself still writes the report, with a note in place of the stack trace",
        };
        if (!Issue11Checks.failureTypePresent()) {
            for (int i = 0; i < names.length; i++)
                check(false, names[i] + " [not run: this jar has no failure type]");
            return;
        }
        final Parameters p = irv.prm;
        final java.io.File report = new java.io.File(p.OUTDIR + (p.OUTPREFIX != null ? p.OUTPREFIX : "") + p.RANDOM_SEED + "_" + p.CHECKSUM_SEED + "_run_failed.txt");
        final java.util.ArrayList[] start = p.INIT_BLOCKS;
        final SimpleMatrix matrix = back.expr_matrix;
        sanity(start != null && start.length == 2 && start[0].size() == 4 && start[1].size() == 3 && !report.exists(),
                "the fixture starts on four genes and three experiments, and no failure report exists yet");

        // a complete run, then a start of the same miner that fails before its block exists
        final Miner used = new Miner(back);
        used.initStoreVarforRun();
        used.run();
        final String last = used.VBPCandidate == null ? null : used.VBPCandidate.blockId();
        sanity(used.trajectory.size() >= 2 && last != null && !report.exists(), "the first run of the miner completed and made moves [trajectory "
                + used.trajectory.size() + " blocks, last block " + last + "]");
        Throwable thrown = null;
        try {
            p.INIT_BLOCKS = null;
            used.initStoreVarforRun();
            used.run();
        } catch (Throwable t) {
            thrown = t;
        } finally {
            p.INIT_BLOCKS = start;
        }
        check(failed(thrown, "; stage=start-up; ", "reason=java.lang.NullPointerException", "; call=none; block=none; "),
                names[0] + " [" + line(thrown) + "]");
        String text = report.isFile() ? new String(java.nio.file.Files.readAllBytes(report.toPath()), java.nio.charset.StandardCharsets.UTF_8) : null;
        check(Issue11Checks.isFailure(thrown) && text != null && text.startsWith(line(thrown) + "\n") && text.contains("\ntrajectory so far: 0 blocks\n"),
                names[1] + " [" + (text == null ? "no report" : text.split("\n").length + " lines") + "]");
        report.delete();

        // a start block with no experiments, and no data to read: run fails with that block current
        final Miner fresh = new Miner(back);
        fresh.initStoreVarforRun();
        thrown = null;
        try {
            p.INIT_BLOCKS = new java.util.ArrayList[]{start[0], new java.util.ArrayList()};
            back.expr_matrix = null;
            fresh.run();
        } catch (Throwable t) {
            thrown = t;
        } finally {
            p.INIT_BLOCKS = start;
            back.expr_matrix = matrix;
        }
        check(failed(thrown, "; stage=start-up; ", "reason=java.lang.NullPointerException", "; call=none; block=1,2,3,4/; "),
                names[2] + " [" + (Issue11Checks.isFailure(thrown) ? line(thrown) : String.valueOf(thrown)) + "]");
        text = report.isFile() ? new String(java.nio.file.Files.readAllBytes(report.toPath()), java.nio.charset.StandardCharsets.UTF_8) : null;
        check(Issue11Checks.isFailure(thrown) && text != null && text.startsWith(line(thrown) + "\n") && text.contains("\nreason: java.lang.NullPointerException"),
                names[3] + " [" + (text == null ? "no report" : text.split("\n").length + " lines") + "]");
        report.delete();

        // Issue 80: the search throws something whose toString throws itself. Printing or
        // formatting it anywhere must not cost the failure line or the report.
        final Miner undescribed = new Miner(back);
        undescribed.initStoreVarforRun();
        final ObtainNullValues realNulls = irv.onv;
        thrown = null;
        try {
            irv.onv = new ObtainNullValues(irv.Rengine, p, false) {
                public void setCriteriaNull() {
                }

                public void setPreCriteriaNull() {
                }

                public void setCurNull(int[] g, int[] e, Criterion crit) {
                    throw new Unprintable();
                }
            };
            undescribed.run();
        } catch (Throwable t) {
            thrown = t;
        } finally {
            irv.onv = realNulls;
        }
        // nothing here may turn the thrown object into text unless it is the failure type
        final boolean described = Issue11Checks.isFailure(thrown);
        final String seenLine = described ? line(thrown) : thrown == null ? "nothing was thrown" : "run threw " + thrown.getClass().getName() + " itself";
        check(described && failed(thrown, "; stage=starting block; ", "; reason=" + Unprintable.class.getName() + "; ", "; block=1,2,3,4/1,2,3; "),
                names[5] + " [" + seenLine + "]");
        text = report.isFile() ? new String(java.nio.file.Files.readAllBytes(report.toPath()), java.nio.charset.StandardCharsets.UTF_8) : null;
        check(described && text != null && text.startsWith(seenLine + "\n") && text.contains("\nthe stack trace could not be formatted: " + Unprintable.class.getName() + "\n"),
                names[6] + " [" + (text == null ? "no report" : text.split("\n").length + " lines") + "]");
        report.delete();

        String noExps = Issue11Checks.scoreLine("probe", "probe call", new int[]{1, 2}, new int[0]);
        String noGenes = Issue11Checks.scoreLine("probe", "probe call", new int[0], new int[]{3});
        check(noExps.contains("; reason=probe; call=probe call; block=1,2/; ") && noGenes.contains("; block=/3; "),
                names[4] + " [" + noExps + " | " + noGenes + "]");
    }

    /* Something that cannot be turned into text: its toString throws the object itself. */
    static final class Unprintable extends RuntimeException {
        public String toString() {
            throw this;
        }
    }

    /* ---- pin for issue 22 ---- */
    // ValueBlockPre.reconcileCritVals replaces a zero calibrated value by the raw value, but only
    // in the first two slots, and it changes the calibrated array in place. That is left to
    // issue 22. This pins the present behaviour so that the score validation does not alter it.
    static void reconcilePin() {
        System.out.println("== Pin: ValueBlockPre.reconcileCritVals, unchanged by this fix (issue 22) ==");
        double[] calibrated = {0, 0, 0, 0.4, 0, 0, 0, 0, 0, 0};
        double[] raw = {0.7, 0.8, 0.9, 0.1, 0, 0, 0, 0, 0, 0};
        double[] ret = ValueBlockPre.reconcileCritVals(new double[][]{calibrated, raw}, false);
        check(ret == calibrated && Arrays.equals(ret, new double[]{0.7, 0.8, 0, 0.4, 0, 0, 0, 0, 0, 0}),
                "a zero in slots 0 and 1 is replaced by the raw value, a zero in slot 2 is kept [" + Arrays.toString(ret) + "]");
        double[] calibrated2 = {0.2, 0, 0.3, 0, 0, 0, 0, 0, 0, 0};
        double[] raw2 = {0.7, 0, 0.9, 0, 0, 0, 0, 0, 0, 0};
        double[] ret2 = ValueBlockPre.reconcileCritVals(new double[][]{calibrated2, raw2}, false);
        check(ret2 == calibrated2 && Arrays.equals(ret2, new double[]{0.2, 0, 0.3, 0, 0, 0, 0, 0, 0, 0}),
                "non-zero calibrated values and a zero with a zero raw value are kept [" + Arrays.toString(ret2) + "]");
    }
}
