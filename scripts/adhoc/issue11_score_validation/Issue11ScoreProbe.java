// Date: 2026-12-25, extended 2026-12-26
// Issue: realmarcin/MAK #11 (score validation and failure propagation), with part of #4, and
//        #47, #49, #50.
// Purpose: Site-level regression probe with real JRI. It starts R through MAK's own start-up on
//        the synthetic fixture, then calls the real ComputeCrit.compute and the real runCrit and
//        getTopList of Miner and MinerFast (private methods by reflection) while Critp.final in
//        R is replaced by a function returning a fixed result. It reads the TF and the feature
//        p-value while pcauchy in R is replaced the same way. It also scores the sparse-column
//        fixture with the real Critp.final, and pins the present behaviour of
//        ValueBlockPre.reconcileCritVals. No search is run and no file is written.
// Inputs: -Dissue11.params=FILE (parameter file for the main fixture, made by the runner),
//        -Dissue11.sparseRdata=FILE (Rdata of the sparse fixture), optional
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

        final Miner miner = new Miner(back);
        miner.initStoreVarforRun();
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
                {"a bare numeric vector", "numeric(10)"},
                {"a one-element list", "list(numeric(10))"},
                {"a three-element list", "list(numeric(10), numeric(10), numeric(10))"},
                {"vectors of length 9", "list(numeric(9), numeric(9))"},
                {"vectors of length 11", "list(numeric(11), numeric(11))"},
                {"a second vector of length 9", "list(numeric(10), numeric(9))"},
                {"character vectors", "list(as.character(1:10), as.character(1:10))"},
                {"a list of lists", "list(as.list(1:10), as.list(1:10))"},
                {"logical vectors", "list(rep(TRUE, 10), rep(TRUE, 10))"},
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
        };
        double[][][] want = {
                {{0.11, 0.22, 0.33, 0.44, 0.55, 0.66, 0.77, 0.88, 0.99, 0.5}, {1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5}},
                {new double[10], new double[10]},
                {{1, 2, 3, 4, 5, 6, 7, 8, 9, 10}, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}},
                {{0.5, nan, 0, 0, 0, 0, 0, 0, 0, 0}, {1.5, nan, 0, 0, 0, 0, 0, 0, 0, 0}},
                {{nan, 2, 3, 4, 5, 6, 7, 8, 9, 10}, {0, 1, 2, 3, 4, 5, 6, 7, 8, 9}},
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
        final int feat = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("featnonull") + 1;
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
        };
        String[][] accepted = {
                {"a real zero", "0", "0"},
                {"a p-value of 0.25", "0.25", "0.25"},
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
