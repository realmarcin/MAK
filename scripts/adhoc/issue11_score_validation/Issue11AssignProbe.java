// Date: 2026-12-25
// Issue: realmarcin/MAK #11 (score validation and failure propagation), with part of #4.
// Purpose: Site-level regression probe for a failed Rengine.assign on the scoring path. An
//        assign cannot be made to fail from R: JRI returned true even for a locked binding. So
//        after MAK's own start-up this probe puts a second engine object in MAK's engine field.
//        It talks to the same R, and its assign returns false on a chosen call. The probe then
//        calls the real ComputeCrit.compute, and the real runCrit, setGenesExps and getTopList
//        of Miner and MinerFast. It runs in its own JVM because the stand-in becomes JRI's
//        main engine.
// Inputs: -Dissue11.params=FILE (parameter file for the main fixture, made by the runner),
//        optional -Dissue11.expected.jar=PATH. A MAK jar and JRI.jar on the class path, libjri
//        on java.library.path, R_HOME, and R_LIBS if needed.
// Outputs: a log on standard output with one PASS or FAIL line per check and a summary line.
//        Exit status 0 when every check passes, 1 when a check fails, 2 when the probe itself
//        could not run. It writes no files.
// Run it through issue11_run_tests.sh in this directory.
package DataMining;

import mathy.SimpleMatrix;
import org.rosuda.JRI.Rengine;

import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.util.Arrays;

import static DataMining.Issue11Checks.check;
import static DataMining.Issue11Checks.failed;
import static DataMining.Issue11Checks.line;
import static DataMining.Issue11Checks.need;
import static DataMining.Issue11Checks.sanity;

public class Issue11AssignProbe {

    /* A second engine object for the R that is already running. assign returns false on the
       chosen call of the chosen variable and passes every other call through. */
    static final class FailingAssign extends Rengine {
        String name = null;
        int failAt = 0;
        int seen = 0;

        FailingAssign() {
            super();
        }

        void failOn(String name, int nth) {
            this.name = name;
            this.failAt = nth;
            this.seen = 0;
        }

        public boolean assign(String sym, int[] val) {
            if (sym.equals(name)) {
                seen++;
                if (seen == failAt) return false;
            }
            return super.assign(sym, val);
        }
    }

    static FailingAssign engine;
    static InitRandVar irv;

    public static void main(String[] args) {
        Throwable error = null;
        try {
            run();
        } catch (Throwable t) {
            error = t;
        }
        Issue11Checks.finish("ASSIGN PROBE", error);
    }

    static Object invoke(Method m, Object target, Object... a) throws Throwable {
        try {
            return m.invoke(target, a);
        } catch (InvocationTargetException e) {
            throw e.getCause();
        }
    }

    static Method privateMethod(Class c, String name, Class... types) throws Exception {
        Method m = c.getDeclaredMethod(name, types);
        m.setAccessible(true);
        return m;
    }

    /* name of the method that created the failure */
    static String thrower(Throwable t) {
        if (t == null) return "none";
        StackTraceElement[] st = t.getStackTrace();
        for (int i = 0; i < st.length; i++)
            if (!st[i].getClassName().equals(Issue11Checks.FAILURE_CLASS))
                return st[i].getClassName() + "." + st[i].getMethodName();
        return "unknown";
    }

    static int calls() {
        return need("issue11_calls").asIntArray()[0];
    }

    static void run() throws Throwable {
        Issue11Checks.origins(
                new Class[]{Issue11AssignProbe.class, ComputeCrit.class, Miner.class, MinerFast.class, Rengine.class},
                new Class[]{ComputeCrit.class, Miner.class, MinerFast.class});

        System.out.println("== MAK start-up, then the stand-in engine ==");
        final RunMinerBack back = new RunMinerBack(System.getProperty("issue11.params"), false);
        irv = back.irv;
        Issue11Checks.R = irv.Rengine;
        need("{ issue11_original <- Critp.final; issue11_calls <- 0L; " +
                "Critp.final <- function(...) { issue11_calls <<- issue11_calls + 1L; x <- c(0.5, numeric(9)); list(x, x) }; TRUE }");
        engine = new FailingAssign();
        engine.addMainLoopCallbacks(new TextConsole());
        irv.Rengine = engine;
        Issue11Checks.R = engine;
        sanity(Arrays.equals(need("dim(expr_data)").asIntArray(), new int[]{14, 12}), "the stand-in engine reaches the R that MAK started");
        engine.failOn("Ic", 1);
        boolean first = engine.assign("Ic", new int[]{7});
        boolean second = engine.assign("Ic", new int[]{8});
        sanity(!first && second && need("Ic").asIntArray()[0] == 8, "the stand-in engine fails exactly the chosen assign");

        final int[] genes = {1, 2, 3, 4};
        final int[] exps = {1, 2, 3};
        final String block = "block=1,2,3,4/1,2,3";
        final Criterion crit = irv.prm.precrit;
        final Miner miner = new Miner(back);
        miner.initStoreVarforRun();
        RunMinerBackFast backFast = new RunMinerBackFast();
        backFast.irv = irv;
        backFast.orig_prm = back.orig_prm;
        backFast.expr_matrix = back.expr_matrix;
        backFast.gene_labels = back.gene_labels;
        final MinerFast minerFast = new MinerFast(backFast);
        minerFast.initStoreVarforRun();

        System.out.println("== A failed assign ends the scoring call before R is asked for a score ==");
        String[] vars = {"Ic", "Jc"};
        for (int v = 0; v < vars.length; v++) {
            for (int s = 0; s < 3; s++) {
                String name = s == 0 ? "ComputeCrit.compute" : s == 1 ? "Miner.runCrit" : "MinerFast.runCrit";
                need("{ issue11_calls <- 0L; TRUE }");
                engine.failOn(vars[v], 1);
                Throwable thrown = null;
                try {
                    if (s == 0)
                        ComputeCrit.compute(irv, genes, exps, irv.prm, crit, back.gene_labels, null, false);
                    else if (s == 1)
                        invoke(privateMethod(Miner.class, "runCrit", Criterion.class, int[].class, int[].class), miner, crit, genes, exps);
                    else
                        invoke(privateMethod(MinerFast.class, "runCrit", Criterion.class, int[].class, int[].class), minerFast, crit, genes, exps);
                } catch (Throwable t) {
                    thrown = t;
                }
                check(failed(thrown, "could not assign " + vars[v] + " in R", block) && calls() == 0,
                        name + " fails when the assign of " + vars[v] + " fails, without evaluating [" + line(thrown) + ", evaluations " + calls() + "]");
            }
            for (int f = 0; f <= 1; f++) {
                Object m = f == 0 ? (Object) miner : (Object) minerFast;
                String name = f == 0 ? "Miner" : "MinerFast";
                engine.failOn(vars[v], 1);
                Throwable thrown = null;
                try {
                    invoke(privateMethod(m.getClass(), "setGenesExps", int[].class, int[].class), m, genes, exps);
                } catch (Throwable t) {
                    thrown = t;
                }
                check(failed(thrown, "could not assign " + vars[v] + " in R", block) && thrower(thrown).endsWith(".setGenesExps"),
                        name + ".setGenesExps fails when the assign of " + vars[v] + " fails [" + line(thrown) + "]");
            }
        }

        System.out.println("== The miners' own assigns before a candidate is scored ==");
        // In getTopList the current block is scored first (one assign of each variable inside
        // ComputeCrit). Each of the three candidates then has the miner's own assign followed by
        // the one inside ComputeCrit, and each shortlisted candidate the same again in
        // runFullCriteria. So the 2nd assign of a variable is the miner's own in getTopList, and
        // the 8th is the miner's own in runFullCriteria.
        int[][] nth = {{2, 8}, {2, 8}};
        String[] site = {"getTopList", "runFullCriteria"};
        for (int f = 0; f <= 1; f++) {
            String name = f == 0 ? "Miner" : "MinerFast";
            for (int v = 0; v < vars.length; v++) {
                for (int k = 0; k < site.length; k++) {
                    Object m = step(f == 1);
                    engine.failOn(vars[v], nth[v][k]);
                    Throwable thrown = null;
                    try {
                        invoke(m.getClass().getMethod("getTopList"), m);
                    } catch (Throwable t) {
                        thrown = t;
                    }
                    check(failed(thrown, "could not assign " + vars[v] + " in R", "block=1,2,3,4,5/1,2,3,4,5,")
                                    && thrower(thrown).equals("DataMining." + name + "." + site[k]),
                            name + "." + site[k] + " fails when its own assign of " + vars[v] + " fails [" + line(thrown) + " from " + thrower(thrown) + "]");
                }
            }
        }
        engine.failOn(null, 0);
        need("{ Critp.final <- issue11_original; TRUE }");
        check(need("identical(Critp.final, issue11_original)").asBool().isTRUE(), "probe restored the real Critp.final");
    }

    /* The controlled step of Issue11ScoreProbe: three candidate experiment additions, a
       shortlist of two, and different preliminary and full criteria. */
    static Object step(boolean fast) throws Exception {
        Parameters p = irv.prm;
        int[] ids = {1, 2, 3, 4, 5};
        double[][] data = new double[8][8];
        p.IMIN = p.JMIN = 1;
        p.IMAX = p.JMAX = 200;
        p.DATA_LEN_GENES = p.DATA_LEN_EXPS = data.length;
        p.SIZE_PRECRIT_LIST = 2;
        p.PRECRIT_TYPE_INDEX = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("MEANnonull") + 1;
        p.CRIT_TYPE_INDEX = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("MEAN") + 1;
        p.precrit = new Criterion(p.PRECRIT_TYPE_INDEX, true, true, new int[]{0, 0, 0}, false, false);
        p.crit = new Criterion(p.CRIT_TYPE_INDEX, true, true, new int[]{0, 0, 0}, false, false);
        irv.onv = new ObtainNullValues(irv.Rengine, p, false) {
            public void setCriteriaNull() {
            }

            public void setPreCriteriaNull() {
            }

            public void setCurNull(int[] g, int[] e, Criterion crit) {
            }
        };
        ValueBlock block = new ValueBlock(ids, ids);
        MoveParams moves = new MoveParams();
        moves.possible_move_types = new int[]{1, 2, 3, 4};
        moves.move_type = MINER_STATIC.MOVE_TYPES[3];
        moves.pMoveStrings = new java.util.ArrayList();
        for (int k = 6; k <= 8; k++)
            moves.pMoveStrings.add("1,2,3,4,5/1,2,3,4,5," + k);
        if (fast) {
            RunMinerBackFast b = new RunMinerBackFast();
            b.irv = irv;
            b.expr_matrix = new SimpleMatrix(data);
            MinerFast m = new MinerFast(b);
            m.initStoreVarforRun();
            m.move_params = moves;
            m.VBPCandidate = block;
            m.VBPInitial = new ValueBlock(ids, ids);
            m.VBPInitialSTART = block;
            return m;
        }
        RunMinerBack b = new RunMinerBack();
        b.irv = irv;
        b.expr_matrix = new SimpleMatrix(data);
        Miner m = new Miner(b);
        m.initStoreVarforRun();
        m.move_params = moves;
        m.VBPCandidate = block;
        m.VBPInitial = new ValueBlock(ids, ids);
        m.VBPInitialSTART = block;
        return m;
    }
}
