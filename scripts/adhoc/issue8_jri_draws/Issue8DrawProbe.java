// Date: 2026-12-23
// Issue: realmarcin/MAK #8, "Read integer binomial draws correctly when selecting move
//        directions through JRI".
// Purpose: Executable regression probe for the four R binomial draws that choose a move:
//        MoveParams.makepA, MoveParams.makepG and the mixed single/batch draw in
//        Miner.currentMove and MinerFast.currentMove. It calls those real methods (the two
//        private currentMove methods by reflection) with a real JRI engine. No data are
//        loaded and nothing is mined.
// Inputs: a MAK jar and JRI.jar on the class path, libjri on java.library.path, R_HOME.
//        Optional -Dissue8.expected.jar=PATH makes the probe fail unless MoveParams, Miner
//        and MinerFast are loaded from exactly that jar (guards against class shadowing).
// Outputs: a log on standard output, one PASS or FAIL line per check, then a summary line.
//        Exit status 0 when every check passes, 1 when any check fails, 2 when the probe
//        itself could not run. It writes no files.
// Run it through issue8_run_probe.sh in this directory.
// Updated 2026-12-24 (test only): a throwable now fails the pair, sequence and stream checks, a
//        rejection must be an IllegalStateException, and double(0) is among the rejected results.
package DataMining;

import org.rosuda.JRI.REXP;
import org.rosuda.JRI.Rengine;

import java.io.File;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.security.CodeSource;
import java.util.Arrays;

public class Issue8DrawProbe {

    static final long SEED = 20261223L;
    static final int NDRAWS = 64;
    static final double PBATCH = 0.37;
    static final int UNSET = -1;

    static Rengine R;
    static int pass = 0;
    static int fail = 0;

    /* The four call sites, each reduced to "make the draw once and report the field it sets". */
    interface Site {
        String name();

        /* the R expression the site evaluates */
        String expr();

        /* set the target field to UNSET */
        void clear();

        /* make one draw through the real method */
        void draw() throws Throwable;

        /* current value of the target field */
        int value();
    }

    static void check(boolean ok, String what) {
        if (ok) pass++;
        else fail++;
        System.out.println((ok ? "PASS " : "FAIL ") + what);
    }

    static REXP need(String expr) {
        REXP x = R.eval(expr);
        if (x == null) throw new IllegalStateException("probe R expression failed: " + expr);
        return x;
    }

    static String origin(Class c) {
        CodeSource cs = c.getProtectionDomain().getCodeSource();
        if (cs == null) return "(no code source)";
        try {
            return new File(cs.getLocation().toURI()).getCanonicalPath();
        } catch (Exception e) {
            return String.valueOf(cs.getLocation());
        }
    }

    static boolean hasBoth(int[] v) {
        boolean zero = false, one = false;
        for (int i = 0; i < v.length; i++) {
            if (v[i] == 0) zero = true;
            if (v[i] == 1) one = true;
        }
        return zero && one;
    }

    public static void main(String[] args) {
        int status;
        try {
            run();
            System.out.println("ISSUE8 PROBE SUMMARY pass=" + pass + " fail=" + fail);
            status = fail == 0 ? 0 : 1;
        } catch (Throwable t) {
            System.out.println("ISSUE8 PROBE ERROR " + t);
            t.printStackTrace(System.out);
            status = 2;
        }
        if (R != null) R.end();
        System.out.flush();
        System.exit(status);
    }

    static void run() throws Throwable {
        System.out.println("== Class origins ==");
        Class[] report = {Issue8DrawProbe.class, MoveParams.class, Miner.class, MinerFast.class,
                InitRandVar.class, Parameters.class, Rengine.class, REXP.class};
        for (int i = 0; i < report.length; i++)
            System.out.println("ORIGIN " + report[i].getName() + " " + origin(report[i]));
        String expected = System.getProperty("issue8.expected.jar");
        if (expected != null) {
            String want = new File(expected).getCanonicalPath();
            Class[] fromJar = {MoveParams.class, Miner.class, MinerFast.class};
            for (int i = 0; i < fromJar.length; i++)
                check(want.equals(origin(fromJar[i])), "origin " + fromJar[i].getName() + " is the jar under test");
        }
        boolean helper = false;
        try {
            MoveParams.class.getDeclaredMethod("readBinaryDraw", REXP.class, String.class);
            helper = true;
        } catch (NoSuchMethodException e) {
            // jars built before the fix
        }
        System.out.println("INFO shared helper MoveParams.readBinaryDraw " + (helper ? "present" : "absent"));
        System.out.println("INFO java.version " + System.getProperty("java.version"));

        /* Start R the way MAK does. */
        InitRandVar irv = new InitRandVar(SEED, false);
        R = irv.Rengine;
        irv.prm = new Parameters();
        irv.prm.PBATCH = PBATCH;
        //room for a batch in every direction, or the draw of a batch would run as a single move (issue 30)
        irv.prm.IMAX = irv.prm.JMAX = 100;
        System.out.println("INFO " + need("R.version.string").asString());

        System.out.println("== JRI conversion of one integer draw ==");
        REXP one = need("rbinom(1, 1, 1)");
        System.out.println("DIRECTIONS rbinom(1,1,1) R type=" + need("typeof(rbinom(1,1,1))").asString()
                + " JRI type=" + one.getType() + " asInt=" + one.asInt() + " asDouble=" + one.asDouble()
                + " explicitNumeric=" + need("as.numeric(rbinom(1, 1, 1))").asDouble());

        System.out.println("== Four deterministic pairs through makepA and makepG ==");
        for (int a = 0; a <= 1; a++) {
            for (int g = 0; g <= 1; g++) {
                MoveParams p = new MoveParams();
                p.resetpApG(a, g);
                Throwable thrown = null;
                try {
                    p.makepA(R);
                    p.makepG(R);
                } catch (Throwable t) {
                    thrown = t;
                }
                String note = thrown == null ? "" : " threw " + thrown;
                System.out.println("DIRECTIONS pA=" + a + " pG=" + g + " actual add=" + p.Delete_or_Add
                        + " gene=" + p.Experiment_or_Gene + " expected add=" + a + " gene=" + g + note);
                check(thrown == null && p.Delete_or_Add == a && p.Experiment_or_Gene == g,
                        "pair pA=" + a + " pG=" + g + note);
            }
        }

        /* Real objects around the two private currentMove methods. One move is marked tried, so
           setAddDelGeneExp makes no draw, and no move type is possible, so the method returns
           straight after the single/batch draw without touching any data. */
        final MoveParams mp = new MoveParams();
        final Site sitePA = new Site() {
            public String name() { return "MoveParams.makepA"; }
            public String expr() { return "rbinom(1, 1, " + mp.pA + ")"; }
            public void clear() { mp.Delete_or_Add = UNSET; }
            public void draw() { mp.makepA(R); }
            public int value() { return mp.Delete_or_Add; }
        };
        final Site sitePG = new Site() {
            public String name() { return "MoveParams.makepG"; }
            public String expr() { return "rbinom(1, 1, " + mp.pG + ")"; }
            public void clear() { mp.Experiment_or_Gene = UNSET; }
            public void draw() { mp.makepG(R); }
            public int value() { return mp.Experiment_or_Gene; }
        };

        RunMinerBack rmb = new RunMinerBack();
        rmb.irv = irv;
        final Miner miner = new Miner(rmb);
        miner.move_params = batchMoveParams();
        final Method minerMove = Miner.class.getDeclaredMethod("currentMove", int[].class, int[].class);
        minerMove.setAccessible(true);
        final Site siteMiner = new Site() {
            public String name() { return "Miner.currentMove batch draw"; }
            public String expr() { return "rbinom(1, 1, " + miner.move_params.pBatch + ")"; }
            public void clear() { resetBatch(miner.move_params); }
            public void draw() throws Throwable { invoke(minerMove, miner); }
            public int value() { return miner.move_params.Single_or_Batch; }
        };

        RunMinerBackFast rmbFast = new RunMinerBackFast();
        rmbFast.irv = irv;
        final MinerFast minerFast = new MinerFast(rmbFast);
        minerFast.move_params = batchMoveParams();
        final Method fastMove = MinerFast.class.getDeclaredMethod("currentMove", int[].class, int[].class);
        fastMove.setAccessible(true);
        final Site siteFast = new Site() {
            public String name() { return "MinerFast.currentMove batch draw"; }
            public String expr() { return "rbinom(1, 1, " + minerFast.move_params.pBatch + ")"; }
            public void clear() { resetBatch(minerFast.move_params); }
            public void draw() throws Throwable { invoke(fastMove, minerFast); }
            public int value() { return minerFast.move_params.Single_or_Batch; }
        };

        System.out.println("== Seeded draws at intermediate probabilities equal R's own sequence ==");
        double[] probs = {0.3, 0.5, 0.7};
        for (int i = 0; i < probs.length; i++) {
            mp.resetpApG(probs[i], probs[i]);
            seededSequence(sitePA);
            seededSequence(sitePG);
        }
        seededSequence(siteMiner);
        seededSequence(siteFast);

        System.out.println("== Numeric scalars 0 and 1 are read without truncation ==");
        mp.resetpApG(0.3, 0.7);
        Site[] sites = {sitePA, sitePG, siteMiner, siteFast};
        String[][] accepted = {
                {"integer 0", "0L", "0"},
                {"integer 1", "1L", "1"},
                {"double 0", "0", "0"},
                {"double 1", "1", "1"},
        };
        for (int c = 0; c < accepted.length; c++)
            for (int s = 0; s < sites.length; s++)
                shadowed(sites[s], accepted[c][0], accepted[c][1], Integer.parseInt(accepted[c][2]));

        System.out.println("== Invalid results are rejected with the R expression, never read as 0 ==");
        String[][] rejected = {
                {"null evaluation (R error)", "stop('issue 8 probe forced error')"},
                {"R NULL", "NULL"},
                {"NA integer", "NA_integer_"},
                {"NA double", "NA_real_"},
                {"NaN", "NaN"},
                {"length 0 integer", "integer(0)"},
                {"length 0 double", "double(0)"},
                {"length 2 integer", "c(1L, 1L)"},
                {"length 2 double", "c(1, 1)"},
                {"integer 2", "2L"},
                {"integer -1", "-1L"},
                {"double 0.5", "0.5"},
                {"double 1.9", "1.9"},
                {"character", "'1'"},
                {"logical", "TRUE"},
                {"list", "list(1L)"},
        };
        for (int c = 0; c < rejected.length; c++)
            for (int s = 0; s < sites.length; s++)
                shadowed(sites[s], rejected[c][0], rejected[c][1], UNSET);

        check(need("identical(rbinom, stats::rbinom)").asBool().isTRUE(), "probe left R's rbinom in place");
        if (System.getProperty("issue8.minerR") != null)
            Issue8DrawProbeMoves.run(irv);
    }

    static MoveParams batchMoveParams() {
        MoveParams p = new MoveParams();
        p.pBatch = PBATCH;
        resetBatch(p);
        return p;
    }

    static void resetBatch(MoveParams p) {
        p.tried_moves = new int[]{1, 0, 0, 0};
        p.possible_move_types = new int[]{-1, -1, -1, -1};
        p.move_type = null;
        p.Single_or_Batch = UNSET;
    }

    static void invoke(Method m, Object target) throws Throwable {
        try {
            int[] members = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12};
            m.invoke(target, members, members);
        } catch (InvocationTargetException e) {
            throw e.getCause();
        }
    }

    /* NDRAWS draws through the site after set.seed must equal R's own draws for the same seed and
       expression, and must leave R's random stream at the same position. Both checks fail if any
       draw throws. */
    static void seededSequence(Site site) throws Throwable {
        String expr = site.expr();
        need("set.seed(" + SEED + ")");
        int[] want = need("as.integer(sapply(1:" + NDRAWS + ", function(i) " + expr + "))").asIntArray();
        double wantNext = need("runif(1)").asDouble();
        if (want.length != NDRAWS || !hasBoth(want))
            throw new IllegalStateException("reference sequence for " + expr + " does not contain both 0 and 1");
        need("set.seed(" + SEED + ")");
        int[] got = new int[NDRAWS];
        Throwable thrown = null;
        try {
            for (int i = 0; i < NDRAWS; i++) {
                site.clear();
                site.draw();
                got[i] = site.value();
            }
        } catch (Throwable t) {
            thrown = t;
        }
        String note = thrown == null ? "" : " threw " + thrown;
        double gotNext = need("runif(1)").asDouble();
        int ones = 0, mismatches = 0;
        for (int i = 0; i < NDRAWS; i++) {
            ones += want[i];
            if (want[i] != got[i]) mismatches++;
        }
        check(thrown == null && Arrays.equals(want, got), site.name() + " " + expr + " seed " + SEED + ": "
                + NDRAWS + " draws, R gives " + ones + " ones, mismatches " + mismatches + note);
        check(thrown == null && wantNext == gotNext, site.name() + " " + expr
                + " leaves the R random stream where " + NDRAWS + " R draws leave it" + note);
    }

    /* Replaces rbinom in the R global environment with a function returning a fixed result, makes
       one draw through the site, and restores rbinom. want is 0 or 1 for a result that must be
       read as that value, or UNSET for a result that must be rejected. A rejection counts only if
       it is an IllegalStateException naming the R expression and the field is left unset. */
    static void shadowed(Site site, String label, String body, int want) {
        String expr = site.expr();
        need("rbinom <- function(n, size, prob) " + body);
        Throwable thrown = null;
        site.clear();
        try {
            site.draw();
        } catch (Throwable t) {
            thrown = t;
        } finally {
            need("rm(rbinom)");
        }
        int got = site.value();
        String seen = " [field " + got + (thrown == null ? ", no exception" : ", threw " + thrown) + "]";
        if (want == UNSET) {
            boolean named = thrown instanceof IllegalStateException && thrown.getMessage() != null
                    && thrown.getMessage().contains(expr);
            check(named && got == UNSET, site.name() + " rejects " + label + " (" + body + ")" + seen);
        } else {
            check(thrown == null && got == want, site.name() + " reads " + label + " (" + body + ") as " + want + seen);
        }
    }
}
