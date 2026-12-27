// Date: 2026-12-25, extended 2026-12-26
// Issue: realmarcin/MAK #11 (score validation and failure propagation), with part of #4, and
//        #61, #62.
// Purpose: Shared helpers for the issue 11 probes: PASS and FAIL lines, the R engine, and access
//        to the failure type by reflection, so the same probe source compiles and runs against
//        jars that were built before the failure type existed.
// Inputs: none of its own. Outputs: lines on standard output.
// Used by Issue11ScoreProbe and Issue11AssignProbe; run them through issue11_run_tests.sh.
package DataMining;

import org.rosuda.JRI.REXP;
import org.rosuda.JRI.Rengine;

import java.io.File;
import java.security.CodeSource;

final class Issue11Checks {
    static final String FAILURE_CLASS = "DataMining.MinerFailure";
    static Rengine R;
    static int pass = 0;
    static int fail = 0;

    private Issue11Checks() {
    }

    static void check(boolean ok, String what) {
        if (ok) pass++;
        else fail++;
        System.out.println((ok ? "PASS " : "FAIL ") + what);
    }

    /* A check that must hold on every jar: it shows that the test itself was set up correctly. */
    static void sanity(boolean ok, String what) {
        check(ok, "SANITY " + what);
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

    static boolean failureTypePresent() {
        try {
            Class.forName(FAILURE_CLASS);
            return true;
        } catch (Throwable t) {
            return false;
        }
    }

    static boolean isFailure(Throwable t) {
        return t != null && t.getClass().getName().equals(FAILURE_CLASS);
    }

    static int exitCode(Throwable t) {
        try {
            return t.getClass().getField("exit_code").getInt(t);
        } catch (Throwable e) {
            return -1;
        }
    }

    static String line(Throwable t) {
        if (t == null) return "no exception";
        try {
            return (String) t.getClass().getMethod("line").invoke(t);
        } catch (Throwable e) {
            return String.valueOf(t);
        }
    }

    /* The failure type with exit code 1 whose line names every given text. */
    static boolean failed(Throwable t, String... texts) {
        if (!isFailure(t) || exitCode(t) != 1) return false;
        String l = line(t);
        // the sequence field came later; lines without it still count
        if (!l.startsWith("MAK FAILED exit=1; stage=") && !l.startsWith("MAK FAILED exit=1; sequence=")) return false;
        for (int i = 0; i < texts.length; i++)
            if (!l.contains(texts[i])) return false;
        return true;
    }

    /* ComputeCrit.callsFor by reflection: the calls recorded for a block, null when none are,
       or ABSENT on a jar that has no such record. */
    static final String ABSENT = "(this jar keeps no record)";

    static String callsFor(int[] genes, int[] exps) {
        try {
            return (String) Class.forName("DataMining.ComputeCrit").getMethod("callsFor", int[].class, int[].class).invoke(null, genes, exps);
        } catch (Throwable t) {
            return ABSENT;
        }
    }

    /* MinerFailure.score by reflection: the failure line for a block, or the exception that
       formatting it threw. */
    static String scoreLine(String reason, String call, int[] genes, int[] exps) {
        try {
            Object f = Class.forName(FAILURE_CLASS).getMethod("score", String.class, String.class, int[].class, int[].class, String.class, Throwable.class)
                    .invoke(null, reason, call, genes, exps, null, null);
            return line((Throwable) f);
        } catch (java.lang.reflect.InvocationTargetException e) {
            return "threw " + e.getCause();
        } catch (Throwable t) {
            return "threw " + t;
        }
    }

    /* The private failureFrom of a miner by reflection: the line a run would report for
       something thrown inside it, or why that could not be asked. */
    static String described(Object miner, Throwable thrown) {
        if (thrown == null) return "nothing was thrown";
        try {
            java.lang.reflect.Method m = miner.getClass().getDeclaredMethod("failureFrom", Throwable.class);
            m.setAccessible(true);
            return line((Throwable) m.invoke(miner, thrown));
        } catch (java.lang.reflect.InvocationTargetException e) {
            return "describing it threw " + e.getCause();
        } catch (Throwable t) {
            return "this jar cannot describe it: " + t;
        }
    }

    static void origins(Class[] report, Class[] fromJar) throws Exception {
        System.out.println("== Class origins ==");
        for (int i = 0; i < report.length; i++)
            System.out.println("ORIGIN " + report[i].getName() + " " + origin(report[i]));
        String expected = System.getProperty("issue11.expected.jar");
        if (expected != null) {
            String want = new File(expected).getCanonicalPath();
            for (int i = 0; i < fromJar.length; i++)
                sanity(want.equals(origin(fromJar[i])), "origin " + fromJar[i].getName() + " is the jar under test");
        }
        System.out.println("INFO failure type " + FAILURE_CLASS + (failureTypePresent() ? " present" : " absent"));
        if (failureTypePresent())
            sanity(System.getProperty("issue11.expected.jar") == null || new File(System.getProperty("issue11.expected.jar"))
                    .getCanonicalPath().equals(origin(Class.forName(FAILURE_CLASS))), "origin " + FAILURE_CLASS + " is the jar under test");
        System.out.println("INFO java.version " + System.getProperty("java.version"));
    }

    static void finish(String name, Throwable error) {
        int status;
        if (error == null) {
            System.out.println("ISSUE11 " + name + " SUMMARY pass=" + pass + " fail=" + fail);
            status = fail == 0 ? 0 : 1;
        } else {
            System.out.println("ISSUE11 " + name + " ERROR " + error);
            error.printStackTrace(System.out);
            status = 2;
        }
        System.out.flush();
        Rengine engine = Rengine.getMainEngine();
        if (engine != null) engine.end();
        System.exit(status);
    }
}
