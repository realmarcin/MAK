// Date: 2026-12-28
// Issue: realmarcin/MAK #54 (checked output files and the failure report of the miners).
// Purpose: Starts R and then asks ComputeCrit.buildCritCallTotal for the R call of a criterion
//        that is not there, in a JVM of its own. The method cannot build the call and ends
//        the process in place. A test reads the exit status and the two streams: one failure
//        line through the one exit path, and a process that ends although R was started.
//        The method is found through reflection, so that this file compiles against any jar.
// Inputs: none. The environment must carry R_HOME, and the class path the MAK jar and JRI.jar.
// Outputs: a marker line when R runs, then whatever the method prints. The marker line
//        ISSUE54 BUILD CALL RETURNED is printed only if the method returns, which it must not.
//        Exit status 70 when R did not start, 71 when the jar has no such method.
// Usage: java -Djava.library.path=JRI_DIR -cp TEST_CLASSES:MAK_JAR:JRI.jar Issue54BuildCall
//        Issue54OutputRuns does this.

import org.rosuda.JRI.Rengine;

import java.lang.reflect.Method;

public class Issue54BuildCall {
    public static void main(String[] args) throws Exception {
        Method build;
        try {
            build = Class.forName("DataMining.ComputeCrit").getMethod("buildCritCallTotal", boolean[].class, boolean.class, int.class, Class.forName("DataMining.Criterion"));
        } catch (Throwable e) {
            System.out.println("ISSUE54 BUILD CALL NO SUCH METHOD " + e);
            System.exit(71);
            return;
        }
        Rengine engine = new Rengine(new String[]{"--no-save"}, false, null);
        if (!engine.waitForR()) {
            System.out.println("ISSUE54 BUILD CALL R DID NOT START");
            System.exit(70);
        }
        System.out.println("ISSUE54 BUILD CALL R STARTED");
        Object call = build.invoke(null, new boolean[7], Boolean.FALSE, Integer.valueOf(0), null);
        System.out.println("ISSUE54 BUILD CALL RETURNED " + call);
    }
}
