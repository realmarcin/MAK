// Date: 2026-12-27
// Issue: realmarcin/MAK #56 and #91 (the method that ends a tool when a score fails).
// Purpose: Calls the private static scoreFailed of one of the seven tools directly, by
//        reflection, on one of its three paths, so that a test can count the failure lines and
//        the stack traces it prints. R is not started.
//        plain          another throwable: the failure is built around it
//        failure        a MinerFailure (made by reflection, so that this file also compiles
//                       against a jar that has no such class): it is handed on as it is
//        unformattable  another throwable with a block of six million genes; run with a small
//                       Java heap (-Xmx64m), formatting the block for the failure line runs out
//                       of memory, so the failure cannot be built and the throwable itself is
//                       handed on
// Inputs: arguments: the class name of the tool, then the path (one of the three above).
// Outputs: "ISSUE56 HELPER PROBE CALLING path" on standard output, then whatever scoreFailed
//        prints; the process ends inside scoreFailed. "ISSUE56 HELPER PROBE NO HELPER" and exit
//        status 3 if the class has no such method; "ISSUE56 HELPER PROBE RETURNED" and exit
//        status 0 if the method came back.
// Usage: java [-Xmx64m] -cp TEST_CLASSES:MAK_JAR:JRI.jar DataMining.Issue56Launch \
//            DataMining.Issue56HelperProbe CLASS PATH
//        Run it through issue56_run_tests.sh in this directory.
package DataMining;

import java.lang.reflect.Method;

public class Issue56HelperProbe {

    public static void main(String[] args) throws Throwable {
        Method helper;
        try {
            helper = Class.forName(args[0]).getDeclaredMethod("scoreFailed", Throwable.class, int[].class, int[].class);
        } catch (NoSuchMethodException e) {
            System.out.println("ISSUE56 HELPER PROBE NO HELPER in " + args[0]);
            System.out.flush();
            System.exit(3);
            return;
        }
        helper.setAccessible(true);
        int[] genes = {1, 2, 3};
        int[] exps = {4, 5};
        Throwable thrown = new IllegalStateException("issue 56 helper probe");
        if (args[1].equals("failure")) {
            thrown = (Throwable) Class.forName("DataMining.MinerFailure")
                    .getMethod("score", String.class, String.class, int[].class, int[].class, String.class, Throwable.class)
                    .invoke(null, "issue 56 helper probe", "probe.call()", genes, exps, null, null);
        } else if (args[1].equals("unformattable")) {
            genes = new int[6000000];
            for (int i = 0; i < genes.length; i++)
                genes[i] = 1000000000 + i;
        }
        System.out.println("ISSUE56 HELPER PROBE CALLING " + args[1]);
        System.out.flush();
        helper.invoke(null, thrown, genes, exps);
        System.out.println("ISSUE56 HELPER PROBE RETURNED");
        System.out.flush();
        System.exit(0);
    }
}
