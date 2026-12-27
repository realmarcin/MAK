// Date: 2026-12-26, extended 2026-12-27
// Issue: realmarcin/MAK #56 (the scoring and merge tools must end when a score fails), and
//        the review findings #90 and #91.
// Purpose: Probe of the scoring method of EvaluateAllStarts. That tool cannot reach its
//        scoring on any input: with a matching input file its constructor stops with a
//        NullPointerException before the first score (BlockMembers is given no directory), and
//        the loop around the score never advances. So there is no run of the tool to test.
//        This probe builds the tool on an empty input directory, which runs its real start-up
//        (parameters, R, the R methods file, the null-value object), and then calls its
//        private scoreBlock by reflection for three blocks, with a criterion built the way
//        the tool builds one.
//        With a fourth argument, earlier-call, it tests a failure before the scoring call
//        starts (issue 91): it first makes one evaluation fail through ComputeCrit.compute and
//        catches the failure, which leaves that R call on record, then takes the tool's R
//        handle away and calls scoreBlock for the second block, which throws before its own
//        scoring call starts.
// Inputs: arguments: an empty input directory, a working directory, a parameter file (the
//        three arguments of EvaluateAllStarts), and optionally earlier-call.
// Outputs: on standard output one line per score, "ISSUE56 PROBE SCORE n block B value V",
//        then "ISSUE56 PROBE DONE". With earlier-call, first one line "ISSUE56 PROBE EARLIER
//        FAILURE CAUGHT class scoring=state call=recorded call". The probe then ends the
//        process itself with status 0: a tool that returns a value for a failed score
//        therefore ends with 0, and one that ends the process at the failed score never
//        reaches these lines.
// Usage: java -cp TEST_CLASSES:MAK_JAR:JRI.jar DataMining.Issue56Launch \
//            DataMining.Issue56EvaluateProbe IN_DIR WORK_DIR PARAMETER_FILE [earlier-call]
//        Run it through issue56_run_tests.sh in this directory.
package DataMining;

import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.util.Arrays;

public class Issue56EvaluateProbe {

    public static void main(String[] args) throws Throwable {
        EvaluateAllStarts tool = new EvaluateAllStarts(new String[]{args[0], args[1], args[2]});
        Method score = EvaluateAllStarts.class.getDeclaredMethod("scoreBlock", Criterion.class, ValueBlock.class);
        score.setAccessible(true);
        // the tool builds its criterion from an index into the criterion labels, in this way
        int index = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("FEMCnonull") + 1;
        Criterion criterion = new Criterion(index, false, true, tool.prm.USE_ABS_AR, false, tool.prm.needinv, true, tool.prm.FRXN_SIGN, false);
        int[][][] blocks = {{{1, 2, 3, 4}, {1, 2, 3}}, {{1, 2, 3, 4, 9}, {1, 2, 3}}, {{1, 2, 3, 4, 9, 12}, {1, 2, 3, 5}}};
        boolean earlier = args.length > 3 && args[3].equals("earlier-call");
        if (earlier) {
            tool.irv.Rengine.eval("Critp.final <- function(...) stop('issue 91 probe forced error')");
            String caught = "nothing was thrown";
            try {
                ComputeCrit.compute(tool.irv, blocks[0][0], blocks[0][1], tool.prm, criterion, tool.irv.gene_labels, null, false);
            } catch (Throwable t) {
                caught = t.getClass().getName();
            }
            System.out.println("ISSUE56 PROBE EARLIER FAILURE CAUGHT " + caught + " " + record());
            // without its R handle the scoring method throws while it prepares its scoring call
            tool.irv = null;
        }
        for (int i = earlier ? 1 : 0; i < (earlier ? 2 : blocks.length); i++) {
            ValueBlock block = new ValueBlock(blocks[i][0], blocks[i][1]);
            String shown;
            try {
                shown = String.valueOf(score.invoke(tool, criterion, block));
            } catch (InvocationTargetException e) {
                shown = "threw " + e.getCause();
            }
            System.out.println("ISSUE56 PROBE SCORE " + (i + 1) + " block " + ids(blocks[i][0]) + "/" + ids(blocks[i][1]) + " value " + shown);
        }
        System.out.println("ISSUE56 PROBE DONE");
        System.out.flush();
        System.exit(0);
    }

    /* The state of the record of ComputeCrit, by reflection: a jar from before the score
       validation keeps none. */
    static String record() {
        try {
            return "scoring=" + ComputeCrit.class.getMethod("scoring").invoke(null) + " call=" + ComputeCrit.class.getMethod("scoringCall").invoke(null);
        } catch (Throwable t) {
            return "scoring=unavailable (this jar keeps no record)";
        }
    }

    static String ids(int[] a) {
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < a.length; i++)
            sb.append(i > 0 ? "," : "").append(a[i]);
        return sb.toString();
    }
}
