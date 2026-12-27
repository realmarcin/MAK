// Date: 2026-12-26
// Issue: realmarcin/MAK #56 (the scoring and merge tools must end when a score fails).
// Purpose: Probe of the scoring method of EvaluateAllStarts. That tool cannot reach its
//        scoring on any input: with a matching input file its constructor stops with a
//        NullPointerException before the first score (BlockMembers is given no directory), and
//        the loop around the score never advances. So there is no run of the tool to test.
//        This probe builds the tool on an empty input directory, which runs its real start-up
//        (parameters, R, the R methods file, the null-value object), and then calls its
//        private scoreBlock by reflection for three blocks, with a criterion built the way
//        the tool builds one.
// Inputs: arguments: an empty input directory, a working directory, a parameter file (the
//        three arguments of EvaluateAllStarts).
// Outputs: on standard output one line per score, "ISSUE56 PROBE SCORE n block B value V",
//        then "ISSUE56 PROBE DONE". The probe then ends the process itself with status 0: a
//        tool that returns a value for a failed score therefore ends with 0, and one that ends
//        the process at the failed score never reaches these lines.
// Usage: java -cp TEST_CLASSES:MAK_JAR:JRI.jar DataMining.Issue56Launch \
//            DataMining.Issue56EvaluateProbe IN_DIR WORK_DIR PARAMETER_FILE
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
        for (int i = 0; i < blocks.length; i++) {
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

    static String ids(int[] a) {
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < a.length; i++)
            sb.append(i > 0 ? "," : "").append(a[i]);
        return sb.toString();
    }
}
