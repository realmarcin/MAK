// Date: 2026-12-31
// Issue: realmarcin/MAK #40 (the scale of the null tables is half the interquartile range).
// Purpose: Shows that a scale table is halved once, however often it is read.
//          score: scores blocks with the full or the preliminary criterion of the file.
//          binary: prints the loaded scale tables of a binary criterion.
//          loaded: prints the loaded scale tables of MSE and TF, which a nonull criterion does not use.
//          reload: scores a block with the full and the preliminary criterion, then has all tables
//          loaded again three times, as the stages and starts of a search do, and scores it again.
//          search: runs two searches with one RunMinerBack.
//          Failures end the process through MinerFailure, as in the commands.
// Inputs:  score PARAMETER_FILE full|pre BLOCK..., or reload PARAMETER_FILE BLOCK, or search PARAMETER_FILE;
//          a block is genes/experiments
// Outputs: standard output: score prints lines SCORE BLOCK with the calibrated and the raw values as
//          hexadecimal numbers; reload prints lines PRELIMINARY with the scale tables of the preliminary criterion, and lines SCORE full|pre ROUND and the calibrated values as
//          hexadecimal numbers; search prints SEARCH 1 and SEARCH 2 after the searches, which write
//          their files themselves
// Usage:   java -cp CLASSES:MAK_JAR:JRI.jar Issue40Probe score|binary|loaded|reload|search PARAMETER_FILE ...
import DataMining.ComputeCrit;
import DataMining.MinerFailure;
import DataMining.RunMinerBack;

public class Issue40Probe {
    static int[] numbers(String s) {
        String[] a = s.split(",");
        int[] r = new int[a.length];
        for (int i = 0; i < a.length; i++) r[i] = Integer.parseInt(a[i]);
        return r;
    }

    static String hex(double[] d) {
        StringBuilder s = new StringBuilder();
        for (double x : d) s.append(s.length() > 0 ? "," : "").append(Double.toHexString(x));
        return s.toString();
    }

    static double[][] score(RunMinerBack b, String block, boolean full) throws Exception {
        String[] ids = block.split("/");
        return ComputeCrit.compute(b.irv, numbers(ids[0]), numbers(ids[1]), b.irv.prm, full ? b.irv.prm.crit : b.irv.prm.precrit, b.gene_labels, b.feat_matrix == null ? null : b.feat_matrix.data, false);
    }

    static void score(RunMinerBack b, String block, int round) throws Exception {
        for (boolean full : new boolean[]{true, false})
            System.out.println("SCORE " + (full ? "full" : "pre") + " " + round + " " + hex(score(b, block, full)[0]));
    }

    //the scale tables of the preliminary criterion: no score uses them (issue 12), so they are looked at here
    static void preliminary(RunMinerBack b, int round) {
        double[][][] t = {b.irv.onv.precrit_sdMSENull, b.irv.onv.precrit_sdKendNull, b.irv.onv.precrit_sdRegNull};
        for (int i = 0; i < t.length; i++)
            System.out.println("PRELIMINARY " + round + " " + i + " " + t[i].length + " rows, from " + Double.toHexString(t[i][0][0]) + ", all " + java.util.Arrays.deepHashCode(t[i]));
    }

    public static void main(String[] args) {
        try {
            RunMinerBack b = new RunMinerBack(args[1], util.Program.initSystemResources(), 0, false);
            if (args[0].equals("binary"))
                //every block has the score 0 with a binary criterion (issue 103), so the loaded tables are looked at
                for (double[][] t : new double[][][]{b.irv.onv.sdBinaryNull, b.irv.onv.precrit_sdBinaryNull})
                    System.out.println("BINARY " + t.length + " rows, from " + Double.toHexString(t[0][0]) + ", all " + java.util.Arrays.deepHashCode(t));
            else if (args[0].equals("loaded"))
                System.out.println("LOADED " + java.util.Arrays.deepToString(b.irv.onv.sdMSENull) + " " + java.util.Arrays.toString(b.irv.onv.sdTFNull));
            else if (args[0].equals("score"))
                for (int i = 3; i < args.length; i++) {
                    double[][] d = score(b, args[i], args[2].equals("full"));
                    System.out.println("SCORE " + args[i] + " " + hex(d[0]) + " " + hex(d[1]));
                }
            else if (args[0].equals("reload")) {
                score(b, args[2], 0);
                preliminary(b, 0);
                for (int i = 1; i < 4; i++) {
                    b.irv.onv.setCriteriaNull();
                    b.irv.onv.setPreCriteriaNull();
                    score(b, args[2], i);
                    preliminary(b, i);
                }
            } else
                for (int i = 1; i < 3; i++) {
                    b.run();
                    System.out.println("SEARCH " + i);
                }
            System.out.flush();
            b.irv.Rengine.end();
            System.exit(0);
        } catch (Throwable t) {
            System.out.flush();
            MinerFailure.exitProcess(t);
        }
    }
}
