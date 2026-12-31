// Date: 2026-12-30
// Issue: realmarcin/MAK #184
// Purpose: Scores blocks with the full criterion of a parameter file, with the gene labels, which the
//          TF score needs. Its results are what the scores in the files of a search are held against.
// Inputs:  a parameter file, then blocks as genes/experiments
// Outputs: standard output: one line SCORE per block with the calibrated and the raw values as
//          hexadecimal numbers
// Usage:   java -cp CLASSES:MAK_JAR:JRI.jar Issue184Score PARAMETERS BLOCK...
import DataMining.ComputeCrit;
import DataMining.MinerFailure;
import DataMining.RunMinerBack;

public class Issue184Score {
    public static void main(String[] args) {
        try {
            RunMinerBack b = new RunMinerBack(args[0], util.Program.initSystemResources(), 0, false);
            for (int i = 1; i < args.length; i++) {
                String[] block = args[i].split("/");
                double[][] d = ComputeCrit.compute(b.irv, numbers(block[0]), numbers(block[1]), b.irv.prm, b.irv.prm.crit, b.gene_labels, null, false);
                System.out.println("SCORE " + args[i] + " " + hex(d[0]) + " " + hex(d[1]));
            }
            System.out.flush();
            b.irv.Rengine.end();
            System.exit(0);
        } catch (Throwable t) {
            System.out.flush();
            MinerFailure.exitProcess(t);
        }
    }

    static int[] numbers(String s) {
        return java.util.Arrays.stream(s.split(",")).mapToInt(Integer::parseInt).toArray();
    }

    static String hex(double[] d) {
        StringBuilder s = new StringBuilder();
        for (int i = 0; i < d.length; i++) s.append(i > 0 ? "," : "").append(Double.toHexString(d[i]));
        return s.toString();
    }
}
