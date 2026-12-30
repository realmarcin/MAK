// Date: 2026-12-30
// Issue: realmarcin/MAK #24
// Purpose: Scores blocks one after the other with the criterion of a parameter file, through the
//          same calls as the miners and the list tools: RunMinerBack loads the null tables, and
//          ComputeCrit.compute looks up the pair of a block and asks R. A failure ends the process
//          through MinerFailure, as in the tools.
// Inputs:  -Dissue24.criterion=full|pre, -Dissue24.lock=NAME (optional: R cannot change this
//          variable after the first score), the parameter file, then blocks as genes/experiments
// Outputs: standard output: a line READY when the tables are loaded, then one line SCORE per
//          block with the calibrated and the raw values as hexadecimal numbers
// Usage:   java -Dissue24.criterion=full -cp CLASSES:MAK_JAR:JRI.jar Issue24Probe PARAMETERS BLOCK...
import DataMining.ComputeCrit;
import DataMining.Criterion;
import DataMining.MinerFailure;
import DataMining.RunMinerBack;

public class Issue24Probe {
    static int[] numbers(String s) {
        String[] a = s.split(",");
        int[] r = new int[a.length];
        for (int i = 0; i < a.length; i++) r[i] = Integer.parseInt(a[i]);
        return r;
    }

    static String hex(double[] d) {
        StringBuilder s = new StringBuilder();
        for (int i = 0; i < d.length; i++) s.append(i > 0 ? "," : "").append(Double.toHexString(d[i]));
        return s.toString();
    }

    public static void main(String[] args) {
        try {
            RunMinerBack b = new RunMinerBack(args[0], util.Program.initSystemResources(), 0, false);
            Criterion c = System.getProperty("issue24.criterion").equals("pre") ? b.irv.prm.precrit : b.irv.prm.crit;
            String lock = System.getProperty("issue24.lock");
            System.out.println("READY");
            for (int i = 1; i < args.length; i++) {
                String[] block = args[i].split("/");
                double[][] d = ComputeCrit.compute(b.irv, numbers(block[0]), numbers(block[1]), b.irv.prm, c, null, null, false);
                System.out.println("SCORE " + args[i] + " " + hex(d[0]) + " " + hex(d[1]));
                if (lock != null)
                    b.irv.Rengine.eval("lockBinding('" + lock + "', globalenv())");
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
