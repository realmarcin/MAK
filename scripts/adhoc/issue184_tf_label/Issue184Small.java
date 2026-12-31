// Date: 2026-12-30
// Issue: realmarcin/MAK #199
// Purpose: What the code says for a criterion whose number is not in the list of labels, and whether
//          Parameters.scoresTF can be asked while a criterion is not set.
// Inputs:  a parameter file without a TF map
// Outputs: standard output: a line GUARD with the number and the message of the failure, for the
//          numbers -10 (MAXTF alone) and -11; a line SCORESTF with the full and the preliminary criterion
//          and the answer, or the exception
// Usage:   java -cp CLASSES:MAK_JAR:JRI.jar Issue184Small PARAMETERS
import DataMining.ComputeCrit;
import DataMining.Criterion;
import DataMining.MinerFailure;
import DataMining.Parameters;
import DataMining.RunMinerBack;

public class Issue184Small {
    public static void main(String[] args) {
        try {
            RunMinerBack b = new RunMinerBack(args[0], util.Program.initSystemResources(), 0, false);
            Parameters p = b.irv.prm;
            for (int c : new int[]{-10, -11}) {
                Criterion k = new Criterion(c, false, true, p.USE_ABS_AR, true, p.needinv, true, p.FRXN_SIGN, false);
                try {
                    ComputeCrit.compute(b.irv, new int[]{1, 2, 3, 4}, new int[]{1, 2, 3}, p, k, b.gene_labels, null, false);
                    System.out.println("GUARD " + c + " a score");
                } catch (Throwable t) {
                    System.out.println("GUARD " + c + " " + t);
                }
            }
            Criterion with = new Criterion(-10, false, true, p.USE_ABS_AR, true, p.needinv, true, p.FRXN_SIGN, false);
            Criterion without = new Criterion(-10, false, true, p.USE_ABS_AR, false, p.needinv, true, p.FRXN_SIGN, false);
            Criterion[][] pairs = {{null, null}, {null, with}, {with, null}, {null, without}, {without, with}, {without, without}};
            for (Criterion[] x : pairs) {
                p.crit = x[0];
                p.precrit = x[1];
                Object said;
                try {
                    said = Parameters.class.getMethod("scoresTF").invoke(p);
                } catch (Throwable t) {
                    said = t.getCause() != null ? t.getCause().getClass() : t.getClass();
                }
                System.out.println("SCORESTF " + name(x[0]) + " " + name(x[1]) + " " + said);
            }
            System.out.flush();
            b.irv.Rengine.end();
            System.exit(0);
        } catch (Throwable t) {
            System.out.flush();
            MinerFailure.exitProcess(t);
        }
    }

    static String name(Criterion c) {
        return c == null ? "null" : c.isTFCrit ? "TF" : "none";
    }
}
