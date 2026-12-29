// Date: 2026-12-28
// Issue: realmarcin/MAK #98 (the TF helper never ends the process with status 0 and never returns
//        a made-up score).
// Purpose: Calls DataMining.TFCrit.getTF8merRank and getTF8merRankList of the jar on the class
//        path directly, on small maps built here, one case for a start of the JVM, and prints
//        what came back: the value with its bits, the list, or what was thrown. A case that
//        ends without the line "ISSUE98 DONE" ended inside the helper: the helper ended the
//        process itself.
// Inputs: one argument, the name of a case; "list" as the name prints the names of the cases.
// Outputs: lines on standard output:
//        ISSUE98 CASE <name> score <value> bits <16 hexadecimal digits>, or ... score threw <what>
//        ISSUE98 CASE <name> list <the list>, or ... list threw <what>
//        ISSUE98 CASE <name> reason <why the score is undefined, by TFCrit.rank>, "none" for a
//        score that is defined, or that this jar has no TFCrit.rank (asked through reflection)
//        ISSUE98 DONE <name>
//        Exit status 0 when the case ran to its end, 2 for a case that is not known.
// Usage: java -cp TEST_CLASSES:MAK_JAR Issue98HelperProbe <case>
//        Issue98TFRuns starts it for every case.

import DataMining.TFCrit;
import mathy.SimpleMatrix;

import java.util.ArrayList;

public class Issue98HelperProbe {

    static final double NaN = Double.NaN, INF = Double.POSITIVE_INFINITY;
    static final String[] GENES = {"g1", "g2", "g3", "g4"};
    /* the block of every case: the first three genes of the data */
    static final int[] BLOCK = {1, 2, 3};

    static final String[] CASES = {"valid", "valid-other-order", "no-labels", "null-label", "index-past-the-labels", "index-zero", "no-map", "map-without-labels",
            "one-gene-in-the-map", "no-gene-in-the-map", "nan-in-one-cell", "tf-without-a-value-first", "tf-without-a-value-in-the-middle", "tf-without-a-value-last",
            "tf-without-a-value-is-the-only-one", "map-without-the-first-tf", "map-without-the-middle-tf", "map-without-the-last-tf", "infinity-in-a-cell", "one-tf-with-infinity", "one-tf", "every-tf-at-one-mean", "two-of-three-tfs-tied-at-the-smallest-mean", "two-tfs-tied",
            "no-list-of-genes", "empty-list-of-genes", "tf-with-both-infinities"};

    static SimpleMatrix map(double[][] rows, String[] tfs, String[] genes) {
        return new SimpleMatrix(rows, tfs, genes);
    }

    public static void main(String[] args) {
        if (args.length == 1 && args[0].equals("list")) {
            for (String c : CASES) System.out.println(c);
            return;
        }
        if (args.length != 1) {
            System.out.println("usage: java Issue98HelperProbe <case>");
            System.exit(2);
        }
        String name = args[0];
        int[] genes = BLOCK;
        String[] labels = GENES;
        String[] three = {"t1", "t2", "t3"};
        //rows are genes, columns are TFs; the means over the block are 0.2, 0.5 and 0.8
        double[][] plain = {{0.1, 0.4, 0.9}, {0.2, 0.5, 0.8}, {0.3, 0.6, 0.7}, {0.9, 0.9, 0.9}};
        SimpleMatrix m = map(plain, three, GENES);
        if (name.equals("valid")) {
            //nothing to change
        } else if (name.equals("valid-other-order")) {
            //the smallest mean is in the last column and the second smallest in the first
            m = map(new double[][]{{0.4, 0.9, 0.1}, {0.5, 0.8, 0.2}, {0.6, 0.7, 0.3}, {0.9, 0.9, 0.9}}, three, GENES);
        } else if (name.equals("no-labels")) {
            labels = null;
        } else if (name.equals("null-label")) {
            labels = new String[]{"g1", null, "g3", "g4"};
        } else if (name.equals("index-past-the-labels")) {
            genes = new int[]{1, 2, 9};
        } else if (name.equals("index-zero")) {
            genes = new int[]{0, 1, 2};
        } else if (name.equals("no-map")) {
            m = null;
        } else if (name.equals("map-without-labels")) {
            m = map(plain, three, null);
        } else if (name.equals("one-gene-in-the-map")) {
            m = map(new double[][]{{0.1, 0.4, 0.9}}, three, new String[]{"g2"});
        } else if (name.equals("no-gene-in-the-map")) {
            m = map(plain, three, new String[]{"x1", "x2", "x3", "x4"});
        } else if (name.equals("nan-in-one-cell")) {
            m = map(new double[][]{{NaN, 0.4, 0.9}, {0.2, 0.5, 0.8}, {0.3, 0.6, 0.7}, {0.9, 0.9, 0.9}}, three, GENES);
        } else if (name.equals("tf-without-a-value-first")) {
            m = map(new double[][]{{NaN, 0.4, 0.9}, {NaN, 0.5, 0.8}, {NaN, 0.6, 0.7}, {0.9, 0.9, 0.9}}, three, GENES);
        } else if (name.equals("tf-without-a-value-in-the-middle")) {
            m = map(new double[][]{{0.1, NaN, 0.9}, {0.2, NaN, 0.8}, {0.3, NaN, 0.7}, {0.9, 0.9, 0.9}}, three, GENES);
        } else if (name.equals("tf-without-a-value-last")) {
            m = map(new double[][]{{0.1, 0.4, NaN}, {0.2, 0.5, NaN}, {0.3, 0.6, NaN}, {0.9, 0.9, 0.9}}, three, GENES);
        } else if (name.equals("map-without-the-first-tf")) {
            //the plain map without one of its TFs: what a map with that TF and no value in it must give
            m = map(new double[][]{{0.4, 0.9}, {0.5, 0.8}, {0.6, 0.7}, {0.9, 0.9}}, new String[]{"t2", "t3"}, GENES);
        } else if (name.equals("map-without-the-middle-tf")) {
            m = map(new double[][]{{0.1, 0.9}, {0.2, 0.8}, {0.3, 0.7}, {0.9, 0.9}}, new String[]{"t1", "t3"}, GENES);
        } else if (name.equals("map-without-the-last-tf")) {
            m = map(new double[][]{{0.1, 0.4}, {0.2, 0.5}, {0.3, 0.6}, {0.9, 0.9}}, new String[]{"t1", "t2"}, GENES);
        } else if (name.equals("tf-without-a-value-is-the-only-one")) {
            m = map(new double[][]{{NaN}, {NaN}, {NaN}, {0.9}}, new String[]{"t1"}, GENES);
        } else if (name.equals("infinity-in-a-cell")) {
            m = map(new double[][]{{0.1, 0.4, 0.9}, {0.2, INF, 0.8}, {0.3, 0.6, 0.7}, {0.9, 0.9, 0.9}}, three, GENES);
        } else if (name.equals("one-tf-with-infinity")) {
            m = map(new double[][]{{0.1}, {INF}, {0.3}, {0.9}}, new String[]{"t1"}, GENES);
        } else if (name.equals("one-tf")) {
            m = map(new double[][]{{0.1}, {0.2}, {0.3}, {0.9}}, new String[]{"t1"}, GENES);
        } else if (name.equals("every-tf-at-one-mean")) {
            m = map(new double[][]{{0.25, 0.5, 0.75}, {0.5, 0.75, 0.25}, {0.75, 0.25, 0.5}, {0.9, 0.9, 0.9}}, three, GENES);
        } else if (name.equals("two-of-three-tfs-tied-at-the-smallest-mean")) {
            m = map(new double[][]{{0.25, 0.5, 0.9}, {0.5, 0.25, 0.8}, {0.75, 0.75, 0.7}, {0.9, 0.9, 0.9}}, three, GENES);
        } else if (name.equals("two-tfs-tied")) {
            m = map(new double[][]{{0.25, 0.5}, {0.5, 0.25}, {0.75, 0.75}, {0.9, 0.9}}, new String[]{"t1", "t2"}, GENES);
        } else if (name.equals("no-list-of-genes")) {
            genes = null;
        } else if (name.equals("empty-list-of-genes")) {
            genes = new int[0];
        } else if (name.equals("tf-with-both-infinities")) {
            //the first TF has both infinities among the genes of the block: their sum is no number, so the TF has no mean
            m = map(new double[][]{{INF, 0.4, 0.9}, {-INF, 0.5, 0.8}, {0.3, 0.6, 0.7}, {0.9, 0.9, 0.9}}, three, GENES);
        } else {
            System.out.println("no such case: " + name);
            System.exit(2);
        }

        try {
            double v = TFCrit.getTF8merRank(genes, m, labels, false);
            System.out.println("ISSUE98 CASE " + name + " score " + v + " bits " + Long.toHexString(Double.doubleToLongBits(v)));
        } catch (Throwable e) {
            System.out.println("ISSUE98 CASE " + name + " score threw " + e);
        }
        System.out.flush();
        try {
            ArrayList l = TFCrit.getTF8merRankList(genes, m, labels, false);
            System.out.println("ISSUE98 CASE " + name + " list " + l);
        } catch (Throwable e) {
            System.out.println("ISSUE98 CASE " + name + " list threw " + e);
        }
        System.out.flush();
        try {
            java.lang.reflect.Method rank = TFCrit.class.getMethod("rank", int[].class, SimpleMatrix.class, String[].class, boolean.class);
            Object r = rank.invoke(null, genes, m, labels, false);
            Object why = r.getClass().getField("undefined").get(r);
            System.out.println("ISSUE98 CASE " + name + " reason " + (why == null ? "none" : why));
        } catch (NoSuchMethodException e) {
            System.out.println("ISSUE98 CASE " + name + " reason this jar has no TFCrit.rank");
        } catch (java.lang.reflect.InvocationTargetException e) {
            System.out.println("ISSUE98 CASE " + name + " reason threw " + e.getCause());
        } catch (Throwable e) {
            System.out.println("ISSUE98 CASE " + name + " reason could not be asked: " + e);
        }
        System.out.println("ISSUE98 DONE " + name);
        System.out.flush();
    }
}
