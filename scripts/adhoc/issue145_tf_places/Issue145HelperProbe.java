// Date: 2026-12-29
// Issue: realmarcin/MAK #145 (the TF score is 1 minus the mean of the two smallest mean ranks,
//        ties included, and undefined when a map of two or more TFs has a mean for one).
// Purpose: Calls DataMining.TFCrit.getTF8merRank and getTF8merRankList of the jar on the class
//        path directly and prints what came back. Five modes:
//        case      one map given on the command line and one block; the score with its
//                  bits, the list, and the reason of an undefined score.
//        monotone  a grid of full maps of one gene and three TFs with ranks that are exact
//                  in binary. One rank at a time is lowered by one level; the score must not
//                  fall. Counts the steps, those that end on a tie of the two smallest means,
//                  and those that lower the score.
//        random    maps of five genes and four TFs with a value in every cell, from a fixed
//                  seed, and the block of the first three genes. Prints the score and the
//                  list for each, and compares both with the rule worked out here.
//        subsets   every block of genes of a map file with 14 genes, g01 to g14. Prints the
//                  score and the list for each, counts the blocks with a tie of the two
//                  smallest means and those with one TF with a mean, and compares the score
//                  and the list with the rule worked out here.
//        draws     the blocks MakeNull draws on the fixture, drawn again here with its sampler
//                  (DataMining.SampleBlocks) and the seed of a run: gene sizes 3 to 6,
//                  experiment sizes 3 to 6, four samples for a cell. A plan says what the
//                  run draws, pass by pass, from one random stream: "all" for a pass over
//                  every cell (an ordinary criterion of a chunked run, which is not
//                  printed), "special" for a pass over the four cells of the largest
//                  experiment size that is not printed (a special criterion of a chunked
//                  run that comes before the TF criterion), "tf" for such a pass that is
//                  printed (the TF criterion of a chunked run), and "tf-of-all" for a pass
//                  over every cell of which the blocks of the largest experiment size are
//                  printed (an unchunked run, whose TF criterion scores those). For each
//                  printed block: its genes, the score and the list, and whether the two
//                  smallest means are tied; the score and the list are compared with the
//                  rule worked out here.
//        The rule worked out here is that of the issue: the mean rank of each TF over the
//        genes of the block, summed in the order of the genes; the TFs that have a mean are
//        sorted by their mean and then by their column; a map of two or more TFs needs two
//        with a mean and scores 1 minus the mean of the first two, which the list names in
//        that order; a map of one TF scores 1 minus its mean; a result that is not finite
//        is undefined, and its list holds the NaN alone. It is worked out by sorting, where
//        TFCrit finds the two places in one pass, so that one error cannot be in both.
// Inputs: case NAME BLOCK ROWS, where BLOCK is the genes of the block, counted from 1 and
//        separated by commas, and ROWS the rows of the map, one for a gene, separated by
//        slashes, each a list of ranks separated by commas (NaN, Inf and -Inf are read);
//        monotone; random SEED COUNT; subsets MAP_FILE; draws SEED EXPR_FILE MAP_FILE PLAN,
//        where PLAN is a list of passes separated by commas.
// Outputs: lines on standard output that start with ISSUE145, and ISSUE145 DONE as the last.
//        Exit status 0 when the mode ran to its end, 2 for arguments that are not known.
// Usage: java -cp TEST_CLASSES:MAK_JAR Issue145HelperProbe MODE ...
//        Issue145TFPlaces starts it.

import DataMining.MINER_STATIC;
import DataMining.SampleBlocks;
import DataMining.TFCrit;
import mathy.SimpleMatrix;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.util.ArrayList;
import java.util.Random;

public class Issue145HelperProbe {

    static final PrintStream OUT = System.out;

    static double num(String s) {
        if (s.equals("NaN")) return Double.NaN;
        if (s.equals("Inf")) return Double.POSITIVE_INFINITY;
        if (s.equals("-Inf")) return Double.NEGATIVE_INFINITY;
        return Double.parseDouble(s);
    }

    static String[] labels(String start, int n, boolean twoDigits) {
        String[] l = new String[n];
        for (int i = 0; i < n; i++) l[i] = start + (twoDigits && i < 9 ? "0" : "") + (i + 1);
        return l;
    }

    /* a map with the genes g1, g2, ... as rows and the TFs t1, t2, ... as columns */
    static SimpleMatrix map(double[][] rows) {
        return new SimpleMatrix(rows, labels("t", rows[0].length, false), labels("g", rows.length, false));
    }

    static String bits(double v) {
        return v + " bits " + Long.toHexString(Double.doubleToLongBits(v));
    }

    /* What the rule of the issue gives for a block, worked out here. */
    static final class Ruled {
        /* the score, or NaN when it is undefined */
        double score = Double.NaN;
        /* the list the list form owes: the score and the labels of the TFs of the places, or the NaN alone */
        String list = "[NaN]";
        /* whether the two smallest means are equal, and whether one TF only has a mean in a map of two or more */
        boolean tie, one;
    }

    /* The rule of the issue, worked out here by sorting: the TFs that have a mean, in the
       order of their mean and then of their column; the first two take the places. */
    static Ruled rule(double[][] rows, int[] genes) {
        final int k = rows[0].length;
        double[] sum = new double[k];
        int[] n = new int[k];
        for (int g : genes)
            for (int j = 0; j < k; j++)
                if (!Double.isNaN(rows[g - 1][j])) {
                    sum[j] += rows[g - 1][j];
                    n[j]++;
                }
        final double[] mean = new double[k];
        ArrayList<Integer> order = new ArrayList<Integer>();
        for (int j = 0; j < k; j++) {
            mean[j] = sum[j] / n[j];
            if (!Double.isNaN(mean[j])) order.add(j);
        }
        java.util.Collections.sort(order, new java.util.Comparator<Integer>() {
            public int compare(Integer a, Integer b) {
                if (mean[a] < mean[b]) return -1;
                if (mean[a] > mean[b]) return 1;
                return a - b;
            }
        });
        Ruled r = new Ruled();
        int valued = order.size();
        r.tie = valued >= 2 && mean[order.get(0)] == mean[order.get(1)];
        r.one = k >= 2 && valued == 1;
        if (valued == 0 || r.one) return r;
        double v = k == 1 ? 1.0 - mean[order.get(0)] : 1.0 - (mean[order.get(0)] + mean[order.get(1)]) / 2;
        if (Double.isNaN(v) || Double.isInfinite(v)) return r;
        r.score = v;
        r.list = "[" + v + ", t" + (order.get(0) + 1) + (k == 1 ? "" : ", t" + (order.get(1) + 1)) + "]";
        return r;
    }

    /* the list form, with the lines it prints kept off standard output */
    static ArrayList list(int[] genes, SimpleMatrix m, String[] labels) {
        PrintStream quiet = new PrintStream(new ByteArrayOutputStream());
        System.setOut(quiet);
        try {
            return TFCrit.getTF8merRankList(genes, m, labels, false);
        } finally {
            System.setOut(OUT);
        }
    }

    static boolean same(double a, double b) {
        return Double.doubleToLongBits(a) == Double.doubleToLongBits(b) || (Double.isNaN(a) && Double.isNaN(b));
    }

    static void oneCase(String name, String block, String rowText) {
        String[] b = block.split(",");
        int[] genes = new int[b.length];
        for (int i = 0; i < b.length; i++) genes[i] = Integer.parseInt(b[i]);
        String[] r = rowText.split("/");
        double[][] rows = new double[r.length][];
        for (int i = 0; i < r.length; i++) {
            String[] c = r[i].split(",");
            rows[i] = new double[c.length];
            for (int j = 0; j < c.length; j++) rows[i][j] = num(c[j]);
        }
        SimpleMatrix m = map(rows);
        String[] labels = labels("g", rows.length, false);
        try {
            double v = TFCrit.getTF8merRank(genes, m, labels, false);
            OUT.println("ISSUE145 CASE " + name + " score " + bits(v));
        } catch (Throwable e) {
            OUT.println("ISSUE145 CASE " + name + " score threw " + e);
        }
        try {
            OUT.println("ISSUE145 CASE " + name + " list " + list(genes, m, labels));
        } catch (Throwable e) {
            OUT.println("ISSUE145 CASE " + name + " list threw " + e);
        }
        try {
            java.lang.reflect.Method rank = TFCrit.class.getMethod("rank", int[].class, SimpleMatrix.class, String[].class, boolean.class);
            Object res = rank.invoke(null, genes, m, labels, false);
            Object why = res.getClass().getField("undefined").get(res);
            OUT.println("ISSUE145 CASE " + name + " reason " + (why == null ? "none" : why));
        } catch (NoSuchMethodException e) {
            OUT.println("ISSUE145 CASE " + name + " reason this jar has no TFCrit.rank");
        } catch (java.lang.reflect.InvocationTargetException e) {
            OUT.println("ISSUE145 CASE " + name + " reason threw " + e.getCause());
        } catch (Throwable e) {
            OUT.println("ISSUE145 CASE " + name + " reason could not be asked: " + e);
        }
    }

    static void monotone() {
        double[] level = {0.125, 0.25, 0.375, 0.5, 0.625};
        String[] labels = labels("g", 1, false);
        int[] genes = {1};
        int steps = 0, ontoTie = 0, lower = 0;
        String first = "none";
        for (int a = 0; a < level.length; a++)
            for (int b = 0; b < level.length; b++)
                for (int c = 0; c < level.length; c++) {
                    int[] at = {a, b, c};
                    for (int j = 0; j < 3; j++) {
                        if (at[j] == 0) continue;
                        int[] to = at.clone();
                        to[j]--;
                        double[][] before = {{level[at[0]], level[at[1]], level[at[2]]}}, after = {{level[to[0]], level[to[1]], level[to[2]]}};
                        double was = TFCrit.getTF8merRank(genes, map(before), labels, false), is = TFCrit.getTF8merRank(genes, map(after), labels, false);
                        steps++;
                        if (rule(after, genes).tie) ontoTie++;
                        if (!(is >= was)) {
                            lower++;
                            if (first.equals("none"))
                                first = "the mean ranks " + before[0][0] + ", " + before[0][1] + ", " + before[0][2] + " score " + was + ", and with " + after[0][j] + " for TF " + (j + 1) + " they score " + is;
                        }
                    }
                }
        OUT.println("ISSUE145 MONOTONE steps " + steps + "; steps that end on a tie of the two smallest means " + ontoTie + "; steps that lower the score " + lower + "; the first: " + first);
    }

    static void random(long seed, int count) {
        Random rand = new Random(seed);
        String[] labels = labels("g", 5, false);
        int[] genes = {1, 2, 3};
        int ties = 0, off = 0, offList = 0;
        for (int k = 1; k <= count; k++) {
            double[][] rows = new double[5][4];
            for (int i = 0; i < 5; i++) for (int j = 0; j < 4; j++) rows[i][j] = rand.nextDouble();
            Ruled want = rule(rows, genes);
            if (want.tie) {
                ties++;
                continue;
            }
            SimpleMatrix m = map(rows);
            double v = TFCrit.getTF8merRank(genes, m, labels, false);
            String l = "" + list(genes, m, labels);
            if (!same(v, want.score)) off++;
            if (!l.equals(want.list)) offList++;
            OUT.println("ISSUE145 RANDOM " + k + " " + bits(v) + " " + l);
        }
        OUT.println("ISSUE145 RANDOM-SUMMARY maps " + count + "; left out for a tie of the two smallest means " + ties + "; scores that are not, bit for bit, those of the rule worked out here " + off
                + "; lists that are not those of that rule " + offList);
    }

    static void subsets(String file) {
        SimpleMatrix m = new SimpleMatrix(file);
        for (int i = 0; i < m.ylabels.length; i++) m.ylabels[i] = m.ylabels[i].replace("\"", "");
        for (int i = 0; i < m.xlabels.length; i++) m.xlabels[i] = m.xlabels[i].replace("\"", "");
        String[] labels = labels("g", 14, true);
        double[][] rows = rowsByGene(m, labels);
        int blocks = 0, ties = 0, ones = 0, undefined = 0, off = 0, offList = 0;
        String firstTie = "none", firstOne = "none";
        for (int mask = 1; mask < (1 << 14); mask++) {
            int[] genes = new int[Integer.bitCount(mask)];
            int n = 0;
            String ids = "";
            for (int g = 0; g < 14; g++)
                if ((mask & (1 << g)) != 0) {
                    genes[n++] = g + 1;
                    ids += (ids.length() == 0 ? "" : ",") + (g + 1);
                }
            Ruled want = rule(rows, genes);
            double v = TFCrit.getTF8merRank(genes, m, labels, false);
            String l = "" + list(genes, m, labels);
            blocks++;
            if (want.tie) {
                ties++;
                if (firstTie.equals("none")) firstTie = ids;
            }
            if (want.one) {
                ones++;
                if (firstOne.equals("none")) firstOne = ids;
            }
            if (Double.isNaN(want.score)) undefined++;
            if (!same(v, want.score)) off++;
            if (!l.equals(want.list)) offList++;
            OUT.println("ISSUE145 SUBSET " + ids + " " + bits(v) + " " + l);
        }
        OUT.println("ISSUE145 SUBSETS-SUMMARY blocks " + blocks + "; with a tie of the two smallest means " + ties + ", the first " + firstTie + "; with one TF with a mean in a map of two or more " + ones + ", the first " + firstOne
                + "; undefined by the rule worked out here " + undefined + "; scores that are not, bit for bit, those of that rule " + off + "; lists that are not those of that rule " + offList);
    }

    /* the rows of a map of 14 genes by the genes of the data; a gene that is not in the map has no value */
    static double[][] rowsByGene(SimpleMatrix m, String[] labels) {
        double[][] rows = new double[14][m.data[0].length];
        for (int g = 0; g < 14; g++) {
            int at = -1;
            for (int i = 0; i < m.ylabels.length; i++) if (m.ylabels[i].equals(labels[g])) at = i;
            for (int j = 0; j < rows[g].length; j++) rows[g][j] = at == -1 ? Double.NaN : m.data[at][j];
        }
        return rows;
    }

    static void draws(long seed, String exprFile, String mapFile, String plan) {
        double[][] data = new SimpleMatrix(exprFile).data;
        SimpleMatrix m = new SimpleMatrix(mapFile);
        for (int i = 0; i < m.ylabels.length; i++) m.ylabels[i] = m.ylabels[i].replace("\"", "");
        for (int i = 0; i < m.xlabels.length; i++) m.xlabels[i] = m.xlabels[i].replace("\"", "");
        String[] labels = labels("g", 14, true);
        double[][] rows = rowsByGene(m, labels);
        //the sampler of MakeNull, with its limits for missing values and one random stream for the run
        SampleBlocks sb = new SampleBlocks(MINER_STATIC.DEFAULT_percent_allowed_missing_in_block, MINER_STATIC.DEFAULT_percent_allowed_missing_genes,
                MINER_STATIC.DEFAULT_percent_allowed_missing_exps, data.length, data[0].length, new Random(seed), data, false);
        int printed = 0, ties = 0, off = 0, offList = 0;
        String tied = "";
        String[] passes = plan.split(",");
        for (int p = 0; p < passes.length; p++) {
            if (!passes[p].equals("all") && !passes[p].equals("special") && !passes[p].equals("tf") && !passes[p].equals("tf-of-all"))
                throw new IllegalArgumentException("no such pass: " + passes[p]);
            boolean all = passes[p].equals("all") || passes[p].equals("tf-of-all"), print = passes[p].startsWith("tf");
            for (int g = 3; g <= 6; g++)
                for (int e = all ? 3 : 6; e <= 6; e++)
                    for (int s = 0; s < 4; s++) {
                        int[][] block = null;
                        //as in MakeNull: a block the sampler could not complete is drawn again
                        while (block == null || block[0] == null || block[1] == null) block = sb.sampleRetInt(g, e, false);
                        if (!print || e != 6) continue;
                        int[] genes = block[0].clone();
                        java.util.Arrays.sort(genes);
                        String ids = "";
                        for (int x : genes) ids += (ids.length() == 0 ? "" : ",") + x;
                        Ruled want = rule(rows, block[0]);
                        double v = TFCrit.getTF8merRank(block[0], m, labels, false);
                        String l = "" + list(block[0], m, labels);
                        printed++;
                        if (want.tie) {
                            ties++;
                            tied += (tied.length() == 0 ? "" : "; ") + "pass " + (p + 1) + ", " + g + " genes, sample " + s + ": the genes " + ids + " score " + v + " " + l;
                        }
                        if (!same(v, want.score)) off++;
                        if (!l.equals(want.list)) offList++;
                        OUT.println("ISSUE145 DRAW pass " + (p + 1) + " genes " + g + " sample " + s + " block " + ids + " " + bits(v) + " " + l + (want.tie ? " tie" : ""));
                    }
        }
        OUT.println("ISSUE145 DRAWS-SUMMARY blocks " + printed + "; with a tie of the two smallest means " + ties + (ties == 0 ? "" : " (" + tied + ")") + "; scores that are not, bit for bit, those of the rule worked out here " + off
                + "; lists that are not those of that rule " + offList);
    }

    public static void main(String[] args) {
        if (args.length == 4 && args[0].equals("case")) oneCase(args[1], args[2], args[3]);
        else if (args.length == 1 && args[0].equals("monotone")) monotone();
        else if (args.length == 3 && args[0].equals("random")) random(Long.parseLong(args[1]), Integer.parseInt(args[2]));
        else if (args.length == 2 && args[0].equals("subsets")) subsets(args[1]);
        else if (args.length == 5 && args[0].equals("draws")) draws(Long.parseLong(args[1]), args[2], args[3], args[4]);
        else {
            OUT.println("usage: java Issue145HelperProbe case NAME BLOCK ROWS | monotone | random SEED COUNT | subsets MAP_FILE | draws SEED EXPR_FILE MAP_FILE PLAN");
            System.exit(2);
        }
        OUT.println("ISSUE145 DONE");
        OUT.flush();
    }
}
