// Date: 2026-12-29
// Issue: realmarcin/MAK #145 (the TF score is 1 minus the mean of the two smallest mean ranks,
//        ties included, and undefined when a map of two or more TFs has a mean for one).
// Purpose: Child-process tests of the rule of the TF score and of its callers. It uses the
//        helpers of the issue 98 tests (../issue98_tf_helper/Issue98TFRuns.java), which this
//        class extends, with their inputs: the synthetic fixture of the issue 11 tests, the
//        TF null table, the class that builds MinerFast, and the made-up inputs of
//        AnnotateSet.
//        1. The helper, called directly through Issue145HelperProbe: cases with ties, with
//           one TF with a mean in a map of more, with a map of one TF, and with infinities.
//        2. Better ranks never lower the score; random maps with a value in every cell; and
//           every block of genes of the maps the runs use.
//        3. MakeNull with MAXTF: a map in which some blocks have one TF with a mean, one in
//           which every block has, and a map of one TF.
//        4. The miner and MinerFast: a search that meets a candidate with one TF with a mean,
//           a starting block with one, and a map of one TF.
//        5. AnnotateSet: blocks with a tie, and a block with one TF with a mean.
//        The same checks run against any MAK jar; an older jar is expected to fail many. For
//        each run an OBSERVED line says what the jar under test did.
// Inputs: the system properties of Issue98TFRuns (issue98.jar, issue98.jriDir, issue98.work,
//        issue98.fixtures, issue98.testDir, issue98.fixture11, issue98.minerR,
//        issue98.classes), and issue145.testDir, this directory, for fixture/.
// Outputs: one directory per run under issue98.work; keep/ with the files two jars can be
//        compared in; one RUN line per run, one PASS or FAIL line per check, OBSERVED lines
//        and a summary line on standard output. Exit status 0 when every check passes, 1
//        when a check fails, 2 when the tests could not run.
// Run it through issue145_run_tests.sh in this directory.

import java.io.File;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

public class Issue145TFPlaces extends Issue98TFRuns {

    static File dir145;
    /* the runs of the probe, by the name of the case */
    static final Map<String, Run> CASES = new TreeMap<String, Run>();

    public static void main(String[] args) {
        try {
            tests145();
            System.out.println("ISSUE145 TF PLACES SUMMARY pass=" + pass + " fail=" + fail);
            System.exit(fail == 0 ? 0 : 1);
        } catch (Throwable e) {
            System.out.println("ISSUE145 TF PLACES ERROR " + e);
            e.printStackTrace(System.out);
            System.exit(2);
        }
    }

    static String map(String name) {
        return new File(dir145, "fixture/" + name).getPath();
    }

    /* One start of the probe, in a JVM of its own. */
    static Run probe145(String name, String... args) throws Exception {
        File d = new File(work, "helper");
        d.mkdirs();
        List<String> cmd = new ArrayList<String>(Arrays.asList(javaBin, "-cp", classes + File.pathSeparator + jar, "Issue145HelperProbe"));
        cmd.addAll(Arrays.asList(args));
        return child("helper " + name, d, cmd, new File(d, name + ".out"), new File(d, name + ".err"));
    }

    static String said145(Run r, String name, String what) {
        for (String s : r.stdout.split("\n")) if (s.startsWith("ISSUE145 CASE " + name + " " + what + " ")) return s.substring(("ISSUE145 CASE " + name + " " + what + " ").length());
        return null;
    }

    static String line145(Run r, String start) {
        for (String s : r.stdout.split("\n")) if (s.startsWith(start)) return s;
        return null;
    }

    static String bits(double v) {
        return v + " bits " + Long.toHexString(Double.doubleToLongBits(v));
    }

    /* A case of the helper: a block and a map, the score it must give (NaN for an undefined
       one), the TFs the list must name, and the reason of an undefined score, or "none". */
    static void helper145(final String name, String block, String rows, final double score, final String tfs, final String reason) throws Exception {
        final Run r = probe145(name, "case", name, block, rows);
        CASES.put(name, r);
        final boolean done = r.stdout.contains("ISSUE145 DONE\n");
        System.out.println("RUN helper " + name + ": block " + block + ", map " + rows + ", " + r.ending());
        System.out.println("OBSERVED helper " + name + ": " + r.ending() + (done ? "" : ", the process ended inside the helper") + "; block " + block + "; map " + rows + "; score " + said145(r, name, "score") + "; list " + said145(r, name, "list")
                + "; reason " + said145(r, name, "reason"));
        final String wantScore = bits(score), wantList = Double.isNaN(score) ? "[NaN]" : "[" + score + (tfs.length() > 0 ? ", " + tfs : "") + "]";
        check("helper " + name, "the case runs to its end with exit 0, and the score is " + wantScore, () -> {
            String s = said145(r, name, "score");
            return !r.timedOut && r.exit == 0 && done && wantScore.equals(s) ? null : r.ending() + ", score " + s;
        });
        check("helper " + name, "the list form gives " + wantList, () -> {
            String s = said145(r, name, "list");
            return wantList.equals(s) ? null : "" + s;
        });
        check("helper " + name, "the reason of an undefined score is: " + reason, () -> {
            String s = said145(r, name, "reason");
            return reason.equals(s) ? null : "" + s;
        });
    }

    static String only(int of, int genes) {
        return "only 1 of the " + of + " TFs of the map has a mean rank over the " + genes + " genes of the block that are in it, and the score takes the two smallest";
    }

    static String sameScore(String... names) {
        String first = said145(CASES.get(names[0]), names[0], "score");
        for (String n : names) {
            String s = said145(CASES.get(n), n, "score");
            if (first == null || !first.equals(s)) return n + " gives " + s + ", " + names[0] + " gives " + first;
        }
        return null;
    }

    static void tests145() throws Exception {
        setUp();
        dir145 = new File(need("issue145.testDir")).getCanonicalFile();
        final String mapAll = new File(fixture11, "tf_map.txt").getPath();

        System.out.println("== 1. The helper, called directly ==");
        //Each map has one gene, so the mean rank of a TF is its rank in that row, and a tie is
        //a tie bit for bit.
        final double tied = 1.0 - (0.2 + 0.2) / 2;
        helper145("tie-in-the-first-two-columns", "1", "0.2,0.2,0.8", tied, "t1, t2", "none");
        helper145("tie-in-the-first-and-the-last-column", "1", "0.2,0.8,0.2", tied, "t1, t3", "none");
        helper145("tie-in-the-last-two-columns", "1", "0.8,0.2,0.2", tied, "t2, t3", "none");
        check("helper tie-in-the-first-two-columns", "the three orders of the columns give one score, bit for bit", () ->
                sameScore("tie-in-the-first-two-columns", "tie-in-the-first-and-the-last-column", "tie-in-the-last-two-columns"));
        //beside the tie: a small change of a rank makes a small change of the score
        helper145("next-to-the-tie", "1", "0.2,0.2001,0.8", 1.0 - (0.2 + 0.2001) / 2, "t1, t2", "none");
        check("helper next-to-the-tie", "its score and the score of the tie differ by about 0.00005", () -> {
            String a = said145(CASES.get("next-to-the-tie"), "next-to-the-tie", "score"), b = said145(CASES.get("tie-in-the-first-two-columns"), "tie-in-the-first-two-columns", "score");
            if (a == null || b == null || a.startsWith("threw") || b.startsWith("threw")) return a + " and " + b;
            double d = Double.parseDouble(b.split(" ")[0]) - Double.parseDouble(a.split(" ")[0]);
            return Math.abs(d - 0.00005) < 1e-9 ? null : "the scores are " + a.split(" ")[0] + " and " + b.split(" ")[0] + ", " + d + " apart";
        });
        //a tie at the second place only: the score of before, and the first of the tied TFs by column is named
        helper145("tie-at-the-second-place", "1", "0.2,0.5,0.5", 1.0 - (0.2 + 0.5) / 2, "t1, t2", "none");
        helper145("tie-at-the-second-place-before-the-first", "1", "0.5,0.5,0.2", 1.0 - (0.2 + 0.5) / 2, "t3, t1", "none");
        helper145("three-tied-of-four", "1", "0.2,0.2,0.2,0.8", tied, "t1, t2", "none");
        helper145("every-tf-tied-two-columns", "1", "0.3,0.3", 1.0 - (0.3 + 0.3) / 2, "t1, t2", "none");
        helper145("every-tf-tied-three-columns", "1", "0.3,0.3,0.3", 1.0 - (0.3 + 0.3) / 2, "t1, t2", "none");
        //a tie of two genes: the tied columns have the same cells, so their means are the same bits
        helper145("tie-over-two-genes", "1,2", "0.1,0.1,0.9/0.3,0.3,0.7", 1.0 - ((0.1 + 0.3) / 2 + (0.1 + 0.3) / 2) / 2, "t1, t2", "none");
        //A map of two or more TFs needs two of them with a mean rank for the block.
        helper145("three-columns-a-mean-for-two", "1", "0.2,NaN,0.5", 1.0 - (0.2 + 0.5) / 2, "t1, t3", "none");
        helper145("three-columns-a-mean-for-the-first", "1", "0.2,NaN,NaN", Double.NaN, "", only(3, 1));
        helper145("three-columns-a-mean-for-the-middle", "1", "NaN,0.2,NaN", Double.NaN, "", only(3, 1));
        helper145("three-columns-a-mean-for-the-last", "1", "NaN,NaN,0.2", Double.NaN, "", only(3, 1));
        helper145("three-columns-a-mean-for-none", "1", "NaN,NaN,NaN", Double.NaN, "", "no TF of the map has a value for any of the 1 genes of the block that are in it");
        helper145("two-columns-a-mean-for-one", "1", "0.2,NaN", Double.NaN, "", only(2, 1));
        //a TF with a value for one of the two genes of the block has a mean: two TFs have one
        helper145("two-columns-a-value-for-one-gene-of-two", "1,2", "0.2,NaN/0.4,0.6", 1.0 - ((0.2 + 0.4) / 2 + 0.6) / 2, "t1, t2", "none");
        //A map of one TF has one place, whatever the block.
        helper145("one-column", "1", "0.2", 1.0 - 0.2, "t1", "none");
        helper145("one-column-without-a-value", "1", "NaN", Double.NaN, "", "no TF of the map has a value for any of the 1 genes of the block that are in it");
        //A TF whose ranks for the block hold both infinities has no mean: one TF of two has one.
        helper145("both-infinities-in-one-of-two-tfs", "1,2", "Inf,0.4/-Inf,0.5", Double.NaN, "", only(2, 2));
        //an infinite second place: no finite score, with the reason of before
        helper145("an-infinite-second-place", "1", "0.2,Inf", Double.NaN, "", "the mean ranks of its 1 genes in the TF map give no finite score: the smallest mean ranks found are 0.2, Infinity");
        //both means infinite, of one sign: no finite score, and the reason names both places, where it named one
        helper145("both-means-infinite", "1", "Inf,Inf", Double.NaN, "", "the mean ranks of its 1 genes in the TF map give no finite score: the smallest mean ranks found are Infinity, Infinity");
        //an infinite rank in a third TF is passed over, as before
        helper145("an-infinite-third-mean", "1", "0.2,0.5,Inf", 1.0 - (0.2 + 0.5) / 2, "t1, t2", "none");

        //A rank that gets smaller never lowers the score (the grid below). An empty cell that gets
        //a rank can: the first TF has the rank 0.1 for one gene and none for the other, a mean
        //of 0.1; with 0.15 in the empty cell its mean is 0.125.
        helper145("an-empty-cell", "1,2", "0.1,0.2/NaN,0.2", 1.0 - (0.1 / 1 + (0.2 + 0.2) / 2) / 2, "t1, t2", "none");
        helper145("the-empty-cell-with-a-rank", "1,2", "0.1,0.2/0.15,0.2", 1.0 - ((0.1 + 0.15) / 2 + (0.2 + 0.2) / 2) / 2, "t1, t2", "none");
        check("helper the-empty-cell-with-a-rank", "a rank in the cell that was empty lowers the score, by 0.0125: the mean of its TF now counts it", () -> {
            String a = said145(CASES.get("an-empty-cell"), "an-empty-cell", "score"), b = said145(CASES.get("the-empty-cell-with-a-rank"), "the-empty-cell-with-a-rank", "score");
            if (a == null || b == null || a.startsWith("threw") || b.startsWith("threw")) return a + " and " + b;
            double d = Double.parseDouble(a.split(" ")[0]) - Double.parseDouble(b.split(" ")[0]);
            return Math.abs(d - 0.0125) < 1e-12 ? null : "the scores are " + a.split(" ")[0] + " and " + b.split(" ")[0];
        });

        System.out.println("== 2. Better ranks, random maps, and every block of the maps of the runs ==");
        final Run mono = probe145("monotone", "monotone");
        final String monoLine = line145(mono, "ISSUE145 MONOTONE ");
        System.out.println("RUN helper monotone: " + mono.ending());
        System.out.println("OBSERVED helper monotone: " + mono.ending() + "; " + (monoLine == null ? "no line" : monoLine.substring("ISSUE145 MONOTONE ".length())));
        check("helper monotone", "a rank that gets smaller never lowers the score: of 300 steps that lower one rank of a full map by one level, 90 of them onto a tie of the two smallest means, none lowers the score", () ->
                mono.exit == 0 && monoLine != null && monoLine.startsWith("ISSUE145 MONOTONE steps 300; steps that end on a tie of the two smallest means 90; steps that lower the score 0; ") ? null : mono.ending() + ", " + monoLine);

        final Run rand = probe145("random", "random", "145", "2000");
        final String randLine = line145(rand, "ISSUE145 RANDOM-SUMMARY ");
        System.out.println("RUN helper random: seed 145, 2000 maps, " + rand.ending());
        System.out.println("OBSERVED helper random: " + rand.ending() + "; " + (randLine == null ? "no line" : randLine.substring("ISSUE145 RANDOM-SUMMARY ".length())));
        check("helper random", "2000 random maps with a value in every cell, none of them with a tie of the two smallest means: every score is, bit for bit, that of the rule worked out in the probe by sorting, and every list names its two TFs", () ->
                rand.exit == 0 && "ISSUE145 RANDOM-SUMMARY maps 2000; left out for a tie of the two smallest means 0; scores that are not, bit for bit, those of the rule worked out here 0; lists that are not those of that rule 0".equals(randLine) ? null : rand.ending() + ", " + randLine);
        //the scores and the lists, for the comparison of two jars
        StringBuilder kept = new StringBuilder();
        for (String s : rand.stdout.split("\n")) if (s.startsWith("ISSUE145 RANDOM ")) kept.append(s).append('\n');
        write(new File(keep, "random-maps.txt"), kept.toString());

        //Every block of genes of a map: 16383 blocks of the 14 genes. How many have a tie of the
        //two smallest means, or one TF with a mean, says where the scores of a map change.
        final String[][] maps = {{"the-map-of-the-issue-11-fixture", mapAll}, {"tf_map_part", new File(testDir, "fixture/tf_map_part.txt").getPath()},
                {"tf_map_one_tf_for_nine_genes", map("tf_map_one_tf_for_nine_genes.txt")}, {"tf_map_second_tf_for_one_gene", map("tf_map_second_tf_for_one_gene.txt")},
                {"tf_map_one_tf", map("tf_map_one_tf.txt")}, {"tf_map_two_tfs_alike", map("tf_map_two_tfs_alike.txt")}};
        for (final String[] m : maps) {
            final Run sub = probe145("subsets-" + m[0], "subsets", m[1]);
            final String subLine = line145(sub, "ISSUE145 SUBSETS-SUMMARY ");
            System.out.println("RUN helper subsets-" + m[0] + ": " + sub.ending());
            System.out.println("OBSERVED helper subsets-" + m[0] + ": " + sub.ending() + "; " + (subLine == null ? "no line" : subLine.substring("ISSUE145 SUBSETS-SUMMARY ".length())));
            check("helper subsets-" + m[0], "every one of the 16383 blocks of genes of the map has, bit for bit, the score of the rule worked out in the probe by sorting, and the list of that rule", () ->
                    sub.exit == 0 && subLine != null && subLine.startsWith("ISSUE145 SUBSETS-SUMMARY blocks 16383; ") && subLine.endsWith("; scores that are not, bit for bit, those of that rule 0; lists that are not those of that rule 0") ? null : sub.ending() + ", " + subLine);
            StringBuilder lines = new StringBuilder();
            for (String s : sub.stdout.split("\n")) if (s.startsWith("ISSUE145 SUBSET ")) lines.append(s).append('\n');
            write(new File(keep, "subsets-" + m[0] + ".txt"), lines.toString());
        }

        System.out.println("== 3. MakeNull with the criterion MAXTF ==");
        //Five genes have a mean for three TFs and nine for one. A draw without one of the five
        //has one TF with a mean: it is drawn again and counted. Every block that is kept
        //scores exactly 0.375; before, a draw with one TF scored 1 - 0.5.
        final Run nullSome = makeNull("makenull-some-blocks-with-one-tf", map("tf_map_one_tf_for_nine_genes.txt"));
        observeNull(nullSome);
        System.out.println("OBSERVED " + nullSome.label + ", the values of its values file, counted: " + counted(values(nullSome)));
        check(nullSome.label, "the run ends with exit 0, nothing on standard error, the four tables and the values file, and a report with outcome ok", () -> {
            if (nullSome.timedOut || nullSome.exit != 0 || nullSome.errLines().length != 0) return nullSome.ending() + ", " + nullSome.errLines().length + " lines on standard error";
            String report = reportOf(nullSome);
            return nullSome.files("tables").size() == 5 && report != null && report.startsWith("outcome\tok\n") ? null : nullSome.files("tables").toString();
        });
        check(nullSome.label, "the draws with one TF with a mean were drawn again: each redraw says that only 1 of the 3 TFs has a mean rank, and the report counts them as undefined scores", () -> {
            List<String> redraws = redrawLines(nullSome);
            if (redraws.isEmpty()) return "no redraw";
            for (String s : redraws) if (!s.matches(".*: the component minTF is undefined \\(NaN\\): only 1 of the 3 TFs of the map has a mean rank over the [3-6] genes of the block that are in it, and the score takes the two smallest")) return s;
            String report = reportOf(nullSome);
            return report != null && undefinedInReport(report) == redraws.size() ? null : redraws.size() + " redraws, the report counts " + (report == null ? "nothing" : "" + undefinedInReport(report));
        });
        check(nullSome.label, "each of the 16 values in the values file is exactly 0.375, the score of a block with a mean for every TF: no draw with one TF went in", () -> {
            List<String> v = values(nullSome);
            if (v.size() != 16) return v.size() + " values";
            for (String s : v) if (Double.parseDouble(s) != 0.375) return "the values, counted: " + counted(v);
            return null;
        });

        //no block has a mean for two TFs: every draw is drawn again, and the run ends at the limit
        final Run nullEvery = makeNull("makenull-every-block-with-one-tf", map("tf_map_one_tf_of_three.txt"));
        nullEvery.owesFailure = true;
        observeNull(nullEvery);
        check(nullEvery.label, "the run ends by itself with status 1 and one failure line: the component minTF is undefined because only 1 of the 3 TFs has a mean rank, and the cell has had its 20 redraws", () -> {
            String[] f = fields(nullEvery.line());
            if (nullEvery.timedOut || nullEvery.exit != 1 || f == null) return nullEvery.ending() + ", " + nullEvery.errLines().length + " lines on standard error";
            return f[3].equals("the component minTF is undefined (NaN): " + only(3, 3) + ", and the cell has had its 20 redraws") && f[4].equals("none") ? null : nullEvery.line();
        });
        check(nullEvery.label, "there are 20 redraws; the report says outcome failed and counts 20 undefined scores; no table and no values file is written", () -> {
            String report = reportOf(nullEvery);
            if (redrawLines(nullEvery).size() != 20 || report == null || !report.startsWith("outcome\tfailed\n") || undefinedInReport(report) != 20) return redrawLines(nullEvery).size() + " redraws, report " + (report == null ? "absent" : report.split("\n")[0]);
            return nullEvery.files("tables").isEmpty() ? null : nullEvery.files("tables").toString();
        });

        //a map of one TF: one place, a score for every block, as before
        final Run nullOne = makeNull("makenull-a-map-of-one-tf", map("tf_map_one_tf.txt"));
        observeNull(nullOne);
        check(nullOne.label, "the run ends with exit 0, nothing on standard error, the four tables and the values file, a report with outcome ok, and no redraw", () -> {
            if (nullOne.timedOut || nullOne.exit != 0 || nullOne.errLines().length != 0) return nullOne.ending() + ", " + nullOne.errLines().length + " lines on standard error";
            String report = reportOf(nullOne);
            return nullOne.files("tables").size() == 5 && report != null && report.startsWith("outcome\tok\n") && redrawLines(nullOne).isEmpty() ? null : nullOne.files("tables") + ", redraws " + redrawLines(nullOne).size();
        });
        keepTables(nullOne);
        //the map with a value in every cell, for the comparison of two jars
        final Run nullAll = makeNull("makenull-every-gene-in-the-map", mapAll);
        observeNull(nullAll);
        check(nullAll.label, "the run ends with exit 0, a report with outcome ok and no redraw", () -> {
            String report = reportOf(nullAll);
            return !nullAll.timedOut && nullAll.exit == 0 && report != null && report.startsWith("outcome\tok\n") && redrawLines(nullAll).isEmpty() ? null : nullAll.ending() + ", redraws " + redrawLines(nullAll).size();
        });
        keepTables(nullAll);

        //The map with a value in every cell has a tie of the two smallest means in 589 of its
        //16383 blocks, so a run on it has other tables than before when it draws one of them.
        //The blocks of a run are not written anywhere for the TF criterion. They are drawn
        //again here, with the sampler of MakeNull and the seed of the run, and scored: that
        //these are the blocks of the run shows in their scores, which are the values of the
        //run. Seven runs: two unchunked ones, with the seeds 1234 and 1, and five chunked ones
        //in which the TF criterion comes second: after MSER with the seeds 1234, 1, 2 and 3,
        //and after the feature criterion. They are the runs of the earlier suites on this map
        //whose TF tables can change, by their seed and their passes.
        drawnAgain(nullAll, values(nullAll), "1234", "tf-of-all", 0);
        final Run nullSeed1 = makeNull("makenull-every-gene-in-the-map-seed-1", mapAll, "-seed", "1");
        observeNull(nullSeed1);
        drawnAgain(nullSeed1, values(nullSeed1), "1", "tf-of-all", 1);
        final Run chunkedAfterMser = makeNull("makenull-every-gene-in-the-map-chunked-after-MSER", mapAll, "-chunked", "T", "-crits", "MSER_MAXTF", "-debug", "y");
        observeNull(chunkedAfterMser);
        drawnAgain(chunkedAfterMser, printedValues(chunkedAfterMser), "1234", "all,tf", 3);
        //the three chunked null tasks of the issue 99 tests: MSER and then the TF criterion, with the seeds 1, 2 and 3
        final int[] tiesOfSeed = {2, 1, 0};
        for (int seed = 1; seed <= 3; seed++) {
            final Run task = makeNull("makenull-every-gene-in-the-map-chunked-after-MSER-seed-" + seed, mapAll, "-chunked", "T", "-crits", "MSER_MAXTF", "-debug", "y", "-seed", "" + seed);
            observeNull(task);
            drawnAgain(task, printedValues(task), "" + seed, "all,tf", tiesOfSeed[seed - 1]);
        }
        final Run chunkedAfterFeat = makeNull("makenull-every-gene-in-the-map-chunked-after-feat", mapAll, "-chunked", "T", "-crits", "feat_MAXTF", "-debug", "y", "-infeat", new File(fixture11, "feat_main.txt").getPath());
        observeNull(chunkedAfterFeat);
        //the pass of the feature criterion is drawn and not printed
        drawnAgain(chunkedAfterFeat, printedValues(chunkedAfterFeat), "1234", "special,tf", 1);

        System.out.println("== 4. The miner ==");
        //The second TF has a value for g05 only, and a poor one: a block with g05 has a mean
        //for two TFs, a block without it for one. A candidate that drops g05 is skipped and
        //counted, and the search goes on.
        final String mapTwo = map("tf_map_second_tf_for_one_gene.txt");
        final Run reached = miner("miner-search-meets-a-candidate-with-one-tf", mapTwo, "5,6,7,8/1,2,3");
        observeMiner(reached);
        searchSkipped(reached);
        final Run fastReached = miner("fast-search-meets-a-candidate-with-one-tf", mapTwo, "1,5/1,2,3", true, true, 0, false);
        observeMiner(fastReached);
        ranFast(fastReached);
        searchSkipped(fastReached);
        //a starting block must have a score: one TF with a mean ends the run
        final Run start = miner("miner-start-block-with-one-tf", mapTwo, "6,7,8,9/1,2,3");
        observeMiner(start);
        undefinedInMiner(start, "starting block", "the TF score of the block is undefined: " + only(2, 4), "6,7,8,9/1,2,3");
        final Run fastStart = miner("fast-start-block-with-one-tf", mapTwo, "6,7,8,9/1,2,3", true, true, 0, false);
        observeMiner(fastStart);
        ranFast(fastStart);
        undefinedInMiner(fastStart, "starting block", "the TF score of the block is undefined: " + only(2, 4), "6,7,8,9/1,2,3");
        //a map of one TF: the run of before
        final Run minerOne = miner("miner-a-map-of-one-tf", map("tf_map_one_tf.txt"), "1,2,3,4/1,2,3");
        observeMiner(minerOne);
        check(minerOne.label, "the run ends by itself with exit 0, nothing on standard error, its four output files, no failure report and no candidate skipped", () -> {
            if (minerOne.timedOut || minerOne.exit != 0 || minerOne.errLines().length != 0) return minerOne.ending() + ", " + minerOne.errLines().length + " lines on standard error";
            for (String n : NORMAL) if (!new File(minerOne.dir, n).isFile()) return n + " is missing";
            return !new File(minerOne.dir, REPORT).exists() && skipped(minerOne) == 0 ? null : "skipped " + skipped(minerOne);
        });
        keepMiner(minerOne);
        //the map with a value in every cell, for the comparison of two jars
        final Run minerAll = miner("miner-every-gene-in-the-map", mapAll, "1,2,3,4/1,2,3");
        observeMiner(minerAll);
        check(minerAll.label, "the run ends by itself with exit 0, nothing on standard error and its four output files", () -> {
            if (minerAll.timedOut || minerAll.exit != 0 || minerAll.errLines().length != 0) return minerAll.ending() + ", " + minerAll.errLines().length + " lines on standard error";
            for (String n : NORMAL) if (!new File(minerAll.dir, n).isFile()) return n + " is missing";
            return null;
        });
        keepMiner(minerAll);

        System.out.println("== 5. AnnotateSet ==");
        //The first two TFs have the same ranks: every block has a tie at the smallest mean, and
        //its TF cloud names both tied TFs. Before, the second label was the third TF.
        final Run annotTied = annotate("annotate-blocks-with-a-tie", "blocks_inside.txt", map("tf_map_two_tfs_alike.txt"));
        observeAnnotate(annotTied);
        check(annotTied.label, "the run ends by itself with exit 0 and nothing on standard error, and each of the two blocks has its ten files", () -> {
            if (annotTied.timedOut || annotTied.exit != 0 || annotTied.errLines().length != 0) return annotTied.ending() + ", " + annotTied.errLines().length + " lines on standard error";
            String missing = missing(annotTied, "1", true) + missing(annotTied, "2", true);
            return missing.length() == 0 ? null : "missing:" + missing;
        });
        check(annotTied.label, "the TF cloud of each block names both tied TFs, t1 and t2, the earlier column first", () ->
                cloud(annotTied, "1").equals("[t1_, _t2]") && cloud(annotTied, "2").equals("[t1_, _t2]") ? null : cloud(annotTied, "1") + " and " + cloud(annotTied, "2"));
        //The second of three blocks, the genes 6 to 9, has a mean for one TF of three: its score
        //is undefined, so it has no TF label and no TF cloud, and the run goes on. Before, it
        //got the one TF as its label.
        final Run annotOne = annotate("annotate-a-block-with-one-tf-between-two-with-three", "blocks_three.txt", map("tf_map_one_tf_for_nine_genes.txt"));
        observeAnnotate(annotOne);
        check(annotOne.label, "the run ends by itself with exit 0 and nothing on standard error", () ->
                !annotOne.timedOut && annotOne.exit == 0 && annotOne.errLines().length == 0 ? null : annotOne.ending() + ", " + annotOne.errLines().length + " lines on standard error");
        check(annotOne.label, "the block with one TF with a mean, the second, gets no file 2_TFEXP_cloud.txt and its nine other files", () -> {
            if (new File(annotOne.dir, "out/2_TFEXP_cloud.txt").exists()) return "the file is there and holds " + cloud(annotOne, "2");
            String missing = missing(annotOne, "2", false);
            return missing.length() == 0 ? null : "missing:" + missing;
        });
        check(annotOne.label, "the two other blocks have their ten files, and their TF clouds name t1 and t2", () -> {
            String missing = missing(annotOne, "1", true) + missing(annotOne, "3", true);
            return missing.length() == 0 && cloud(annotOne, "1").equals("[t1_, _t2]") && cloud(annotOne, "3").equals("[t1_, _t2]") ? null : "missing:" + missing + "; the clouds hold " + cloud(annotOne, "1") + " and " + cloud(annotOne, "3");
        });

        System.out.println("== every run ==");
        check("all-runs", "every run ended by itself, inside the time allowed", () -> {
            List<String> stopped = new ArrayList<String>();
            for (Run one : RUNS) if (one.timedOut) stopped.add(one.label);
            return stopped.isEmpty() ? null : stopped.toString();
        });
        check("all-runs", "no run that failed ended with status 0: not one that the tests expect to fail, and not one that printed a failure line or a stack trace", () -> {
            List<String> wrong = new ArrayList<String>();
            for (Run one : RUNS) {
                if (one.timedOut || one.exit != 0) continue;
                if (one.owesFailure || one.stderr.contains("MAK FAILED") || one.stdout.contains("MAK FAILED") || one.stderr.contains("Exception")) wrong.add(one.label);
            }
            return wrong.isEmpty() ? null : wrong.toString();
        });
    }

    /* A search on the map whose second TF has a value for g05 only went on past candidates
       with one TF with a mean: exit 0, the four output files, a count of skipped candidates
       above 0, and a trajectory whose blocks all hold g05. */
    static void searchSkipped(final Run r) {
        check(r.label, "the run ends by itself with exit 0, nothing on standard error, its four output files and no failure report", () -> {
            if (r.timedOut || r.exit != 0 || r.errLines().length != 0) return r.ending() + ", " + r.errLines().length + " lines on standard error" + (r.errLines().length > 0 ? ": " + r.errLines()[0] : "");
            for (String n : NORMAL) if (!new File(r.dir, n).isFile()) return n + " is missing";
            return new File(r.dir, REPORT).exists() ? "a failure report is there" : null;
        });
        check(r.label, "candidates with one TF with a mean were skipped and counted: standard output says that more than 0 undefined candidate scores were skipped", () ->
                skipped(r) > 0 ? null : "the count is " + skipped(r));
        check(r.label, "the trajectory never enters a block with one TF with a mean: every block holds gene 5, the one gene with a value for the second TF", () -> {
            List<String> blocks = trajectory(r);
            if (blocks.isEmpty()) return "no trajectory";
            for (String b : blocks) if (!Arrays.asList(b.split("/")[0].split(",")).contains("5")) return "the block " + b;
            return null;
        });
    }

    /* the values a chunked run printed with -debug for the samples of the TF criterion */
    static List<String> printedValues(Run r) {
        List<String> l = new ArrayList<String>();
        for (String s : r.stdout.split("\n")) if (s.startsWith("chunked value: criterion MAXTF, ")) l.add(s.substring(s.lastIndexOf(": ") + 2).trim());
        return l;
    }

    /* The TF blocks of a MakeNull run on the map with a value in every cell, drawn again by
       the probe with the seed of the run and the plan of its passes; the last pass is that
       of the TF criterion. Their scores are the values of the run, and the given number of
       them have a tie of the two smallest means. */
    static void drawnAgain(final Run r, final List<String> runValues, String seed, final String plan, final int ties) throws Exception {
        final Run d = probe145("draws-" + r.label, "draws", seed, new File(fixtures, "expr_main.txt").getPath(), new File(fixture11, "tf_map.txt").getPath(), plan);
        final String summary = line145(d, "ISSUE145 DRAWS-SUMMARY ");
        final int last = plan.split(",").length;
        System.out.println("RUN helper draws-" + r.label + ": seed " + seed + ", plan " + plan + ", " + d.ending());
        //the summary counts the blocks of every printed pass; the ties of the last pass are told apart by its number
        final List<Double> drawn = new ArrayList<Double>();
        int tied = 0;
        String shown = "";
        for (String s : d.stdout.split("\n")) {
            if (!s.startsWith("ISSUE145 DRAW pass " + last + " ")) continue;
            String[] f = s.split(" ");
            drawn.add(Double.parseDouble(f[10]));
            if (s.endsWith(" tie")) {
                tied++;
                shown += (shown.length() == 0 ? "" : "; ") + "the genes " + f[9] + " score " + f[10] + " " + s.substring(s.indexOf('['), s.indexOf(']') + 1);
            }
        }
        final int foundTies = tied;
        System.out.println("OBSERVED " + r.label + ", its TF blocks drawn again: " + d.ending() + "; blocks " + drawn.size() + "; with a tie of the two smallest means " + tied + (tied == 0 ? "" : ": " + shown)
                + "; " + (summary == null ? "no summary" : summary.substring(summary.indexOf("ISSUE145 DRAWS-SUMMARY ") + 23, summary.indexOf(";")) + " printed" + summary.substring(summary.indexOf("; scores that are not"))));
        check(r.label, "the " + 16 + " TF values of the run are the scores of the 16 blocks drawn again with the sampler of MakeNull and the seed of the run, value for value when both are sorted", () -> {
            if (r.exit != 0 || d.exit != 0 || runValues.size() != 16 || drawn.size() != 16) return r.ending() + ", " + runValues.size() + " values; the probe: " + d.ending() + ", " + drawn.size() + " blocks";
            List<Double> a = new ArrayList<Double>(), b = new ArrayList<Double>(drawn);
            for (String v : runValues) a.add(Double.parseDouble(v));
            java.util.Collections.sort(a);
            java.util.Collections.sort(b);
            return a.equals(b) ? null : "the run has " + a + ", the blocks drawn again score " + b;
        });
        check(r.label, ties + " of those blocks " + (ties == 1 ? "has" : "have") + " a tie of the two smallest means, the probe prints the 16 blocks of the TF criterion and no other, and every block has, bit for bit, the score of the rule worked out in the probe by sorting, and its list", () ->
                foundTies == ties && summary != null && summary.startsWith("ISSUE145 DRAWS-SUMMARY blocks 16; ") && summary.endsWith("; scores that are not, bit for bit, those of the rule worked out here 0; lists that are not those of that rule 0") ? null : foundTies + " with a tie; " + summary);
    }

    /* the values of a values file, each with the number of times it stands there */
    static String counted(List<String> values) {
        Map<String, Integer> m = new TreeMap<String, Integer>();
        for (String v : values) m.put(v, m.containsKey(v) ? m.get(v) + 1 : 1);
        return m.toString();
    }

    /* the tables, the values file and the report of a MakeNull run, where two jars can be compared */
    static void keepTables(Run r) throws Exception {
        File to = new File(keep, r.label);
        to.mkdirs();
        for (String n : r.files("tables")) Files.copy(new File(r.dir, "tables/" + n).toPath(), new File(to, n).toPath());
        for (String n : r.files("tables_out")) Files.copy(new File(r.dir, "tables_out/" + n).toPath(), new File(to, n).toPath());
    }

    /* the result files of a miner run without their first line, which holds a path and a time */
    static void keepMiner(Run r) throws Exception {
        File to = new File(keep, r.label);
        to.mkdirs();
        for (String n : new String[]{FULL, PRE, TOP})
            if (new File(r.dir, n).isFile()) write(new File(to, n.replace(".txt", ".body.txt")), body(new File(r.dir, n)));
    }
}
