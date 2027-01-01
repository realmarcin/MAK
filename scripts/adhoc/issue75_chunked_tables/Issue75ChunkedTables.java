/*
 * Date: 2026-12-29
 * Issue: realmarcin/MAK #75, #76, #96 and #100 (the chunked path of MakeNull: every cell of
 *        every table is the summary of its own samples, under the right name, for every
 *        criterion, in the form the unchunked path gives).
 * Purpose: Child-process tests of DataMining.MakeNull with -chunked T, with real JRI on the
 *          synthetic fixture. Every run is started and recorded by the harness of the issue 41
 *          and 65 tests (../issue41_65_makenull/Issue4165MakeNullRuns.java), which this class
 *          extends for its helpers; the R methods file, which records every score R returns,
 *          the launcher and the direct calculation in R are those tests' too.
 *          A. Each criterion R scores on the fixture, alone, chunked against unchunked with
 *             the same seed: the same blocks, and the same four tables.
 *          B. Two ordinary criteria: every cell of both equals a direct calculation in R from
 *             the scores of its own samples, and the second is sampled at the largest gene
 *             size.
 *          C. Two runs that differ only in the scores of the first cell: no other cell differs.
 *          D. A special criterion (TF, feature, interaction) alone, before an ordinary one,
 *             after one, and two special criteria:
 *             the vector tables and the file names of the unchunked path. Their values are
 *             not scored in R for the TF and the feature criterion, so the run prints them
 *             with -debug and the direct calculation is made from that.
 *          E. Gene sizes whose steps end on the largest size, and steps that pass it.
 *          F. A criterion with nonull in its label is passed by: alone, after an ordinary
 *             criterion and before one, without the input of its criterion, and the
 *             interaction criterion, whose input cannot be loaded at all.
 *          G. A redraw in a chunked cell.
 *          The same checks run against any MAK jar; an older jar is expected to fail many.
 *          For each chunked run an OBSERVED line says what the jar under test did.
 * Inputs:  the system properties of Issue4165MakeNullRuns (mn.jar, mn.jriDir, mn.work,
 *          mn.fixtures, mn.testDir, mn.fixture11, mn.minerR, mn.rscript, mn.classes).
 * Outputs: one directory per run under mn.work, and on standard output one RUN line per run,
 *          one PASS or FAIL line per check, OBSERVED lines, and a summary line. Exit status 0
 *          if every check passed, 1 if a check failed, 2 if the tests could not run to the end.
 * Usage:   run by issue75_run_tests.sh.
 */

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

public class Issue75ChunkedTables extends Issue4165MakeNullRuns {

    static final String[] KINDS = {"median", "halfIQR", "mean", "sd"};
    /*the criteria R scores on the fixture*/
    static final String[] SCORED = {"MSER", "MSE", "MSEC", "MADR", "KENDALLR", "KENDALLC", "FEMR", "FEMC", "CORR", "CORC", "EUCR", "EUCC", "MEAN", "MEDRMEAN", "MEDCMEAN",
            "SPEARMAN", "SPEARMANR", "SPEARMANC", "Binary", "BinaryR", "BinaryC"};

    public static void main(String[] args) {
        try {
            if (!WORK.mkdirs() && !WORK.isDirectory())
                throw new IllegalStateException("cannot create " + WORK);
            tests();
            OUT.println("ISSUE75 CHUNKED TABLES SUMMARY pass=" + pass + " fail=" + fail);
            System.exit(fail == 0 ? 0 : 1);
        } catch (Throwable e) {
            OUT.println("ISSUE75 CHUNKED TABLES ERROR " + e);
            e.printStackTrace(OUT);
            System.exit(2);
        }
    }

    static Spec tf(Spec s) {
        return s.arg("-inTF", FIXTURE11 + "/tf_map.txt").arg("-genes", FIXTURES + "/expr_main_geneids.txt");
    }

    static Spec feat(Spec s) {
        return s.arg("-infeat", FIXTURE11 + "/feat_main.txt");
    }

    static boolean passedBy(String crit) {
        return crit.toLowerCase().contains("nonull");
    }

    /*the lines of a file of a run, or none when it is not there*/
    static String[] lines(File f) throws Exception {
        return f.isFile() ? read(f).split("\n") : new String[0];
    }

    /*A vector table, the table of a special criterion: a line of gene sizes and a line of
    values. The values by gene size; null when the file does not have that form.*/
    static Map<String, Double> vector(File f) throws Exception {
        String[] l = lines(f);
        if (l.length != 2) return null;
        String[] sizes = l[0].split("\t"), values = l[1].split("\t");
        if (sizes.length != values.length + 1 || sizes[0].length() != 0) return null;
        Map<String, Double> m = new TreeMap<String, Double>();
        for (int a = 0; a < values.length; a++) m.put(sizes[a + 1], Double.parseDouble(values[a]));
        return m;
    }

    /*What the jar under test did in a run, in one line that does not depend on where the tests were run.*/
    static void observe(Run r) throws Exception {
        //the tables of a criterion by the start of their names, with their number and the lines of each
        Map<String, List<Integer>> stems = new TreeMap<String, List<Integer>>();
        for (String f : r.filesIn("tables")) {
            String stem = f.substring("tables/".length()).replaceAll("_(median|halfIQR|mean|sd)_[0-9]+\\.txt$", "_*");
            if (!stems.containsKey(stem)) stems.put(stem, new ArrayList<Integer>());
            stems.get(stem).add(lines(new File(r.dir, f)).length);
        }
        List<String> tables = new ArrayList<String>();
        for (Map.Entry<String, List<Integer>> e : stems.entrySet())
            tables.add(e.getKey() + " (" + e.getValue().size() + " tables, lines " + new java.util.TreeSet<Integer>(e.getValue()) + ")");
        String line = r.failureLines().isEmpty() ? "none" : r.failureLines().get(0);
        String passed = "no report";
        if (r.wrote() != null) {
            String[] l = read(r.wrote()).split("\n");
            passed = l[0].replace('\t', ' ') + (l.length > 2 ? ", " + l[2].replace('\t', ' ') : "") + ", rows " + Math.max(0, l.length - 4);
        }
        OUT.println(portable("OBSERVED " + r.name + ": " + (r.endedByItself ? ending(r) : "stopped by the test") + "; evaluations " + r.calls.size() + "; tables " + tables + "; ranking files " + r.filesIn("tables_top").size()
                + "; report: " + passed + "; failure lines " + r.failureLines().size() + "; the first: " + line));
    }

    /*the criteria of a run that R scores and that are not passed by, in the order of the run*/
    static List<String> ordinary(Run r) {
        List<String> l = new ArrayList<String>();
        for (String c : r.crits) if (!isSpecial(c) && !passedBy(c)) l.add(c);
        return l;
    }

    /*The four tables of an ordinary criterion against a direct calculation in R from the
    scores R returned for the samples of each cell: median() and half of IQR() exactly; the mean of
    the absolute values and the standard deviation, which MakeNull sums itself, to twelve
    digits. cells is the number of cells the tables must have.*/
    static void directOrdinary(final Run r, final String crit, final int cells) {
        check(r, "every cell of the four tables of " + crit + " equals a direct calculation in R from the scores of its own samples: median() and half of IQR() exactly, the mean and the standard deviation to twelve digits (" + cells + " cells)", new Test() {
            public String run() throws Exception {
                List<List<Call>> byCrit = byCriterion(r);
                int k = ordinary(r).indexOf(crit);
                if (byCrit.size() != ordinary(r).size()) return "evaluations for " + byCrit.size() + " criteria";
                Map<String, double[]> direct = direct(r, crit, scoredByCell(byCrit.get(k), SLOT.get(crit)), r.nsamp);
                if (direct.size() != cells) return "scores for " + direct.size() + " cells";
                for (int kind = 0; kind < KINDS.length; kind++) {
                    File f = r.table(crit, KINDS[kind]);
                    if (!f.isFile()) return "no table " + f.getName();
                    Map<String, Double> has = table(f);
                    if (has.size() != cells) return "the table named " + KINDS[kind] + " has " + has.size() + " cells";
                    for (String cell : direct.keySet()) {
                        double d = direct.get(cell)[kind] / (KINDS[kind].equals("halfIQR") ? 2 : 1);
                        if (kind < 2 ? !same(d, has.get(cell)) : !close(d, has.get(cell)))
                            return "cell " + cell + " (genes x experiments): the table named " + KINDS[kind] + " holds " + has.get(cell) + ", a direct calculation gives " + d;
                    }
                }
                return null;
            }
        });
    }

    /*the values a run printed with -debug for the samples of a criterion, by gene size: the
    lines "chunked value: criterion C, genes G, experiments E, sample S: V". Every one must
    be at the given experiment size.*/
    static Map<String, List<Double>> printed(Run r, String crit, int exps) {
        Map<String, List<Double>> m = new TreeMap<String, List<Double>>();
        Pattern p = Pattern.compile("^chunked value: criterion " + Pattern.quote(crit) + ", genes ([0-9]+), experiments ([0-9]+), sample ([0-9]+): (.*)$");
        for (String s : r.out) {
            Matcher x = p.matcher(s);
            if (!x.matches()) continue;
            if (Integer.parseInt(x.group(2)) != exps) return null;
            String key = x.group(1) + "x" + x.group(2);
            if (!m.containsKey(key)) m.put(key, new ArrayList<Double>());
            m.get(key).add(Double.parseDouble(x.group(4)));
        }
        return m;
    }

    /*The four tables of a special criterion: two rows each, the sizes and the values, and the
    values equal a direct calculation in R from the values the run printed for its samples,
    which are all at the largest experiment size.*/
    static void directSpecial(final Run r, final String crit, final int[] sizes, final int exps) {
        directVector(r, crit, sizes, exps, "the values the run printed with -debug for its samples", "printed", new Values() {
            public Map<String, List<Double>> get() {
                return printed(r, crit, exps);
            }
        });
    }

    interface Values {
        /*the values of a criterion by cell, genes x experiments; null when one is at another experiment size than the largest*/
        Map<String, List<Double>> get() throws Exception;
    }

    /*the scores R returned for the samples of a special criterion that R scores, by cell*/
    static Map<String, List<Double>> recorded(Run r, String crit, int exps) {
        Map<String, List<Double>> m = new TreeMap<String, List<Double>>();
        for (List<Call> sample : samples(r.calls)) {
            Call c = accepted(sample);
            if (c == null) continue;
            if (c.exps.length != exps) return null;
            if (!m.containsKey(c.cell())) m.put(c.cell(), new ArrayList<Double>());
            m.get(c.cell()).add(c.second[SLOT.get(crit)]);
        }
        return m;
    }

    /*The same from any source of the values: from is how the check names the source, and
    word how a failed check says where the values came from.*/
    static void directVector(final Run r, final String crit, final int[] sizes, final int exps, final String from, final String word, final Values source) {
        check(r, "the four tables of " + crit + " have two rows, the gene sizes " + Arrays.toString(sizes).replace("[", "").replace("]", "") + " and one value for each, and the values equal a direct calculation in R from " + from + ", all at "
                + exps + " experiments", new Test() {
            public String run() throws Exception {
                Map<String, List<Double>> values = source.get();
                if (values == null) return "a value was " + word + " for another experiment size";
                if (values.size() != sizes.length) return "values " + word + " for " + values.size() + " gene sizes";
                for (List<Double> l : values.values()) if (l.size() != r.nsamp) return l.size() + " values for a gene size";
                Map<String, double[]> direct = direct(r, crit, values, r.nsamp);
                for (int kind = 0; kind < KINDS.length; kind++) {
                    File f = r.table(crit, KINDS[kind]);
                    if (!f.isFile()) return "no table " + f.getName();
                    Map<String, Double> has = vector(f);
                    if (has == null) return f.getName() + " has " + lines(f).length + " lines";
                    if (has.size() != sizes.length) return f.getName() + " has " + has.size() + " values";
                    for (int g : sizes) {
                        double d = direct.get(g + "x" + exps)[kind] / (KINDS[kind].equals("halfIQR") ? 2 : 1);
                        if (kind < 2 ? !same(d, has.get("" + g)) : !close(d, has.get("" + g)))
                            return "gene size " + g + ": the table named " + KINDS[kind] + " holds " + has.get("" + g) + ", a direct calculation gives " + d;
                    }
                }
                return null;
            }
        });
    }

    /*The files of a chunked run are those of the unchunked run of the same criteria, name for
    name, without the values files, which only the unchunked path writes.*/
    static void namesOfUnchunked(final Run c, final Run u) {
        check(c, "its files have the names of the files of the unchunked run of the same criteria, without the values files, which only the unchunked path writes", new Test() {
            public String run() {
                List<String> expected = new ArrayList<String>();
                for (String f : u.filesBesideReport()) if (!f.endsWith("_vals.txt")) expected.add(f);
                if (u.exit != 0 || expected.isEmpty()) return "the unchunked run: " + ending(u) + ", files " + u.filesBesideReport();
                return c.filesBesideReport().equals(expected) ? null : c.filesBesideReport() + " against " + expected;
            }
        });
    }

    /*The tables of the given kinds of a criterion are the same in two runs, byte for byte.*/
    static String sameTables(Run a, Run b, String crit, String... kinds) throws Exception {
        for (String kind : kinds) {
            File fa = a.table(crit, kind), fb = b.table(crit, kind);
            if (!fa.isFile() || !fb.isFile()) return "no table named " + kind + " in " + (fa.isFile() ? b.name : a.name);
            if (!read(fa).equals(read(fb))) return "the tables named " + kind + " differ";
        }
        return null;
    }

    /*A run of an ordinary criterion and a criterion that is passed by leaves the files of the
    chunked run of the ordinary criterion alone, and no other.*/
    static void onlyTheOrdinary(final Run r, final Run alone) {
        check(r, "the four tables and the ranking file of the ordinary criterion are written, those of its chunked run alone byte for byte, and nothing for the other", new Test() {
            public String run() throws Exception {
                if (r.filesBesideReport().size() != 5 || !r.filesBesideReport().equals(alone.filesBesideReport())) return r.filesBesideReport().toString();
                for (String f : alone.filesBesideReport()) if (!read(new File(r.dir, f)).equals(read(new File(alone.dir, f)))) return f + " differs";
                return null;
            }
        });
    }

    /*the gene sizes that head a table, as text*/
    static String sizes(File f) throws Exception {
        String[] l = lines(f);
        return l.length == 0 ? "no table" : l[0].trim().replace('\t', ' ');
    }

    static void tests() throws Exception {
        INPUTS = inputs();

        OUT.println("== A. one criterion, chunked against unchunked, with the same seed ==");
        //A chunked run of one ordinary criterion draws the blocks of the unchunked run in the
        //same order: the draws come from one random stream, cell by cell, and scoring does not
        //use it. Its tables are then those of the unchunked run. The median and the IQR are
        //computed by R from the values of a cell, in any order. The mean and the standard
        //deviation are summed in Java: the unchunked path sums the values of a cell in the
        //order of a hash map and the chunked path in the order of the samples, so their last
        //digits can differ.
        final Map<String, Run> chunkedOf = new LinkedHashMap<String, Run>();
        for (final String crit : SCORED) {
            final Run u = run(new Spec("twin-" + crit + "-unchunked", crit));
            final Run c = run(new Spec("twin-" + crit + "-chunked", crit).chunked());
            chunkedOf.put(crit, c);
            check(c, "the chunked run and the unchunked run of " + crit + " end with exit 0, each after 64 evaluations", new Test() {
                public String run() {
                    return c.endedByItself && u.endedByItself && c.exit == 0 && u.exit == 0 && c.calls.size() == SAMPLES && u.calls.size() == SAMPLES ? null
                            : "chunked: " + ending(c) + ", " + c.calls.size() + " evaluations; unchunked: " + ending(u) + ", " + u.calls.size() + " evaluations";
                }
            });
            check(c, "the chunked run scores the blocks of the unchunked run, in the same order", new Test() {
                public String run() {
                    if (c.calls.size() != u.calls.size()) return c.calls.size() + " and " + u.calls.size() + " evaluations";
                    for (int a = 0; a < c.calls.size(); a++)
                        if (!c.calls.get(a).block().equals(u.calls.get(a).block())) return "evaluation " + (a + 1) + ": " + c.calls.get(a).block() + " and " + u.calls.get(a).block();
                    return null;
                }
            });
            check(c, "its tables named median and halfIQR are those of the unchunked run, byte for byte", new Test() {
                public String run() throws Exception {
                    return sameTables(c, u, crit, "median", "halfIQR");
                }
            });
            check(c, "its tables named mean and sd agree with those of the unchunked run in every cell to twelve digits", new Test() {
                public String run() throws Exception {
                    for (String kind : new String[]{"mean", "sd"}) {
                        if (!c.table(crit, kind).isFile() || !u.table(crit, kind).isFile()) return "no table named " + kind;
                        Map<String, Double> a = table(c.table(crit, kind)), b = table(u.table(crit, kind));
                        if (a.size() != CELLS || b.size() != CELLS) return a.size() + " and " + b.size() + " cells";
                        for (String cell : b.keySet()) if (!close(b.get(cell), a.get(cell))) return "cell " + cell + " of the table named " + kind + ": " + a.get(cell) + " chunked, " + b.get(cell) + " unchunked";
                    }
                    return null;
                }
            });
            //how close: the cells that are not the same double, and the largest relative difference
            String how;
            try {
                int differ = 0, all = 0, distinct;
                double largest = 0;
                java.util.TreeSet<Double> medians = new java.util.TreeSet<Double>(table(u.table(crit, "median")).values());
                distinct = medians.size();
                for (String kind : KINDS) {
                    Map<String, Double> a = table(c.table(crit, kind)), b = table(u.table(crit, kind));
                    for (String cell : b.keySet()) {
                        all++;
                        double x = a.get(cell), y = b.get(cell);
                        if (x != y) {
                            differ++;
                            largest = Math.max(largest, Math.abs(x - y) / Math.max(Math.abs(x), Math.abs(y)));
                        }
                    }
                }
                how = differ + " of " + all + " cells are not the same number, the largest relative difference is " + largest + "; distinct values in the unchunked median table: " + distinct;
            } catch (Throwable e) {
                how = "the tables could not be compared: " + e.getClass().getSimpleName();
            }
            OUT.println("OBSERVED " + crit + ", chunked against unchunked: " + ending(c) + " and " + ending(u) + "; " + how);
        }

        OUT.println("== B. two ordinary criteria ==");
        final Run two = run(new Spec("two-ordinary-chunked", "MSER_FEMR").chunked());
        observe(two);
        endsWith(two, 0);
        evaluations(two, 2 * SAMPLES);
        directOrdinary(two, "MSER", CELLS);
        directOrdinary(two, "FEMR", CELLS);
        check(two, "the second criterion is sampled at the largest gene size: 16 of its evaluations are for blocks of 6 genes, and no cell of the last column of its four tables is 0", new Test() {
            public String run() throws Exception {
                int largest = 0;
                for (int a = SAMPLES; a < two.calls.size(); a++) if (two.calls.get(a).genes.length == 6) largest++;
                if (largest != 4 * NSAMP) return largest + " evaluations for blocks of 6 genes";
                for (String kind : KINDS)
                    for (Map.Entry<String, Double> e : table(two.table("FEMR", kind)).entrySet())
                        if (e.getKey().startsWith("6x") && e.getValue() == 0) return "cell " + e.getKey() + " of the table named " + kind + " is 0";
                return null;
            }
        });
        check(two, "the tables of the first criterion are those of the chunked run of that criterion alone, byte for byte: it draws the same blocks", new Test() {
            public String run() throws Exception {
                return sameTables(two, chunkedOf.get("MSER"), "MSER", KINDS);
            }
        });
        reportIs(two, "ok", new String[0]);
        noFailureLine(two);

        OUT.println("== C. two cells with other scores: the second does not depend on the first ==");
        //Every score of the first cell, 3 genes by 3 experiments, is replaced by 2, far from
        //the scores of the fixture, which are below 1. Nothing else differs from the clean run.
        final Run other = run(new Spec("first-cell-scores-2-chunked", "MSER").chunked().inject("int", "cells:3x3:4").slot(2));
        observe(other);
        endsWith(other, 0);
        evaluations(other, SAMPLES);
        check(other, "the first cell is the summary of its own four values, which are all 2: median 2, IQR 0, mean 2 and standard deviation 0", new Test() {
            public String run() throws Exception {
                String found = "";
                double[] expected = {2, 0, 2, 0};
                for (int k = 0; k < KINDS.length; k++) {
                    Double v = table(other.table("MSER", KINDS[k])).get("3x3");
                    if (v == null || v != expected[k]) found += " " + KINDS[k] + " " + v;
                }
                return found.length() == 0 ? null : "the first cell holds" + found;
            }
        });
        check(other, "every other cell of the four tables is that of the run with the real scores, bit for bit", new Test() {
            public String run() throws Exception {
                Run clean = chunkedOf.get("MSER");
                for (String kind : KINDS) {
                    Map<String, Double> a = table(other.table("MSER", kind)), b = table(clean.table("MSER", kind));
                    if (a.size() != CELLS || b.size() != CELLS) return a.size() + " and " + b.size() + " cells";
                    for (String cell : b.keySet()) if (!cell.equals("3x3") && !same(b.get(cell), a.get(cell))) return "cell " + cell + " of the table named " + kind + ": " + a.get(cell) + ", with the real scores " + b.get(cell);
                }
                return null;
            }
        });
        directOrdinary(other, "MSER", CELLS);

        OUT.println("== D. a special criterion: alone, before an ordinary one, after an ordinary one ==");
        final int[] sizes = {3, 4, 5, 6};
        //the TF criterion alone
        final Run tfU = run(tf(new Spec("special-maxtf-alone-unchunked", "MAXTF")));
        final Run tfC = run(tf(new Spec("special-maxtf-alone-chunked", "MAXTF").chunked()).arg("-debug", "y"));
        observe(tfC);
        endsWith(tfC, 0);
        evaluations(tfC, 0);
        namesOfUnchunked(tfC, tfU);
        directSpecial(tfC, "MAXTF", sizes, 6);
        reportIs(tfC, "ok", new String[0]);
        noFailureLine(tfC);
        final Run tfQuiet = run(tf(new Spec("special-maxtf-alone-chunked-without-debug", "MAXTF").chunked()));
        check(tfQuiet, "without -debug the run leaves the same four tables and the same ranking file, byte for byte", new Test() {
            public String run() throws Exception {
                if (tfQuiet.exit != 0 || !tfQuiet.filesBesideReport().equals(tfC.filesBesideReport()) || tfQuiet.filesBesideReport().size() != 5) return ending(tfQuiet) + ", files " + tfQuiet.filesBesideReport();
                for (String f : tfC.filesBesideReport()) if (!read(new File(tfC.dir, f)).equals(read(new File(tfQuiet.dir, f)))) return f + " differs";
                return null;
            }
        });
        //the feature criterion alone
        final Run featU = run(feat(new Spec("special-feat-alone-unchunked", "feat")));
        final Run featC = run(feat(new Spec("special-feat-alone-chunked", "feat").chunked()).arg("-debug", "y"));
        observe(featC);
        endsWith(featC, 0);
        evaluations(featC, 0);
        namesOfUnchunked(featC, featU);
        directSpecial(featC, "feat", sizes, 6);
        reportIs(featC, "ok", new String[0]);
        noFailureLine(featC);
        //The interaction criterion, the third special kind. MakeNull has no way to load interaction
        //data, so the real call of R fails for every block; the stand-in of the R methods file
        //returns the number of the evaluation over 1000 in the slot of the criterion. R scores
        //this criterion, so its values are the recorded ones, and since they depend on the
        //number of the evaluation only, the chunked tables are those of the unchunked run.
        final Run interU = run(new Spec("special-inter-alone-unchunked", "inter").inject("stub", "calls:0").slot(8));
        final Run interC = run(new Spec("special-inter-alone-chunked", "inter").chunked().inject("stub", "calls:0").slot(8));
        observe(interC);
        endsWith(interC, 0);
        evaluations(interC, CELLS);
        namesOfUnchunked(interC, interU);
        directVector(interC, "inter", sizes, 6, "the scores R returned for its samples", "recorded", new Values() {
            public Map<String, List<Double>> get() {
                return recorded(interC, "inter", 6);
            }
        });
        check(interC, "its tables named median and halfIQR are those of the unchunked run, byte for byte", new Test() {
            public String run() throws Exception {
                return sameTables(interC, interU, "inter", "median", "halfIQR");
            }
        });
        reportIs(interC, "ok", new String[0]);
        noFailureLine(interC);
        //a special criterion before an ordinary one, and after one
        for (final String crits : new String[]{"MAXTF_MSER", "MSER_MAXTF", "feat_MSER"}) {
            final String special = crits.contains("MAXTF") ? "MAXTF" : "feat";
            final String name = (crits.startsWith("MSER") ? "ordinary-before-special-" : "special-before-ordinary-") + crits;
            Spec su = new Spec(name + "-unchunked", crits), sc = new Spec(name + "-chunked", crits).chunked().arg("-debug", "y");
            final Run u = run(special.equals("MAXTF") ? tf(su) : feat(su));
            final Run c = run(special.equals("MAXTF") ? tf(sc) : feat(sc));
            observe(c);
            endsWith(c, 0);
            evaluations(c, SAMPLES);
            namesOfUnchunked(c, u);
            directSpecial(c, special, sizes, 6);
            directOrdinary(c, "MSER", CELLS);
            reportIs(c, "ok", new String[0]);
            noFailureLine(c);
        }

        //two special criteria, one after the other
        final Run twoSpecialU = run(tf(feat(new Spec("two-special-feat_MAXTF-unchunked", "feat_MAXTF"))));
        final Run twoSpecial = run(tf(feat(new Spec("two-special-feat_MAXTF-chunked", "feat_MAXTF").chunked())).arg("-debug", "y"));
        observe(twoSpecial);
        endsWith(twoSpecial, 0);
        evaluations(twoSpecial, 0);
        namesOfUnchunked(twoSpecial, twoSpecialU);
        directSpecial(twoSpecial, "feat", sizes, 6);
        directSpecial(twoSpecial, "MAXTF", sizes, 6);
        reportIs(twoSpecial, "ok", new String[0]);
        noFailureLine(twoSpecial);

        OUT.println("== E. gene sizes whose steps end on the largest size, and steps that pass it ==");
        //From 3 genes the steps are 1, 1, 2, 2: they reach 7 exactly and pass 6 and 8, which are
        //then added as the last size.
        for (final int[] range : new int[][]{{3, 7, 4}, {3, 8, 5}}) {
            final String name = "gene-sizes-" + range[0] + "-to-" + range[1];
            final int cells = range[2] * 4;
            final Run u = run(new Spec(name + "-unchunked", "MSER_FEMR").genes(range[0], range[1]));
            final Run c = run(new Spec(name + "-chunked", "MSER_FEMR").chunked().genes(range[0], range[1]));
            observe(c);
            OUT.println("OBSERVED " + name + ": the gene sizes that head the median tables: MSER " + sizes(c.table("MSER", "median")) + ", FEMR " + sizes(c.table("FEMR", "median"))
                    + "; unchunked " + sizes(u.table("MSER", "median")) + "; evaluations for the second criterion " + Math.max(0, c.calls.size() - cells * NSAMP));
            endsWith(c, 0);
            evaluations(c, 2 * cells * NSAMP);
            check(c, "the gene sizes that head the tables of both criteria are those of the unchunked run, " + range[2] + " sizes that end with " + range[1], new Test() {
                public String run() throws Exception {
                    String want = sizes(u.table("MSER", "median"));
                    if (want.split(" ").length != range[2] || !want.endsWith(" " + range[1])) return "the unchunked run has " + want;
                    for (String crit : new String[]{"MSER", "FEMR"})
                        for (String kind : KINDS) if (!sizes(c.table(crit, kind)).equals(want)) return crit + " " + kind + ": " + sizes(c.table(crit, kind)) + " against " + want;
                    return null;
                }
            });
            directOrdinary(c, "MSER", cells);
            directOrdinary(c, "FEMR", cells);
            check(c, "the tables named median and halfIQR of the first criterion are those of the unchunked run, byte for byte", new Test() {
                public String run() throws Exception {
                    return sameTables(c, u, "MSER", "median", "halfIQR");
                }
            });
            noFailureLine(c);
        }

        OUT.println("== F. a criterion with nonull in its label is passed by ==");
        final Run nonull = run(new Spec("nonull-alone-chunked", "MEANnonull").chunked());
        observe(nonull);
        endsWith(nonull, 0);
        evaluations(nonull, 0);
        check(nonull, "no table and no ranking file is written for it", new Test() {
            public String run() {
                return nonull.filesBesideReport().isEmpty() ? null : nonull.filesBesideReport().toString();
            }
        });
        reportIs(nonull, "ok", new String[0], "MEANnonull");
        noFailureLine(nonull);
        final Run beside = run(new Spec("nonull-beside-an-ordinary-criterion-chunked", "MSER_MEANnonull").chunked());
        observe(beside);
        endsWith(beside, 0);
        evaluations(beside, SAMPLES);
        onlyTheOrdinary(beside, chunkedOf.get("MSER"));
        reportIs(beside, "ok", new String[0], "MEANnonull");
        noFailureLine(beside);
        //The label that is passed by stands first: nothing is drawn for it, so the ordinary
        //criterion after it draws the blocks of its run alone.
        final Run first = run(new Spec("nonull-before-an-ordinary-criterion-chunked", "MEANnonull_MSER").chunked());
        observe(first);
        endsWith(first, 0);
        evaluations(first, SAMPLES);
        onlyTheOrdinary(first, chunkedOf.get("MSER"));
        reportIs(first, "ok", new String[0], "MEANnonull");
        noFailureLine(first);
        //The interaction criterion with nonull. MakeNull has no way to load interaction data, so a
        //run that scored it could not end well: being passed by is what makes it run. No input
        //is given for it, and none is asked for.
        final Run interNonull = run(new Spec("nonull-interaction-criterion-alone-chunked", "internonull").chunked());
        observe(interNonull);
        endsWith(interNonull, 0);
        evaluations(interNonull, 0);
        check(interNonull, "no table and no ranking file is written for it", new Test() {
            public String run() {
                return interNonull.filesBesideReport().isEmpty() ? null : interNonull.filesBesideReport().toString();
            }
        });
        reportIs(interNonull, "ok", new String[0], "internonull");
        noFailureLine(interNonull);
        //the start-up checks use the same rule: a criterion that is passed by needs no input
        final Run needsNone = run(new Spec("nonull-feature-criterion-needs-no-matrix-chunked", "featnonull").chunked());
        observe(needsNone);
        endsWith(needsNone, 0);
        reportIs(needsNone, "ok", new String[0], "featnonull");
        noFailureLine(needsNone);

        OUT.println("== G. a redraw in a chunked cell ==");
        //The seventh block, the third sample of the cell of 3 genes by 4 experiments, has an
        //undefined score and is drawn again.
        final Run redraw = run(new Spec("redraw-in-a-cell-chunked", "MSER").chunked().inject("nan", "blocks:7").slot(2));
        observe(redraw);
        endsWith(redraw, 0);
        evaluations(redraw, SAMPLES + 1);
        reportIs(redraw, "ok", new String[]{"MSER\t3\t4\t0\t1\tnone"});
        //the scores of a cell are those that were accepted: the cell of the redraw has four
        directOrdinary(redraw, "MSER", CELLS);
        check(redraw, "the other fifteen cells are those of the run without the redraw, bit for bit", new Test() {
            public String run() throws Exception {
                Run clean = chunkedOf.get("MSER");
                for (String kind : KINDS) {
                    Map<String, Double> a = table(redraw.table("MSER", kind)), b = table(clean.table("MSER", kind));
                    if (a.size() != CELLS || b.size() != CELLS) return a.size() + " and " + b.size() + " cells";
                    for (String cell : b.keySet()) if (!cell.equals("3x4") && !same(b.get(cell), a.get(cell))) return "cell " + cell + " of the table named " + kind;
                }
                return null;
            }
        });
        noFailureLine(redraw);
    }
}
