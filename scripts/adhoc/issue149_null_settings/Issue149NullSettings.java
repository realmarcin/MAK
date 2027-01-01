/*
 * Date: 2026-12-29
 * Issue: realmarcin/MAK #153 (the limit of redraws of MakeNull grows with the number of
 *        samples), #148 (one rule for the value of a sample) and #149 (null tasks record
 *        their settings, and InterPolateNulls averages only tasks made alike); #156 and #157
 *        (what the review of those found: a report of another form or without a line, the
 *        texts, and cases without a test).
 * Purpose: Child-process tests with real JRI: runs of DataMining.MakeNull, and of
 *          DataMining.InterPolateNulls on the directories they leave. A second jar, the
 *          reference, makes the files that must not change.
 * Inputs:  system properties, all set by issue149_run_tests.sh: issue149.jar,
 *          issue149.referenceJar, issue149.jriDir, issue149.work, issue149.fixtures,
 *          issue149.scripts (scripts/adhoc), issue149.minerR, issue149.classes.
 * Outputs: one directory per run under issue149.work; on standard output one RUN line per
 *          run, one PASS or FAIL line per check, OBSERVED lines that say what this jar does,
 *          and a summary line. Exit status 0 when every check holds, 1 when one does not,
 *          2 when the tests could not be made.
 * Usage:   issue149_run_tests.sh starts it.
 */
import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.StandardCopyOption;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.concurrent.TimeUnit;

public class Issue149NullSettings {

    static final int TIMEOUT_SECONDS = 120, KILL_SECONDS = 20;
    static int pass = 0, fail = 0;
    static File work, fixtures, scripts;
    static String jar, referenceJar, jriDir, minerR, classes, javaBin;
    static boolean nativeFlag;

    interface Test {
        /* null when the check holds, otherwise what was found */
        String run() throws Exception;
    }

    /* What one child process left behind. */
    static final class Run {
        String label;
        File dir;
        int exit;
        boolean timedOut;
        String stdout = "", stderr = "";

        List<String> errLines() {
            List<String> l = new ArrayList<String>();
            for (String s : stderr.split("\n")) if (s.trim().length() > 0 && !s.startsWith("WARNING: ") && !s.startsWith("Picked up JAVA_TOOL_OPTIONS")) l.add(s);
            return l;
        }

        /* the reason of the one failure line, or null when standard error holds anything else */
        String reason() {
            List<String> l = errLines();
            if (l.size() != 1 || !l.get(0).startsWith("MAK FAILED ")) return null;
            String[] f = l.get(0).split("; ", -1);
            return f.length == 9 && f[3].startsWith("reason=") ? f[3].substring("reason=".length()) : null;
        }

        String ending() {
            return timedOut ? "stopped by the test" : "exit " + exit;
        }

        /* every file under the directories of the output, by its path, but not the report */
        List<String> outputs() {
            List<String> l = new ArrayList<String>();
            for (String d : new String[]{"tables", "tables_top", "tables_samp"}) {
                String[] names = new File(dir, d).list();
                if (names != null) for (String n : names) l.add(d + "/" + n);
            }
            java.util.Collections.sort(l);
            return l;
        }

        String report() throws Exception {
            File[] fs = new File(dir, "tables_out").listFiles();
            if (fs != null) for (File f : fs) if (f.getName().contains("_redraws_")) return read(f);
            return null;
        }

        int redraws() {
            int n = 0;
            for (String s : stdout.split("\n")) if (s.startsWith("MakeNull redraw ") && s.contains(" in the cell: ")) n++;
            return n;
        }

        boolean ok() {
            return !timedOut && exit == 0 && errLines().isEmpty();
        }
    }

    public static void main(String[] args) {
        try {
            jar = need("jar");
            referenceJar = need("referenceJar");
            jriDir = need("jriDir");
            minerR = need("minerR");
            classes = need("classes");
            work = new File(need("work"));
            fixtures = new File(need("fixtures"));
            scripts = new File(need("scripts"));
            javaBin = new File(System.getProperty("java.home"), "bin/java").getPath();
            String spec = System.getProperty("java.specification.version");
            nativeFlag = !spec.startsWith("1.") && Integer.parseInt(spec) >= 24;
            if (work.exists() || !work.mkdirs()) throw new IllegalStateException("the work directory exists or cannot be made: " + work);
            limit();
            rule();
            lines();
            unusedInputs();
            averages();
            required();
            shortened();
            flow();
            System.out.println("ISSUE149 NULL SETTINGS SUMMARY pass=" + pass + " fail=" + fail);
            System.exit(fail == 0 ? 0 : 1);
        } catch (Throwable e) {
            System.out.println("ISSUE149 NULL SETTINGS ERROR " + e);
            e.printStackTrace(System.out);
            System.exit(2);
        }
    }

    static String need(String property) {
        String v = System.getProperty("issue149." + property);
        if (v == null || v.length() == 0) throw new IllegalStateException("system property issue149." + property + " is not set");
        return v;
    }

    static String read(File f) throws Exception {
        return new String(Files.readAllBytes(f.toPath()), StandardCharsets.UTF_8);
    }

    static void write(File f, String s) throws Exception {
        Files.write(f.toPath(), s.getBytes(StandardCharsets.UTF_8));
    }

    static String sha(File f) throws Exception {
        StringBuilder sb = new StringBuilder();
        for (byte b : MessageDigest.getInstance("SHA-256").digest(Files.readAllBytes(f.toPath()))) sb.append(String.format("%02x", b));
        return sb.toString();
    }

    /* a text with the directories of this test run written as words */
    static String portable(String s) {
        return s.replace(work.getPath(), "WORK").replace(fixtures.getPath(), "FIXTURES").replace(scripts.getPath(), "TESTS").replace(minerR, "MINER_R");
    }

    static void check(String label, String what, Test t) {
        String found;
        try {
            found = t.run();
        } catch (Throwable e) {
            found = "the check itself failed: " + e;
        }
        if (found == null) pass++;
        else fail++;
        String shown = found == null ? "" : portable(found.replace('\n', ' ').replace('\t', ' '));
        System.out.println((found == null ? "PASS " : "FAIL ") + label + ": " + what + (found == null ? "" : " [" + (shown.length() > 600 ? shown.substring(0, 600) + " ..." : shown) + "]"));
    }

    /* Starts a process with a time limit and reads its two streams from files. */
    static Run child(String label, File dir, List<String> cmd, Map<String, String> env, File out, File err) throws Exception {
        Run r = new Run();
        r.label = label;
        r.dir = dir;
        ProcessBuilder pb = new ProcessBuilder(cmd);
        pb.directory(dir);
        pb.environment().remove("CLASSPATH");
        pb.environment().remove("JAVA_TOOL_OPTIONS");
        if (env != null) pb.environment().putAll(env);
        pb.redirectInput(new File("/dev/null"));
        pb.redirectOutput(out);
        pb.redirectError(err);
        Process p = pb.start();
        if (p.waitFor(TIMEOUT_SECONDS, TimeUnit.SECONDS)) r.exit = p.exitValue();
        else {
            p.destroyForcibly();
            if (!p.waitFor(KILL_SECONDS, TimeUnit.SECONDS)) throw new IllegalStateException("the process of " + label + " cannot be ended");
            r.timedOut = true;
            r.exit = -1;
        }
        r.stdout = read(out);
        r.stderr = read(err);
        return r;
    }

    // ------------------------------------------------------------------ MakeNull

    static String part, noBlock, oneGene;

    /* A MakeNull run: gene sizes and experiment sizes 3 to 6, four samples for a cell, the seed
       1234. An option given in more replaces that of the standard command or is added. */
    static Run makeNull(String theJar, String name, String crits, String... more) throws Exception {
        File d = new File(work, name);
        if (!new File(d, "tables").mkdirs()) throw new IllegalStateException("cannot make " + d);
        Run r = task(theJar, name, d, new File(d, "tables/null").getPath(), "1234", crits, null, more);
        System.out.println(portable("RUN " + name + ": MakeNull" + (theJar.equals(jar) ? "" : " of the reference jar") + ", " + crits + (more.length > 0 ? ", " + String.join(" ", more) : "") + ", " + r.ending() + ", redraws " + r.redraws()));
        return r;
    }

    static Run task(String theJar, String name, File dir, String out, String seed, String crits, Map<String, String> env, String... more) throws Exception {
        Map<String, String> o = new LinkedHashMap<String, String>();
        o.put("-source", minerR);
        o.put("-intxt", new File(fixtures, "expr_main.txt").getPath());
        o.put("-inR", new File(fixtures, "expr_main.Rdata").getPath());
        o.put("-out", out);
        o.put("-gmin", "3");
        o.put("-gmax", "6");
        o.put("-emin", "3");
        o.put("-emax", "6");
        o.put("-nsamp", "4");
        o.put("-genes", new File(fixtures, "expr_main_geneids.txt").getPath());
        o.put("-seed", seed);
        o.put("-crits", crits);
        o.put("-frxnsign", "F");
        o.put("-abs", "0,0,0");
        o.put("-debug", "n");
        if (crits.contains("MAXTF")) o.put("-inTF", new File(scripts, "issue11_score_validation/fixture/tf_map.txt").getPath());
        if (crits.contains("feat")) o.put("-infeat", new File(scripts, "issue11_score_validation/fixture/feat_main.txt").getPath());
        for (int a = 0; a + 1 < more.length; a += 2) o.put(more[a], more[a + 1]);
        List<String> cmd = new ArrayList<String>();
        cmd.add(javaBin);
        if (nativeFlag) cmd.add("--enable-native-access=ALL-UNNAMED");
        cmd.addAll(Arrays.asList("-Djava.library.path=" + jriDir, "-Xmx1G", "-cp", theJar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath(), "DataMining.MakeNull"));
        for (Map.Entry<String, String> e : o.entrySet()) if (e.getValue() != null) cmd.addAll(Arrays.asList(e.getKey(), e.getValue()));
        File logs = new File(dir, "logs");
        logs.mkdirs();
        return child(name, dir, cmd, env, new File(logs, "stdout-" + seed + ".log"), new File(logs, "stderr-" + seed + ".log"));
    }

    /* The same run with the reference jar leaves the same files, byte for byte: the tables, the
       values file and the ranking files. Only the scale tables differ since issue 40: they are named
       halfIQR and hold half of what the reference jar writes. The report is not compared here. */
    static void asReference(final Run r, String crits, String... more) throws Exception {
        compared(r, makeNull(referenceJar, r.label + "-reference", crits, more));
    }

    static void compared(final Run r, final Run ref) throws Exception {
        check(r.label, "the tables, the values file and the ranking file are, byte for byte, those of the reference jar, and each value of a scale table is half of the one there", () -> {
            if (!ref.ok() || !r.ok()) return "the reference run: " + ref.ending() + "; this run: " + r.ending();
            List<String> want = new ArrayList<String>();
            for (String f : ref.outputs()) want.add(f.replace("_0.5IQR_", "_halfIQR_"));
            java.util.Collections.sort(want);
            List<String> got = new ArrayList<String>(r.outputs());
            java.util.Collections.sort(got);
            if (want.isEmpty() || !want.equals(got)) return got + " against " + want;
            for (String f : ref.outputs()) {
                File a = new File(ref.dir, f), b = new File(r.dir, f.replace("_0.5IQR_", "_halfIQR_"));
                if (f.contains("_0.5IQR_")) {
                    String wrong = halves(read(a), read(b));
                    if (wrong != null) return b.getName() + ": " + wrong;
                } else if (!Arrays.equals(Files.readAllBytes(a.toPath()), Files.readAllBytes(b.toPath()))) return f + " differs";
            }
            return null;
        });
    }

    /* null when every value of the second table is half of the one in the first, else the first that is not. The
       first line holds the gene sizes, and in a table over both sizes, whose lines are as long as the first one, the
       first cell of each other line is the experiment size: those are the same. */
    static String halves(String full, String half) {
        String[] a = full.split("\n"), b = half.split("\n");
        if (a.length != b.length) return b.length + " lines, not " + a.length;
        for (int i = 0; i < a.length; i++) {
            String[] x = a[i].split("\t", -1), y = b[i].split("\t", -1);
            if (x.length != y.length) return "line " + (i + 1) + " has " + y.length + " cells, not " + x.length;
            for (int j = 0; j < x.length; j++)
                if (i == 0 || j == 0 && x.length == a[0].split("\t", -1).length) {
                    if (!x[j].equals(y[j])) return "the size " + y[j] + ", not " + x[j];
                } else if (Double.compare(Double.parseDouble(x[j]) / 2, Double.parseDouble(y[j])) != 0) return y[j] + " is not half of " + x[j];
        }
        return null;
    }

    /* the rows of a report: what stands after the line with the column names */
    static List<String> rows(String report) {
        List<String> l = new ArrayList<String>();
        boolean on = false;
        if (report != null) for (String s : report.split("\n")) {
            if (on) l.add(s);
            if (s.startsWith("criterion\tgenes\t")) on = true;
        }
        return l;
    }

    static void observe(Run r) throws Exception {
        System.out.println(portable("OBSERVED " + r.label + ": " + r.ending() + "; redraws " + r.redraws() + "; files beside the report " + r.outputs().size() + "; rows " + rows(r.report()).toString().replace('\t', ' ')
                + "; reason: " + r.reason()));
    }

    // ------------------------------------------------------------------ 1. the limit of redraws

    static void finished(final Run r, final int files) {
        check(r.label, "the run ends with status 0 and nothing on standard error, and writes its " + files + " files and a report with outcome ok", () ->
                r.ok() && r.outputs().size() == files && r.report() != null && r.report().startsWith("outcome\tok\n") ? null : r.ending() + ", " + r.outputs() + ", " + r.reason());
    }

    static void atLimit(final Run r, final int redraws, final String reasonEnd) {
        check(r.label, "the run ends with status 1 after " + redraws + " redraws of the cell, and its one failure line has a reason that ends in: " + reasonEnd, () ->
                !r.timedOut && r.exit == 1 && r.reason() != null && r.reason().endsWith(", and the cell has had its " + reasonEnd)
                        && r.stderr.contains(", redraws in the cell " + redraws + "; ") ? null : r.ending() + ", " + r.redraws() + " redraws, " + r.reason());
        check(r.label, "no table, no values file and no ranking file is written, and the report says failed; its last row is that of the cell, with its " + redraws + " redraws and the word incomplete", () -> {
            List<String> l = rows(r.report());
            return r.outputs().isEmpty() && l.size() > 0 && r.report().startsWith("outcome\tfailed\n") && l.get(l.size() - 1).matches("MAXTF\t[0-9]+\t6\t0\t" + redraws + "\tincomplete\tnone") ? null : r.outputs() + ", " + r.report();
        });
    }

    static void limit() throws Exception {
        System.out.println("== 1. The limit of redraws (issue 153) ==");
        //values for g01 to g05 only: of the blocks of 4, 5, 6 and 7 genes 12.6, 6.3, 2.8 and 1.0 percent have none of them
        part = new File(scripts, "issue98_tf_helper/fixture/tf_map_part.txt").getPath();
        //one TF of three has values: no block has a score
        noBlock = new File(scripts, "issue145_tf_places/fixture/tf_map_one_tf_of_three.txt").getPath();
        //a block has a score only when it holds g05: 79 percent of the blocks of 3 genes have none
        oneGene = new File(scripts, "issue145_tf_places/fixture/tf_map_second_tf_for_one_gene.txt").getPath();
        for (final String chunked : new String[]{"F", "T"}) {
            String path = chunked.equals("T") ? "-chunked" : "";
            final int files = chunked.equals("T") ? 5 : 6;
            String[] ten = {"-inTF", part, "-gmin", "4", "-gmax", "7", "-chunked", chunked, "-nsamp", "10"}, many = ten.clone();
            many[9] = "200";
            final Run small = makeNull(jar, "limit-a-tenth-10-samples" + path, "MAXTF", ten);
            observe(small);
            finished(small, files);
            asReference(small, "MAXTF", ten);
            final Run large = makeNull(jar, "limit-a-tenth-200-samples" + path, "MAXTF", many);
            observe(large);
            finished(large, files);
            check(large.label, "a cell of the finished run had more than 20 redraws, and none more than its 200 samples; the report counts every redraw", () -> {
                int most = 0, all = 0;
                for (String row : rows(large.report())) {
                    int n = Integer.parseInt(row.split("\t")[4]);
                    most = Math.max(most, n);
                    all += n;
                }
                return most > 20 && most <= 200 && all == large.redraws() ? null : "most " + most + ", all " + all + ", redraws " + large.redraws();
            });
            final Run none = makeNull(jar, "limit-no-draw-has-a-score-200-samples" + path, "MAXTF", "-inTF", noBlock, "-chunked", chunked, "-nsamp", "200");
            observe(none);
            atLimit(none, 20, "20 redraws, the limit while no sample of the cell has a score");
            final Run over = makeNull(jar, "limit-passed-30-samples" + path, "MAXTF", "-inTF", oneGene, "-chunked", chunked, "-nsamp", "30");
            observe(over);
            atLimit(over, 30, "30 redraws, the limit for 30 samples");
            //up to 20 samples: the line of before, to the letter, in both cases
            for (final String n : new String[]{"4", "20"}) {
                for (final String map : new String[]{noBlock, oneGene}) {
                    String name = "limit-as-before-" + (map.equals(noBlock) ? "no-score-" : "passed-") + n + "-samples" + path;
                    String[] o = {"-inTF", map, "-chunked", chunked, "-nsamp", n};
                    final Run same = makeNull(jar, name, "MAXTF", o), ref = makeNull(referenceJar, name + "-reference", "MAXTF", o);
                    if (ref.exit == 0) {
                        System.out.println("OBSERVED " + name + ": the run finishes with the reference jar");
                        finished(same, files);
                        compared(same, ref);
                        continue;
                    }
                    atLimit(same, 20, "20 redraws");
                    check(name, "the failure line is that of the reference jar, to the letter, apart from the directory of the run", () ->
                            same.stderr.replace(same.dir.getPath(), "DIR").equals(ref.stderr.replace(ref.dir.getPath(), "DIR")) ? null : same.stderr + " against " + ref.stderr);
                }
            }
        }
        final Run clean = makeNull(jar, "limit-finished-before-30-samples", "MSER_FEMR", "-nsamp", "30");
        finished(clean, 12);
        asReference(clean, "MSER_FEMR", "-nsamp", "30");
        //more than 20 samples, and redraws that stay under the old limit
        String[] few = {"-inTF", part, "-gmin", "6", "-gmax", "9", "-nsamp", "100"};
        final Run redrawn = makeNull(jar, "limit-finished-before-100-samples-with-redraws", "MAXTF", few);
        observe(redrawn);
        finished(redrawn, 6);
        asReference(redrawn, "MAXTF", few);
        check(redrawn.label, "the run had redraws", () -> redrawn.redraws() > 0 ? null : "none");
        //a criterion that R scores: about one block in seven has no score, for either of the two reasons
        for (final String fails : new String[]{"nan:7", "error:7"}) {
            for (final String chunked : new String[]{"F", "T"}) {
                final Run r = standIn(jar, "limit-R-criterion-" + fails.replace(":7", "") + "-200-samples" + (chunked.equals("T") ? "-chunked" : ""), "ISSUE149_FAILS", fails, "MSER", "-nsamp", "200", "-chunked", chunked);
                observe(r);
                finished(r, chunked.equals("T") ? 5 : 6);
                check(r.label, "MSER, which R scores: a cell of the finished run had more than 20 redraws and none more than its 200 samples, all of the kind " + (fails.startsWith("nan") ? "undefined" : "block failure"), () -> {
                    int most = 0, other = 0;
                    for (String s : rows(r.report())) {
                        String[] f = s.split("\t");
                        most = Math.max(most, Integer.parseInt(f[fails.startsWith("nan") ? 4 : 3]));
                        other += Integer.parseInt(f[fails.startsWith("nan") ? 3 : 4]);
                    }
                    return most > 20 && most <= 200 && other == 0 ? null : "most " + most + ", other " + other;
                });
            }
        }
    }

    // ------------------------------------------------------------------ 2. one rule for the value of a sample

    static String said(Run probe, String start) {
        for (String s : probe.stdout.split("\n")) if (s.startsWith("ISSUE149 " + start + " ")) return s.substring("ISSUE149 ".length() + start.length() + 1);
        return null;
    }

    /* A run with the R methods file that puts values into more slots of the raw criteria. */
    static Run twoSlots(String theJar, String name, String slots, String crits, String... more) throws Exception {
        return standIn(theJar, name, "ISSUE149_SLOTS", slots, crits, more);
    }

    /* A run with that file. variable and value tell it what to do. */
    static Run standIn(String theJar, String name, String variable, String value, String crits, String... more) throws Exception {
        File d = new File(work, name);
        if (!new File(d, "tables").mkdirs()) throw new IllegalStateException("cannot make " + d);
        Map<String, String> env = new TreeMap<String, String>();
        env.put("ISSUE149_MINER_R", minerR);
        env.put(variable, value);
        String[] all = Arrays.copyOf(more, more.length + 2);
        all[more.length] = "-source";
        all[more.length + 1] = new File(scripts, "issue149_null_settings/fixture/two_slots.R").getPath();
        Run r = task(theJar, name, d, new File(d, "tables/null").getPath(), "1234", crits, env, all);
        System.out.println(portable("RUN " + name + ": MakeNull with " + (variable.equals("ISSUE149_SLOTS") ? "values in slot " + value + " too, " : "blocks without a score, " + value + ", ") + crits + (more.length > 0 ? ", " + String.join(" ", more) : "") + ", " + r.ending()));
        return r;
    }

    static File tableOf(Run r, String crit, String kind) {
        return new File(r.dir, "tables/null_abs000_expr_" + crit + "_" + kind + "_1234.txt");
    }

    /* the ranking file of a criterion */
    static String ranking(Run r, String crit) throws Exception {
        return read(new File(r.dir, "tables_top/null__abs000_expr_" + crit + "_1234_top1.txt"));
    }

    static void sameTables(final Run a, final Run b, final String crit, final String what) {
        check(a.label, what, () -> {
            if (!a.ok() || !b.ok()) return a.ending() + " and " + b.ending();
            for (String kind : new String[]{"median", "halfIQR"}) if (!read(tableOf(a, crit, kind)).equals(read(tableOf(b, crit, kind)))) return kind + ": " + read(tableOf(a, crit, kind)) + " against " + read(tableOf(b, crit, kind));
            return null;
        });
    }

    static void rule() throws Exception {
        System.out.println("== 2. One rule for the value of a sample (issue 148) ==");
        final Run probe = child("rule", work, Arrays.asList(javaBin, "-cp", classes + File.pathSeparator + jar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath(), "Issue149RuleProbe"), null, new File(work, "rule.out"), new File(work, "rule.err"));
        check("rule", "the probe runs to its end", () -> probe.ok() && probe.stdout.contains("ISSUE149 RULE DONE") ? null : probe.ending() + ", " + probe.stderr);
        int differ = 0;
        //the case, and its value by the rule of the miners, worked out by hand from 0.5 and 0.25 in the two slots
        String[][] cases = {{"MEAN slots 0,9", "0.5"}, {"MEAN slots 0,1", "0.75"}, {"MEDRMEAN slots 0,9", "0.5"}, {"MEDCMEAN slots 0,9", "0.5"}, {"MSER slots 1,9", "0.5"}, {"MSER slots 1,2", "0.75"},
                {"MAXTF slots 9,1", "0.5"}, {"MSER_MEDRMEAN slots 0,1", "0.375"}, {"MSEC_MEDCMEAN slots 0,1", "0.375"}, {"MSE_MEAN slots 0,1", "0.375"}, {"BinaryRMAXTF slots 1,9", "0.25"},
                {"MSERMAXTF slots 1,9", "0.375"}, {"feat slots 8,0", "0.75"}};
        for (final String[] c : cases) {
            final String line = said(probe, "RULE " + c[0]);
            System.out.println("OBSERVED rule " + c[0] + ": " + line);
            check("rule", c[0] + ": the method, which is told neither the place of the criterion nor the path, gives " + c[1] + ", the value of the miners", () ->
                    line != null && line.startsWith("method " + c[1] + " miners " + c[1] + " ") ? null : "" + line);
            String[] f = line == null ? new String[0] : line.split(" ");
            if (f.length == 10 && !(f[5].equals(f[7]) && f[7].equals(f[9]))) differ++;
        }
        final int differing = differ;
        check("rule", "the cases reach the difference: for seven of them the rules of before give more than one value", () -> differing == 7 ? null : differing + " cases");
        final String labels = said(probe, "LABELS");
        System.out.println("OBSERVED rule labels: " + labels);
        //AssignCrit sets no mean for these three, so the TF score alone is the value, 0.25 at weight one; a miner adds the mean
        for (final String c : new String[]{"MEANMAXTF", "MEDRMEANMAXTF", "MEDCMEANMAXTF"}) {
            final String line = said(probe, "RULE " + c + " slots 0,9");
            System.out.println("OBSERVED rule " + c + ": " + line);
            check("rule", c + " is outside the rule of the miners (issue 158): the method gives the TF score alone, 0.25, as both paths did, and the miners give 0.375", () ->
                    line != null && line.equals("method 0.25 miners 0.375 first 0.25 later 0.25 chunked 0.25") ? null : "" + line);
        }
        final String needs = said(probe, "NEEDS");
        System.out.println("OBSERVED rule needs: " + needs);
        check("rule", "for every label that -crits passes whole, alone and joined with MAXTF, the files the label is said to need are those of the TF part and the index that AssignCrit gives it", () -> needs != null && needs.endsWith(" other []") && !needs.startsWith("0 ") ? null : "" + needs);
        check("rule", "for every label of CRIT_LABELS that -crits passes whole and that gets a table, the mean entry from the label is that of the miners; the three labels that join a mean and MAXTF are not in CRIT_LABELS and are outside the rule", () -> labels != null && labels.endsWith(" other []") && !labels.startsWith("0 ") ? null : "" + labels);

        //The same through whole runs: a value in the TF slot beside the mean, and a value in the
        //MSE slot beside the TF score of a label that joins a Binary criterion and MAXTF.
        final Run first = twoSlots(jar, "two-slots-MEAN-first", "10", "MEAN"), later = twoSlots(jar, "two-slots-MEAN-later", "10", "FEMR_MEAN");
        final Run chunkedFirst = twoSlots(jar, "two-slots-MEAN-first-chunked", "10", "MEAN", "-chunked", "T");
        sameTables(first, later, "MEAN", "the median and the halfIQR table of MEAN as the first criterion are, byte for byte, those of MEAN as the second, which has the same blocks");
        sameTables(chunkedFirst, first, "MEAN", "the median and the halfIQR table of the chunked run are, byte for byte, those of the unchunked run");
        check(first.label, "the ranking file of the unchunked run is, byte for byte, that of the chunked run", () -> ranking(first, "MEAN").equals(ranking(chunkedFirst, "MEAN")) ? null : ranking(first, "MEAN") + " against " + ranking(chunkedFirst, "MEAN"));
        final Run laterChunked = twoSlots(jar, "two-slots-MEAN-later-chunked", "10", "FEMR_MEAN", "-chunked", "T"), laterPlain = makeNull(jar, "one-slot-MEAN-later-chunked", "FEMR_MEAN", "-chunked", "T");
        sameTables(laterChunked, laterPlain, "MEAN", "chunked and second, the TF slot does not enter MEAN: its two tables are those of the run with the real methods file");
        final Run plain = makeNull(jar, "one-slot-MEAN-first", "MEAN");
        sameTables(first, plain, "MEAN", "unchunked and first, the TF slot does not enter MEAN: its two tables are those of the run with the real methods file");
        final Run binary = twoSlots(jar, "two-slots-BinaryRMAXTF", "2", "BinaryRMAXTF"), binaryChunked = twoSlots(jar, "two-slots-BinaryRMAXTF-chunked", "2", "BinaryRMAXTF", "-chunked", "T");
        sameTables(binaryChunked, binary, "BinaryR", "the median and the halfIQR table of the joined label are, byte for byte, those of the unchunked run");

        //nothing that finishes today changes: the criteria whose mask or weighting is now another
        for (String crits : new String[]{"MEAN", "MEDRMEAN", "MEDCMEAN", "Binary", "BinaryR", "BinaryC", "BinaryRMAXTF", "MEAN_MEDRMEAN_MEDCMEAN_MSER_FEMR", "MAXTF_MEAN", SCORED_IN_R + "_MAXTF_feat"}) {
            for (String chunked : new String[]{"F", "T"}) {
                Run r = makeNull(jar, "as-master-" + (crits.startsWith(SCORED_IN_R) ? "all-27-criteria" : crits) + (chunked.equals("T") ? "-chunked" : ""), crits, "-chunked", chunked);
                asReference(r, crits, "-chunked", chunked);
            }
        }
        for (String crits : new String[]{"MSER", "feat", "KENDALLR_CORR_EUCR_SPEARMANR", "MSERMAXTF", "MEDRMEANMAXTF"}) asReference(makeNull(jar, "as-master-" + crits, crits), crits);
    }

    // ------------------------------------------------------------------ 3. the settings in the report

    /* the criteria that have averages and run with the fixtures: not inter, which has no fixture, nor LARSRE and LARSCE, which need the R package lars */
    static final String EVERY = "MSER_MSE_MSEC_MADR_KENDALLR_KENDALLC_BinaryR_BinaryC_FEMR_FEMC_MEAN_MEDCMEAN_MEDRMEAN_MAXTF_feat_CORR_CORC_EUCR_EUCC_SPEARMANR_SPEARMANC";
    /* The criteria that -crits passes whole, that get a table and that run with the fixtures: also those over rows and columns together, which have no averages. SCORED_IN_R are those that need no TF map and no feature matrix. */
    static final String SCORED_IN_R = "MSE_MSER_MSEC_MADR_KENDALL_KENDALLR_KENDALLC_COR_CORR_CORC_EUC_EUCR_EUCC_SPEARMAN_SPEARMANR_SPEARMANC_FEM_FEMR_FEMC_MEAN_MEDRMEAN_MEDCMEAN_Binary_BinaryR_BinaryC";
    static final String[] INPUTS = {"-source", "-intxt", "-inR", "-infeat", "-inTF", "-genes"};
    static final String COLUMNS = "criterion\tgenes\texperiments\tredraws_block_failure\tredraws_undefined\tshare_dropped\tfirst_R_error\n";

    /* the input file a run was started with, or null: the last value for the option in a list of options */
    static String given(String option, String crits, String... more) {
        String v = null;
        if (option.equals("-source")) v = minerR;
        if (option.equals("-intxt")) v = new File(fixtures, "expr_main.txt").getPath();
        if (option.equals("-inR")) v = new File(fixtures, "expr_main.Rdata").getPath();
        if (option.equals("-genes")) v = new File(fixtures, "expr_main_geneids.txt").getPath();
        if (option.equals("-inTF") && crits.contains("MAXTF")) v = new File(scripts, "issue11_score_validation/fixture/tf_map.txt").getPath();
        if (option.equals("-infeat") && crits.contains("feat")) v = new File(scripts, "issue11_score_validation/fixture/feat_main.txt").getPath();
        for (int a = 0; a + 1 < more.length; a += 2) if (more[a].equals(option)) v = more[a + 1];
        return v;
    }

    /* The head of the report of a run, whole, worked out here; its rows are not looked at. */
    static void headIs(final Run r, final String outcome, final String settings, final String crits, final String... more) {
        check(r.label, "the head of the report is, to the letter, the outcome " + outcome + ", the samples, the criteria passed by, the settings " + settings.replace('\t', ' ').replace("\n", " | ")
                + " and the digest of each input file that was given, in the order -source, -intxt, -inR, -infeat, -inTF, -genes, then the column names", () -> {
            String want = "outcome\t" + outcome + "\nsamples_per_cell\t" + (Arrays.asList(more).contains("-nsamp") ? more[Arrays.asList(more).indexOf("-nsamp") + 1] : "4") + "\ncriteria_passed_by\tnone\n" + settings + "\n";
            for (String i : INPUTS) if (given(i, crits, more) != null) want += "sha256_" + i + "\t" + sha(new File(given(i, crits, more))) + "\n";
            want += COLUMNS;
            String got = "" + r.report();
            return got.startsWith(want) && !got.contains("/") && !got.contains("expr_main") && !got.contains("null_") ? null : got + " in place of " + want;
        });
    }

    static void lines() throws Exception {
        System.out.println("== 3. The settings in the redraw report (issue 149) ==");
        String sizes = "gene_sizes\t3,4,5,6\nexperiment_sizes\t3,4,5,6\n";
        headIs(makeNull(jar, "report-plain", "MSER_FEMR"), "ok", "table_form\t1\ncriteria\tMSER,FEMR\n" + sizes + "abs\t0,0,0\nfrxnsign\tfalse\npath\tunchunked", "MSER_FEMR");
        String[] other = {"-abs", "1,0,1", "-frxnsign", "T", "-chunked", "T"};
        headIs(makeNull(jar, "report-other-settings", "MSER_feat_MAXTF", other), "ok", "table_form\t1\ncriteria\tMSER,feat,MAXTF\n" + sizes + "abs\t1,0,1\nfrxnsign\ttrue\npath\tchunked", "MSER_feat_MAXTF", other);
        String[] absent = {"-abs", null, "-frxnsign", null, "-genes", null};
        headIs(makeNull(jar, "report-options-left-out", "MSER", absent), "ok", "table_form\t1\ncriteria\tMSER\n" + sizes + "abs\t0,0,0\nfrxnsign\tfalse\npath\tunchunked", "MSER", absent);
        headIs(makeNull(jar, "report-joined-label", "MSERMAXTF"), "ok", "table_form\t1\ncriteria\tMSER(MSERMAXTF)\n" + sizes + "abs\t0,0,0\nfrxnsign\tfalse\npath\tunchunked", "MSERMAXTF");
        String[] failing = {"-inTF", noBlock};
        final Run failed = makeNull(jar, "report-of-a-failed-run", "MAXTF", failing);
        headIs(failed, "failed", "table_form\t1\ncriteria\tMAXTF\n" + sizes + "abs\t0,0,0\nfrxnsign\tfalse\npath\tunchunked", "MAXTF", failing);
        check(failed.label, "the run has status 1", () -> failed.exit == 1 ? null : failed.ending());
        //the steps from 3 genes are 1, 1, 2, 2: they pass 8, which is then the last size
        for (final String chunked : new String[]{"F", "T"}) {
            final Run steps = makeNull(jar, "report-sizes" + (chunked.equals("T") ? "-chunked" : ""), "MSER", "-gmax", "8", "-emax", "11", "-chunked", chunked);
            check(steps.label, "the two size lists are those that head the table, and not every size of the range", () -> {
                String[] t = read(tableOf(steps, "MSER", "median")).split("\n");
                String genes = t[0].trim().replace('\t', ','), exps = "";
                for (int a = 1; a < t.length; a++) exps += (a == 1 ? "" : ",") + t[a].split("\t")[0];
                String report = "" + steps.report();
                return report.contains("\ngene_sizes\t" + genes + "\nexperiment_sizes\t" + exps + "\n") && genes.endsWith("8") && exps.endsWith("11") && genes.split(",").length < 6 && exps.split(",").length < 9
                        ? null : genes + " and " + exps + " against " + report;
            });
        }
    }

    /* Why InterPolateNulls passes over a file that only some tasks were given: the files of
       criteria that do not use a TF map, a feature matrix or gene labels are the same with them. */
    static void unusedInputs() throws Exception {
        File f11 = new File(scripts, "issue11_score_validation/fixture");
        for (String chunked : new String[]{"F", "T"}) {
            final Run with = makeNull(jar, "files-not-used-given" + (chunked.equals("T") ? "-chunked" : ""), SCORED_IN_R, "-chunked", chunked,
                    "-inTF", new File(f11, "tf_map.txt").getPath(), "-infeat", new File(f11, "feat_main.txt").getPath());
            final Run without = makeNull(jar, "files-not-used-absent" + (chunked.equals("T") ? "-chunked" : ""), SCORED_IN_R, "-chunked", chunked, "-genes", null);
            check(with.label, "a run of the 25 criteria " + SCORED_IN_R.replace('_', ' ') + " writes, byte for byte, the same files with a TF map, a feature matrix and gene labels as without", () -> {
                String[] a = new File(with.dir, "tables").list(), b = new File(without.dir, "tables").list();
                Arrays.sort(a);
                Arrays.sort(b);
                if (!with.ok() || !without.ok() || a.length < 100 || !Arrays.equals(a, b)) return with.ending() + ", " + without.ending() + ", " + a.length + " and " + b.length + " files";
                for (String n : a) if (!Arrays.equals(Files.readAllBytes(new File(with.dir, "tables/" + n).toPath()), Files.readAllBytes(new File(without.dir, "tables/" + n).toPath()))) return n + " differs";
                return null;
            });
        }
    }

    // ------------------------------------------------------------------ 4. InterPolateNulls

    /* A directory of null tasks. Each task is an array: the jar ("new" for the jar under test,
       "old" for the reference), the seed, the criteria, then options. */
    static File tasks(String name, String[]... all) throws Exception {
        File d = new File(work, name);
        if (!new File(d, "nulls").mkdirs()) throw new IllegalStateException("cannot make " + d);
        String failed = "";
        for (String[] t : all) {
            String[] more = Arrays.copyOfRange(t, 3, t.length);
            Run r = task(t[0].equals("old") ? referenceJar : jar, name + " task " + t[1], d, new File(d, "nulls/fx_" + t[1]).getPath(), t[1], t[2], null, more);
            if (r.timedOut || r.exit != 0) failed += "task " + t[1] + ": " + r.ending() + ", " + r.stderr + " ";
        }
        final String ended = failed;
        check(name, "the " + all.length + " null tasks of the directory end with status 0", () -> ended.length() == 0 ? null : ended);
        return d;
    }

    static File reportFile(File d, String seed, String crits) {
        return new File(d, "nulls_out/fx_" + seed + "_abs000_redraws_" + crits.replace('_', '-') + "_" + seed + ".txt");
    }

    /* Changes a line of a report. A jar that writes no report, or not that line, leaves it as it is, and the check that follows fails. */
    static void changeReport(File f, String find, String put) throws Exception {
        if (f.isFile()) write(f, read(f).replace(find, put));
    }

    static Run average(String theJar, File d, String out, String... more) throws Exception {
        if (!new File(d, out).mkdirs()) throw new IllegalStateException("cannot make " + out);
        List<String> cmd = new ArrayList<String>(Arrays.asList(javaBin, "-cp", theJar, "DataMining.InterPolateNulls", "nulls/", out + "/fx_"));
        cmd.addAll(Arrays.asList(more));
        return child(d.getName(), d, cmd, null, new File(d, out + ".log"), new File(d, out + ".err"));
    }

    /* The reference jar averages the same tables. It knows a scale table only by its name of before
       issue 40, so it is given a copy of the directory with that name in the place of halfIQR, and
       its averages get the name halfIQR again. No value is changed. */
    static Run averageAsBefore(File d, String... more) throws Exception {
        boolean renamed = false;
        for (String s : new String[]{"", "_out"}) {
            File from = new File(d, "nulls" + s), to = new File(d, "nulls-as-before" + s);
            if (!from.isDirectory()) continue;
            if (!to.mkdirs()) throw new IllegalStateException("cannot make " + to);
            for (String n : from.list()) {
                renamed |= n.contains("_halfIQR_");
                Files.copy(new File(from, n).toPath(), new File(to, n.replace("_halfIQR_", "_0.5IQR_")).toPath());
            }
        }
        if (!new File(d, "out-reference").mkdirs()) throw new IllegalStateException("cannot make out-reference");
        List<String> cmd = new ArrayList<String>(Arrays.asList(javaBin, "-cp", referenceJar, "DataMining.InterPolateNulls", "nulls-as-before/", "out-reference/fx_"));
        cmd.addAll(Arrays.asList(more));
        Run r = child(d.getName(), d, cmd, null, new File(d, "out-reference.log"), new File(d, "out-reference.err"));
        if (renamed) for (String n : written(d, "out-reference"))
            Files.move(new File(d, "out-reference/" + n).toPath(), new File(d, "out-reference/" + n.replace("_0.5IQR_", "_halfIQR_")).toPath());
        return r;
    }

    static List<String> written(File d, String out) {
        List<String> l = new ArrayList<String>(Arrays.asList(new File(d, out).list()));
        java.util.Collections.sort(l);
        return l;
    }

    static int count(String text, String start) {
        int n = 0;
        for (String s : text.split("\n")) if (s.startsWith(start)) n++;
        return n;
    }

    static final String SAME = " were made with the same settings: ", NOT_COMPARED = "the settings of the null tasks could not be compared: ",
            AGAIN = "these old tables must be made again before they are averaged: from before pull request 93, tables of a criterion that R scores, made without -chunked by a build from the source, "
                    + "and tables of a run in which a score failed or was undefined, or an IQR failed; tables of a TF criterion from before pull request 115 made without a TF map; chunked ones from before pull request 147; "
                    + "tables of a TF criterion from before pull request 142 with a map of one TF or a map that lacks some of the genes, and from before pull request 151 with a map of two or more TFs";

    /* The directory is averaged, and the files are those of the reference jar. says: lines of
       standard output, each there once. */
    static Run averaged(final File d, final int files, final String... says) throws Exception {
        final Run r = average(jar, d, "out"), ref = averageAsBefore(d);
        System.out.println("RUN " + d.getName() + ": InterPolateNulls, " + r.ending() + ", files " + written(d, "out").size());
        System.out.println(portable("OBSERVED " + d.getName() + ": " + r.ending() + "; reason: " + r.reason()));
        check(d.getName(), "the tasks are averaged: status 0, nothing on standard error, " + files + " files, byte for byte those of the reference jar", () -> {
            if (!r.ok() || !ref.ok()) return r.ending() + ", reference " + ref.ending() + ", " + r.stderr;
            if (written(d, "out").size() != files || !written(d, "out").equals(written(d, "out-reference"))) return written(d, "out") + " against " + written(d, "out-reference");
            for (String f : written(d, "out")) if (!Arrays.equals(Files.readAllBytes(new File(d, "out/" + f).toPath()), Files.readAllBytes(new File(d, "out-reference/" + f).toPath()))) return f + " differs";
            return null;
        });
        check(d.getName(), "standard output says, once: " + String.join(" / ", says), () -> {
            for (String s : says) if (count(r.stdout, s) != 1) return count(r.stdout, s) + " lines that start with: " + s;
            boolean compared = !says[0].startsWith(NOT_COMPARED);
            if (compared && (r.stdout.contains(NOT_COMPARED) || r.stdout.contains(AGAIN))) return "it also says that nothing could be compared";
            int n = 0;
            for (String s : r.stdout.split("\n")) if (s.contains(SAME)) n++;
            return n == (compared ? says.length : 0) ? null : n + " lines with settings";
        });
        return r;
    }

    /* The directory is refused: status 2, one failure line, nothing written. things: what the
       failure line and standard output must say is wrong, all of it, in this order. */
    static void refused(final File d, final String... things) throws Exception {
        final Run r = average(jar, d, "out");
        System.out.println("RUN " + d.getName() + ": InterPolateNulls, " + r.ending() + ", files " + written(d, "out").size());
        System.out.println(portable("OBSERVED " + d.getName() + ": " + r.ending() + "; reason: " + r.reason()));
        check(d.getName(), "the tasks are refused: status 2, one failure line, nothing written, and what is wrong is: " + String.join(" / ", things), () -> {
            if (r.timedOut || r.exit != 2 || !written(d, "out").isEmpty()) return r.ending() + ", files " + written(d, "out");
            String want = things.length + (things.length == 1 ? " thing is" : " things are") + " wrong with the null tables in nulls/:";
            for (int a = 0; a < things.length; a++) want += " [" + (a + 1) + "] " + things[a];
            if (!want.equals(r.reason())) return "" + r.reason();
            for (int a = 0; a < things.length; a++) if (!r.stdout.contains("\nNOT COMPLETE " + (a + 1) + ": " + things[a] + "\n")) return "standard output does not list " + (a + 1);
            return r.stdout.contains("\nnothing is written\n") && !r.stdout.contains(SAME) && !r.stdout.contains(NOT_COMPARED) ? null : "standard output says more";
        });
    }

    /* a file of the test with another content or another name */
    static String copy(File from, String name, String find, String put) throws Exception {
        File to = new File(work, "inputs/" + name);
        to.getParentFile().mkdirs();
        String s = read(from);
        if (find != null && !s.contains(find)) throw new IllegalStateException(from + " does not hold " + find);
        write(to, find == null ? s : s.replaceFirst(java.util.regex.Pattern.quote(find), java.util.regex.Matcher.quoteReplacement(put)));
        return to.getPath();
    }

    static String[] with(String[] task, String... more) {
        String[] t = Arrays.copyOf(task, task.length + more.length);
        System.arraycopy(more, 0, t, task.length, more.length);
        return t;
    }

    static void averages() throws Exception {
        System.out.println("== 4. InterPolateNulls averages only tasks made alike (issue 149) ==");
        final String three = "MSER_feat_MAXTF";
        File f11 = new File(scripts, "issue11_score_validation/fixture"), featFile = new File(f11, "feat_main.txt"), tfFile = new File(f11, "tf_map.txt");
        File matrix = new File(fixtures, "expr_main.txt"), rdata = new File(fixtures, "expr_main.Rdata"), genes = new File(fixtures, "expr_main_geneids.txt");
        String[] one = {"new", "1", three}, second = {"new", "2", three}, third = {"new", "3", three};
        String settings = "table_form 1; samples_per_cell 4; gene_sizes 3,4,5,6; experiment_sizes 3,4,5,6; abs 0,0,0; frxnsign false; sha256_-source ";

        final File alike = tasks("alike", one, second, third);
        averaged(alike, 6, "the null tasks of MSER, MAXTF, FEAT" + SAME + settings + sha(new File(minerR)) + "; sha256_-intxt " + sha(matrix) + "; sha256_-inR " + sha(rdata)
                + "; sha256_-infeat " + sha(featFile) + "; sha256_-inTF " + sha(tfFile) + "; sha256_-genes " + sha(genes));
        final Run full = average(jar, alike, "out-full", "-prefix", "fx", "-tasks", "3");
        check("alike", "with -prefix and -tasks, as MAKflow gives them, the result is the same, and the settings are said once", () -> full.ok() && written(alike, "out-full").equals(written(alike, "out")) && full.stdout.split(SAME, -1).length == 2 ? null : full.ending() + ", " + full.stderr);

        //one setting differs, in one task of three
        final String all = "the null tasks of MSER, MAXTF, FEAT differ in ";
        refused(tasks("differ-samples", one, with(second, "-nsamp", "5"), third), all + "samples_per_cell: 4 for the seeds 1, 3 and 5 for seed 2");
        refused(tasks("differ-samples-three-values", one, with(second, "-nsamp", "5"), with(third, "-nsamp", "6")), all + "samples_per_cell: 4 for seed 1 and 5 for seed 2 and 6 for seed 3");
        refused(tasks("differ-abs", new String[]{"new", "1", "feat_MAXTF"}, new String[]{"new", "2", "feat_MAXTF", "-abs", "1,0,0"}), "the null tasks of MAXTF, FEAT differ in abs: 0,0,0 for seed 1 and 1,0,0 for seed 2");
        refused(tasks("differ-abs-MSER", one, with(second, "-abs", "T")), all + "abs: 0,0,0 for seed 1 and 1,1,1 for seed 2");
        refused(tasks("differ-frxnsign", one, second, with(third, "-frxnsign", "T")), all + "frxnsign: false for the seeds 1-2 and true for seed 3");
        //a vector criterion is sampled at the largest experiment size, which its table does not name
        refused(tasks("differ-experiment-sizes", new String[]{"new", "1", "feat_MAXTF"}, new String[]{"new", "2", "feat_MAXTF", "-emax", "7"}),
                "the null tasks of MAXTF, FEAT differ in experiment_sizes: 3,4,5,6 for seed 1 and 3,4,5,7 for seed 2");
        File sizes = tasks("differ-gene-sizes", new String[]{"new", "1", "MSER"}, new String[]{"new", "2", "MSER"}, new String[]{"new", "3", "MSER", "-gmin", "4", "-gmax", "7"});
        refused(sizes, "the null tasks of MSER differ in gene_sizes: 3,4,5,6 for the seeds 1-2 and 4,5,6,7 for seed 3",
                otherSizes(sizes, "median"), otherSizes(sizes, "halfIQR"));

        //another content, for each input file
        Map<String, String> changed = new LinkedHashMap<String, String>();
        changed.put("-source", copy(new File(minerR), "changed/Miner.R", null, null));
        write(new File(changed.get("-source")), read(new File(minerR)) + "\n#one more line\n");
        changed.put("-intxt", copy(matrix, "changed/expr.txt", "3.873", "3.874"));
        //the same data, saved without compression: the content of the file is what is compared
        File plain = new File(work, "inputs/changed/expr.Rdata");
        try (java.io.InputStream in = new java.util.zip.GZIPInputStream(Files.newInputStream(rdata.toPath()))) {
            Files.copy(in, plain.toPath());
        }
        changed.put("-inR", plain.getPath());
        changed.put("-infeat", copy(featFile, "changed/feat.txt", "1", "0"));
        changed.put("-inTF", copy(tfFile, "changed/tf.txt", "0.7", "0.6"));
        changed.put("-genes", copy(genes, "changed/genes.txt", null, null));
        write(new File(changed.get("-genes")), read(genes) + "\n");
        for (String option : INPUTS)
            refused(tasks("differ-content" + option, one, with(second, option, changed.get(option)), third),
                    all + "sha256_" + option + ": " + sha(new File(given(option, three))) + " for the seeds 1, 3 and " + sha(new File(changed.get(option))) + " for seed 2");
        //a file that a run must have, taken out of one report
        File lacks = tasks("no-digest-of-the-matrix", new String[]{"new", "1", "MSER"}, new String[]{"new", "2", "MSER"});
        changeReport(reportFile(lacks, "2", "MSER"), "sha256_-intxt\t" + sha(matrix) + "\n", "");
        refused(lacks, "the null tasks of MSER have no value for sha256_-intxt in the redraw report of seed 2");
        refused(tasks("differ-joined-label", new String[]{"new", "1", "MSER", "-inTF", tfFile.getPath()}, new String[]{"new", "2", "MSERMAXTF"}),
                "the null tasks of MSER differ in the label the criterion was given by: MSER for seed 1 and MSERMAXTF for seed 2");
        //no jar writes another form yet: the line of one report is changed
        File form = tasks("differ-form", one, second);
        changeReport(reportFile(form, "2", three), "table_form\t1\n", "table_form\t2\n");
        refused(form, OTHER_FORM + "2 for seed 2");
        refused(tasks("differ-two-settings", one, with(second, "-nsamp", "5", "-frxnsign", "T")), all + "samples_per_cell: 4 for seed 1 and 5 for seed 2", all + "frxnsign: false for seed 1 and true for seed 2");

        //what may differ
        averaged(tasks("chunked-with-unchunked", one, with(second, "-chunked", "T"), third), 6, "the null tasks of MSER, MAXTF, FEAT" + SAME + settings);
        averaged(tasks("other-criteria-besides", new String[]{"new", "1", "MSER_FEMR"}, new String[]{"new", "2", "CORR_MSER"}), 6, "the null tasks of MSER, FEMR, CORR" + SAME + settings);
        averaged(tasks("a-criterion-besides-that-needs-other-files", one, new String[]{"new", "2", "MSER", "-genes", null}, third), 6,
                "the null tasks of MSER" + SAME + settings + sha(new File(minerR)) + "; sha256_-intxt " + sha(matrix) + "; sha256_-inR " + sha(rdata) + "; sha256_-infeat " + sha(featFile)
                        + " (given to 2 of 3 tasks: the seeds 1, 3); sha256_-inTF " + sha(tfFile) + " (given to 2 of 3 tasks: the seeds 1, 3); sha256_-genes " + sha(genes) + " (given to 2 of 3 tasks: the seeds 1, 3)",
                "the null tasks of MAXTF, FEAT" + SAME + settings);
        //two maps are compared, also for a criterion that does not use them
        refused(tasks("differ-two-maps-besides", new String[]{"new", "1", "MSER", "-inTF", tfFile.getPath()}, new String[]{"new", "2", "MSER"}, new String[]{"new", "3", "MSER", "-inTF", changed.get("-inTF")}),
                "the null tasks of MSER differ in sha256_-inTF: " + sha(tfFile) + " for seed 1 and " + sha(new File(changed.get("-inTF"))) + " for seed 3");
        //each criterion's table finds its report, whatever the case of its label
        averaged(tasks("every-criterion-at-once", new String[]{"new", "1", EVERY}, new String[]{"new", "2", EVERY}), 42,
                "the null tasks of MSER, MSE, MSEC, MADR, KENDALLR, KENDALLC, BINARYR, BINARYC, FEMR, FEMC, MEAN, MEDCMEAN, MEDRMEAN, MAXTF, FEAT, CORR, CORC, EUCR, EUCC, SPEARMANR, SPEARMANC" + SAME + settings);
        String[] renamed = {"-source", copy(new File(minerR), "renamed/methods.R", null, null), "-intxt", copy(matrix, "renamed/a.txt", null, null), "-inR", new File(work, "inputs/renamed/b.Rdata").getPath(),
                "-infeat", copy(featFile, "renamed/c.txt", null, null), "-inTF", copy(tfFile, "renamed/d.txt", null, null), "-genes", copy(genes, "renamed/e.txt", null, null)};
        Files.copy(rdata.toPath(), new File(renamed[5]).toPath(), StandardCopyOption.REPLACE_EXISTING);
        averaged(tasks("same-content-under-other-names", one, with(second, renamed), third), 6, "the null tasks of MSER, MAXTF, FEAT" + SAME + settings);
        //Two criteria that are not averaged together may have other settings. The two runs of
        //seed 1 each have a report, and each criterion is compared by the report that names it.
        averaged(tasks("two-criteria-each-with-its-settings", new String[]{"new", "1", "MSER"}, new String[]{"new", "2", "MSER"}, new String[]{"new", "1", "FEMR", "-nsamp", "5"}, new String[]{"new", "2", "FEMR", "-nsamp", "5"}), 4,
                "the null tasks of MSER" + SAME + settings, "the null tasks of FEMR" + SAME + settings.replace("cell 4", "cell 5"));

        //a table that the report of its seed does not name
        File stray = tasks("table-of-another-run", new String[]{"new", "1", "MSER_FEMR"}, new String[]{"new", "2", "MSER_FEMR"});
        changeReport(reportFile(stray, "2", "MSER_FEMR"), "criteria\tMSER,FEMR\n", "criteria\tMSER\n");
        refused(stray, "there are tables of FEMR for seed 2, and no redraw report of that seed names the criterion");

        //reports from before
        String mixed = "some redraw reports say how their task was made and some do not: ", tail = ". Null tasks from before MakeNull recorded its settings cannot be averaged with later ones";
        //since issue 40 the tables of the two jars are of two kinds as well, which is said first
        File mix = tasks("mix-with-an-old-report", one, new String[]{"old", "2", three}, third);
        refused(mix, twoKinds(mix), mixed + "2 do, of the seeds 1, 3, and 1 does not, of seed 2" + tail);
        File oneSeed = tasks("one-seed-with-an-old-and-a-new-report", new String[]{"old", "1", "FEMR"}, new String[]{"new", "1", "MSER"}, new String[]{"old", "2", "FEMR"}, new String[]{"new", "2", "MSER"});
        refused(oneSeed, twoKinds(oneSeed),
                mixed + "2 do, of the seeds 1-2, and 2 do not, of the seeds 1-2" + tail);
        averaged(tasks("old-reports-only", new String[]{"old", "1", three}, new String[]{"old", "2", three}), 6, NOT_COMPARED + "their redraw reports are from before MakeNull recorded them", AGAIN);
        for (String what : new String[]{"no-reports-directory", "empty-reports-directory"}) {
            File none = tasks(what, one, second);
            for (File f : new File(none, "nulls_out").listFiles()) f.delete();
            if (what.startsWith("no-")) new File(none, "nulls_out").delete();
            averaged(none, 6, NOT_COMPARED + "there is no redraw report", AGAIN);
        }
        //the length and the characters of a value from a report
        File odd = tasks("a-long-value-with-a-semicolon", new String[]{"new", "1", "MSER"}, new String[]{"new", "2", "MSER"});
        StringBuilder longValue = new StringBuilder("0;0;");
        while (longValue.length() < 1000) longValue.append("x");
        changeReport(reportFile(odd, "2", "MSER"), "\nabs\t0,0,0\n", "\nabs\t" + longValue + "\n");
        final Run oddRun = average(jar, odd, "out");
        check("a-long-value-with-a-semicolon", "the value is shown cut after 200 characters, and the failure line keeps its nine fields", () ->
                oddRun.exit == 2 && oddRun.reason() != null && oddRun.reason().endsWith("differ in abs: 0,0,0 for seed 1 and 0,0," + longValue.substring(4, 200) + "... for seed 2") ? null : oddRun.ending() + ", " + oddRun.reason());
    }

    static final String OTHER_FORM = "this program averages tables of the form 1 only, and the redraw reports have another table_form: ";

    /* A copy of a directory of tasks in which the reports of the seeds, each a run of crits, are changed. */
    static File edited(String name, File from, String crits, String[] seeds, String find, String put) throws Exception {
        File d = new File(work, name);
        for (String sub : new String[]{"nulls", "nulls_out"}) {
            if (!new File(d, sub).mkdirs()) throw new IllegalStateException("cannot make " + d);
            File[] files = new File(from, sub).listFiles();
            if (files != null) for (File f : files) if (f.isFile()) Files.copy(f.toPath(), new File(d, sub + "/" + f.getName()).toPath());
        }
        for (String s : seeds) changeReport(reportFile(d, s, crits), find, put);
        return d;
    }

    /* What a report must have (issue 156): the form this program knows, every compared setting and
       the digests of the files that the criterion needs. No real run lacks them, so real reports
       are changed. */
    static void required() throws Exception {
        System.out.println("== 5. Reports of another form, and reports without a line (issue 156) ==");
        File f11 = new File(scripts, "issue11_score_validation/fixture");
        String tf = new File(f11, "tf_map.txt").getPath(), feat = new File(f11, "feat_main.txt").getPath();
        String genes = new File(fixtures, "expr_main_geneids.txt").getPath();
        final String[] both = {"1", "2"}, two = {"2"};
        File base = tasks("two-tasks-of-MSER", new String[]{"new", "1", "MSER"}, new String[]{"new", "2", "MSER"});
        averaged(base, 2, "the null tasks of MSER" + SAME);
        refused(edited("form-2-in-every-report", base, "MSER", both, "table_form\t1\n", "table_form\t2\n"), OTHER_FORM + "2 for the seeds 1-2");
        refused(edited("form-empty-in-every-report", base, "MSER", both, "table_form\t1\n", "table_form\t\n"), OTHER_FORM + "no value for the seeds 1-2");
        refused(edited("form-without-a-tab-in-every-report", base, "MSER", both, "table_form\t1\n", "table_form\n"), OTHER_FORM + "no value for the seeds 1-2");
        File mixedForms = edited("form-2-and-form-empty", base, "MSER", new String[]{"1"}, "table_form\t1\n", "table_form\t2\n");
        changeReport(reportFile(mixedForms, "2", "MSER"), "table_form\t1\n", "table_form\t\n");
        refused(mixedForms, OTHER_FORM + "2 for seed 1 and no value for seed 2");
        //every line that a run of MSER must have, missing from every report, and one of them from one report and without its value
        Map<String, String> lines = new LinkedHashMap<String, String>();
        lines.put("samples_per_cell", "4");
        lines.put("criteria", "MSER");
        lines.put("gene_sizes", "3,4,5,6");
        lines.put("experiment_sizes", "3,4,5,6");
        lines.put("abs", "0,0,0");
        lines.put("frxnsign", "false");
        for (String o : new String[]{"-source", "-intxt", "-inR"}) lines.put("sha256_" + o, sha(new File(given(o, "MSER"))));
        String no = "the null tasks of MSER have no value for ", every = " in the redraw reports of the seeds 1-2", inOne = " in the redraw report of seed 2";
        for (Map.Entry<String, String> l : lines.entrySet())
            refused(edited("no-report-has-" + l.getKey(), base, "MSER", both, "\n" + l.getKey() + "\t" + l.getValue() + "\n", "\n"), no + l.getKey() + every);
        for (String l : new String[]{"abs", "criteria", "sha256_-inR"}) {
            refused(edited("one-report-lacks-" + l, base, "MSER", two, "\n" + l + "\t" + lines.get(l) + "\n", "\n"), no + l + inOne);
            refused(edited("one-report-has-no-value-for-" + l, base, "MSER", two, "\n" + l + "\t" + lines.get(l) + "\n", "\n" + l + "\t\n"), no + l + inOne);
        }
        //what the criterion needs beside: the TF map and the gene labels, or the feature matrix
        for (String[] c : new String[][]{{"MAXTF", "MAXTF", "-inTF", tf}, {"MAXTF", "MAXTF", "-genes", genes}, {"MSERMAXTF", "MSER", "-inTF", tf}, {"MSERMAXTF", "MSER", "-genes", genes}, {"feat", "FEAT", "-infeat", feat}}) {
            File made = new File(work, "two-tasks-of-" + c[0]);
            if (!made.exists()) {
                made = tasks("two-tasks-of-" + c[0], new String[]{"new", "1", c[0]}, new String[]{"new", "2", c[0]});
                averaged(made, 2, "the null tasks of " + c[1] + SAME);
            }
            //MSERMAXTF writes its report under the name of its tables
            String crits = c[0].equals("feat") ? "feat" : c[1], line = "sha256_" + c[2] + "\t" + sha(new File(c[3])) + "\n", lacks = "the null tasks of " + c[1] + " have no value for sha256_" + c[2];
            refused(edited(c[0] + "-no-report-has-the-digest-of" + c[2], made, crits, both, line, ""), lacks + every);
            refused(edited(c[0] + "-one-report-lacks-the-digest-of" + c[2], made, crits, two, line, ""), lacks + inOne);
        }
        //a file that MSER does not use may be given to one task only; its digest must then have a value
        String given = "; sha256_-inTF " + sha(new File(tf)) + " (given to 1 of 2 tasks: seed 1)";
        File map = tasks("a-map-given-to-one-task-of-MSER", new String[]{"new", "1", "MSER", "-inTF", tf}, new String[]{"new", "2", "MSER"});
        final Run mapRun = averaged(map, 2, "the null tasks of MSER" + SAME);
        check(map.getName(), "the shared settings say that one task had the map:" + given.substring(1), () -> mapRun.stdout.contains(given) ? null : mapRun.stdout);
        refused(edited("a-map-without-its-digest", map, "MSER", new String[]{"1"}, "sha256_-inTF\t" + sha(new File(tf)) + "\n", "sha256_-inTF\t\n"), "the null tasks of MSER have no value for sha256_-inTF in the redraw report of seed 1");
        //one seed with two reports for the criterion, of which one has the digest
        File twice = tasks("a-map-given-to-one-of-two-runs-of-a-seed", new String[]{"new", "1", "MSER", "-inTF", tf}, new String[]{"new", "1", "MSER_FEMR"});
        final Run twiceRun = averaged(twice, 4, "the null tasks of MSER" + SAME, "the null tasks of FEMR" + SAME);
        check(twice.getName(), "the shared settings of MSER say that one of the two tasks had the map, although both have the seed 1", () -> twiceRun.stdout.contains(given) ? null : twiceRun.stdout);
    }

    /* The name of a report is shortened when it would be longer than 255 bytes: the criteria become
       a digest, and a long prefix is cut. Its settings are still found and compared. */
    static void shortened() throws Exception {
        System.out.println("== 6. A shortened report name (issue 157) ==");
        StringBuilder prefix = new StringBuilder("fx");
        while (prefix.length() < 210) prefix.append("p");
        final String crits = "MSER_FEMR_CORR_EUCR_MEAN_KENDALLR_SPEARMANR";
        for (final String second : new String[]{"4", "5"}) {
            final File d = new File(work, "shortened-name-" + (second.equals("4") ? "alike" : "differ"));
            if (!new File(d, "nulls").mkdirs()) throw new IllegalStateException("cannot make " + d);
            String failed = "";
            for (String n : new String[]{"1", "2"}) {
                Run r = task(jar, d.getName() + " task " + n, d, new File(d, "nulls/" + prefix + "_" + n).getPath(), n, crits, null, "-nsamp", n.equals("2") ? second : "4");
                if (r.timedOut || r.exit != 0) failed += "task " + n + ": " + r.ending() + ", " + r.stderr + " ";
            }
            final String ended = failed, start = prefix.toString();
            check(d.getName(), "the two tasks end with status 0, and the names of their reports have a digest in place of the criteria and less than the whole prefix", () -> {
                String[] names = new File(d, "nulls_out").list();
                if (ended.length() > 0 || names == null || names.length != 2) return ended + Arrays.toString(names);
                for (String s : names) if (!s.matches("fxp+_abs000_redraws_7criteria-[0-9a-f]{16}_[12]\\.txt") || s.startsWith(start + "_")) return s;
                return null;
            });
            final Run r = average(jar, d, "out", "-prefix", start, "-tasks", "2"), ref = averageAsBefore(d, "-prefix", start, "-tasks", "2");
            System.out.println(portable("OBSERVED " + d.getName() + ": " + r.ending() + "; reason: " + r.reason()));
            if (second.equals("4"))
                check(d.getName(), "the tasks are averaged: 14 files, those of the reference jar, and the shared settings are said once", () -> {
                    if (!r.ok() || !ref.ok() || written(d, "out").size() != 14 || !written(d, "out").equals(written(d, "out-reference"))) return r.ending() + ", " + ref.ending() + ", " + written(d, "out") + ", " + r.stderr;
                    for (String f : written(d, "out")) if (!Arrays.equals(Files.readAllBytes(new File(d, "out/" + f).toPath()), Files.readAllBytes(new File(d, "out-reference/" + f).toPath()))) return f + " differs";
                    return r.stdout.split(SAME, -1).length == 2 ? null : r.stdout;
                });
            else
                check(d.getName(), "the tasks are refused: status 2, nothing written, and the samples for a cell are what differs", () ->
                        r.exit == 2 && written(d, "out").isEmpty() && ("" + r.reason()).startsWith("1 thing is wrong ") && r.reason().endsWith(" differ in samples_per_cell: 4 for seed 1 and 5 for seed 2") ? null : r.ending() + ", " + r.reason());
        }
    }

    /* what is said of a directory with scale tables named 0.5IQR and others named halfIQR */
    static String twoKinds(File d) {
        List<String> full = new ArrayList<String>(), half = new ArrayList<String>();
        String[] names = new File(d, "nulls").list();
        Arrays.sort(names);
        for (String n : names) if (n.contains("_0.5IQR_")) full.add(n);
        else if (n.contains("_halfIQR_")) half.add(n);
        return "there are scale tables of two kinds, which are never averaged together: those named 0.5IQR, which hold the full interquartile range: " + full
                + " and those named halfIQR, which hold half of it: " + half;
    }

    static String otherSizes(File d, String kind) {
        String first = null;
        for (String n : new File(d, "nulls").list()) if (first == null && n.matches("fx_[12]_.*_MSER_.*_[12]\\.txt") && n.contains("_median_")) first = n;
        return "the table fx_3_abs000_expr_MSER_" + kind + "_3.txt has other sizes than most tables of MSER, such as " + first;
    }

    // ------------------------------------------------------------------ 7. MAKflow

    static Run makflow(File flow, String ws, int start, int stop) throws Exception {
        File p = new File(flow, "parameters-" + ws + "-" + start + ".txt");
        write(p, "R = " + minerR + "\nstart = " + start + "\nstop = " + stop + "\ndata = expr_main.txt\ncrit = MSER_FEMR\nlocalpath = " + flow.getPath() + "/\nworkspace = " + ws
                + "\nabs = 0,0,0\nimin = 3\nimax = 6\njmin = 3\njmax = 6\nnsamp = 4\nmaxnulljobs = 3\n");
        return child("makflow " + ws, new File(flow, ws), Arrays.asList(javaBin, "DataMining.MAKflow", "-parameters", p.getPath()), flowEnv(), new File(flow, ws + "-" + start + ".out"), new File(flow, ws + "-" + start + ".err"));
    }

    /* The directory of a stand-in for R, for runs that are not about the smoothing: since issue 24 level 5 stops
       when the smoothing fails or leaves out a table. It reads the script of level 5, goes to the directory of its
       setwd line and copies each averaged table there to the name of its smoothed table. */
    static String standInForR() {
        File r = new File(work, "stand-in-for-R/R");
        try {
            if (!r.isFile()) {
                r.getParentFile().mkdirs();
                write(r, "#!/bin/bash\ncd \"$(sed -n 's/^setwd(\"\\(.*\\)\")$/\\1/p')\" && for f in *raw.txt; do cp \"$f\" \"${f%raw.txt}full.txt\" || exit 1; done\n");
                if (!r.setExecutable(true)) throw new IllegalStateException("not executable: " + r);
            }
        } catch (Exception e) {
            throw new IllegalStateException(e);
        }
        return r.getParent();
    }

    static Map<String, String> flowEnv() {
        Map<String, String> env = new TreeMap<String, String>();
        env.put("CLASSPATH", jar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath());
        //a stand-in for R: level 5, where it starts, runs no smoothing
        env.put("PATH", new File(javaBin).getParent() + ":" + standInForR() + ":/usr/bin:/bin");
        env.put("JAVA_TOOL_OPTIONS", "-Djava.library.path=" + jriDir + (nativeFlag ? " --enable-native-access=ALL-UNNAMED" : ""));
        return env;
    }

    static void flow() throws Exception {
        System.out.println("== 7. A refusal in MAKflow, level 4 ==");
        for (final String ws : new String[]{"tasks-alike", "one-task-with-5-samples"}) {
            final File flow = new File(work, "makflow"), w = new File(flow, ws);
            if (!new File(w, "level1.1").mkdirs()) throw new IllegalStateException("cannot make " + w);
            for (String n : new String[]{"expr_main.Rdata", "expr_main_geneids.txt", "expr_main_expids.txt"}) Files.copy(new File(fixtures, n).toPath(), new File(w, "level1.1/" + n).toPath());
            Files.copy(new File(fixtures, "expr_main.txt").toPath(), new File(w, "expr_main.txt").toPath());
            Run two = makflow(flow, ws, 2, 2);
            File file = new File(w, "level2.0/expr_main_make_nulls.tasks");
            if (!file.isFile()) throw new IllegalStateException("MAKflow wrote no task file: " + two.ending());
            String[] lines = read(file).split("\n");
            if (ws.startsWith("one")) {
                //the third task, made again by hand with another number of samples
                if (!lines[2].contains(" -nsamp 4 ")) throw new IllegalStateException("the task has no -nsamp 4: " + lines[2]);
                lines[2] = lines[2].replace(" -nsamp 4 ", " -nsamp 5 ");
                write(file, String.join("\n", lines) + "\n");
            }
            Run made = child("the tasks of " + ws, w, Arrays.asList("bash", file.getPath()), flowEnv(), new File(flow, ws + "-tasks.out"), new File(flow, ws + "-tasks.err"));
            final Run four = makflow(flow, ws, 4, 5);
            final File said = new File(w, "level4.1/InterPolateNulls.out");
            int raw = 0;
            for (String n : new File(w, "level4.1").list()) if (n.endsWith("_raw.txt")) raw++;
            final int averages = raw;
            System.out.println("RUN makflow " + ws + ": the three tasks " + made.ending() + ", MAKflow from level 4 " + four.ending() + ", averaged tables " + averages);
            if (ws.startsWith("one"))
                check("makflow " + ws, "MAKflow ends with status 1 at level 4 and names the file with the output of InterPolateNulls, which has the failure line with the setting and the seeds; no table is written and level 5 does not start", () ->
                        four.exit == 1 && four.stdout.contains("ERROR: InterPolateNulls ended with status 2 ") && !four.stdout.contains("LEVEL 5") && averages == 0
                                && read(said).contains("; reason=1 thing is wrong with the null tables in level2.1/files_of_interest/: [1] the null tasks of MSER, FEMR differ in samples_per_cell: 4 for the seeds 1-2 and 5 for seed 3; ") ? null : four.ending() + ", averaged tables " + averages);
            else
                check("makflow " + ws, "level 4 is completed, with the four averaged tables, and the output of InterPolateNulls says the settings once", () ->
                        four.exit == 0 && four.stdout.contains("LEVEL 4 COMPLETED") && averages == 4 && count(read(said), "the null tasks of MSER, FEMR" + SAME) == 1 ? null : four.ending() + ", averaged tables " + averages);
        }
    }
}
