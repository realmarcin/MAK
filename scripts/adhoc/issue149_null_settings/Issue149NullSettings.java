/*
 * Date: 2026-12-29
 * Issue: realmarcin/MAK #153 (the limit of redraws of MakeNull grows with the number of
 *        samples), #148 (one rule for the value of a sample) and #149 (null tasks record
 *        their settings, and InterPolateNulls averages only tasks made alike).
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
       values file and the ranking files. The report is not compared here. */
    static void asReference(final Run r, String crits, String... more) throws Exception {
        final Run ref = makeNull(referenceJar, r.label + "-reference", crits, more);
        check(r.label, "the tables, the values file and the ranking file are, byte for byte, those of the reference jar", () -> {
            if (!ref.ok() || !r.ok()) return "the reference run: " + ref.ending() + "; this run: " + r.ending();
            if (ref.outputs().isEmpty() || !ref.outputs().equals(r.outputs())) return r.outputs() + " against " + ref.outputs();
            for (String f : ref.outputs()) if (!Arrays.equals(Files.readAllBytes(new File(ref.dir, f).toPath()), Files.readAllBytes(new File(r.dir, f).toPath()))) return f + " differs";
            return null;
        });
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
                        System.out.println("OBSERVED " + name + ": the run finishes");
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
    }

    // ------------------------------------------------------------------ 2. one rule for the value of a sample

    static String said(Run probe, String start) {
        for (String s : probe.stdout.split("\n")) if (s.startsWith("ISSUE149 " + start + " ")) return s.substring("ISSUE149 ".length() + start.length() + 1);
        return null;
    }

    /* A run with the R methods file that puts values into more slots of the raw criteria. */
    static Run twoSlots(String theJar, String name, String slots, String crits, String... more) throws Exception {
        File d = new File(work, name);
        if (!new File(d, "tables").mkdirs()) throw new IllegalStateException("cannot make " + d);
        Map<String, String> env = new TreeMap<String, String>();
        env.put("ISSUE149_MINER_R", minerR);
        env.put("ISSUE149_SLOTS", slots);
        String[] all = Arrays.copyOf(more, more.length + 2);
        all[more.length] = "-source";
        all[more.length + 1] = new File(scripts, "issue149_null_settings/fixture/two_slots.R").getPath();
        Run r = task(theJar, name, d, new File(d, "tables/null").getPath(), "1234", crits, env, all);
        System.out.println(portable("RUN " + name + ": MakeNull with values in slot " + slots + " too, " + crits + (more.length > 0 ? ", " + String.join(" ", more) : "") + ", " + r.ending()));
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
            for (String kind : new String[]{"median", "0.5IQR"}) if (!read(tableOf(a, crit, kind)).equals(read(tableOf(b, crit, kind)))) return kind + ": " + read(tableOf(a, crit, kind)) + " against " + read(tableOf(b, crit, kind));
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
        check("rule", "for every label that -crits passes whole and that gets a table, the mean entry from the label is that of the miners", () -> labels != null && labels.endsWith(" other []") && !labels.startsWith("0 ") ? null : "" + labels);

        //The same through whole runs: a value in the TF slot beside the mean, and a value in the
        //MSE slot beside the TF score of a label that joins a Binary criterion and MAXTF.
        final Run first = twoSlots(jar, "two-slots-MEAN-first", "10", "MEAN"), later = twoSlots(jar, "two-slots-MEAN-later", "10", "FEMR_MEAN");
        final Run chunkedFirst = twoSlots(jar, "two-slots-MEAN-first-chunked", "10", "MEAN", "-chunked", "T");
        sameTables(first, later, "MEAN", "the median and the 0.5IQR table of MEAN as the first criterion are, byte for byte, those of MEAN as the second, which has the same blocks");
        sameTables(chunkedFirst, first, "MEAN", "the median and the 0.5IQR table of the chunked run are, byte for byte, those of the unchunked run");
        check(first.label, "the ranking file of the unchunked run is, byte for byte, that of the chunked run", () -> ranking(first, "MEAN").equals(ranking(chunkedFirst, "MEAN")) ? null : ranking(first, "MEAN") + " against " + ranking(chunkedFirst, "MEAN"));
        final Run laterChunked = twoSlots(jar, "two-slots-MEAN-later-chunked", "10", "FEMR_MEAN", "-chunked", "T"), laterPlain = makeNull(jar, "one-slot-MEAN-later-chunked", "FEMR_MEAN", "-chunked", "T");
        sameTables(laterChunked, laterPlain, "MEAN", "chunked and second, the TF slot does not enter MEAN: its two tables are those of the run with the real methods file");
        final Run plain = makeNull(jar, "one-slot-MEAN-first", "MEAN");
        sameTables(first, plain, "MEAN", "unchunked and first, the TF slot does not enter MEAN: its two tables are those of the run with the real methods file");
        final Run binary = twoSlots(jar, "two-slots-BinaryRMAXTF", "2", "BinaryRMAXTF"), binaryChunked = twoSlots(jar, "two-slots-BinaryRMAXTF-chunked", "2", "BinaryRMAXTF", "-chunked", "T");
        sameTables(binaryChunked, binary, "BinaryR", "the median and the 0.5IQR table of the joined label are, byte for byte, those of the unchunked run");

        //nothing that finishes today changes: the criteria whose mask or weighting is now another
        for (String crits : new String[]{"MEAN", "MEDRMEAN", "MEDCMEAN", "BinaryR", "BinaryRMAXTF", "MEAN_MEDRMEAN_MEDCMEAN_MSER_FEMR", "MAXTF_MEAN"}) {
            for (String chunked : new String[]{"F", "T"}) {
                Run r = makeNull(jar, "as-master-" + crits + (chunked.equals("T") ? "-chunked" : ""), crits, "-chunked", chunked);
                asReference(r, crits, "-chunked", chunked);
            }
        }
        for (String crits : new String[]{"MSER", "feat", "KENDALLR_CORR_EUCR_SPEARMANR", "MSERMAXTF", "MEDRMEANMAXTF"}) asReference(makeNull(jar, "as-master-" + crits, crits), crits);
    }
}
