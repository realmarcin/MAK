// Date: 2026-12-30
// Issue: realmarcin/MAK #136, #140 and #141.
// Purpose: Child-process tests of DataMining.InterPolateNulls and of levels 4 and 5 of
//          DataMining.MAKflow: no averaged table is lost, left over or misread on its way to the
//          smoothing. The null tasks are three real MakeNull runs of the reference jar (a build
//          of master) with MSER, whose table is over both sizes, and feat and MAXTF, whose
//          tables are vectors. Each case is a copy of their directory with one thing changed. The
//          averages must be those of the reference jar, byte for byte.
// Inputs:  system properties issue140.jar, referenceJar, shippedJar, jriDir, work, fixtures,
//          fixture11, minerR and rHome, as issue140_run_tests.sh sets them; R_LIBS and R_HOME.
// Outputs: one directory per case under issue140.work; one PASS or FAIL line per check, and
//          OBSERVED lines that say what the jar under test does. Exit status 0 when every check
//          passes, 1 when one fails, 2 when the tests could not be run.
// Usage:   see issue140_run_tests.sh
import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.concurrent.TimeUnit;

public class Issue140AveragedTables {

    static final int TIMEOUT_SECONDS = 120, KILL_SECONDS = 20;
    /* the prefix of the null tasks, built the way MAKflow builds it: it ends in an underscore */
    static final String PREFIX = "fx_nulls_abs000_g3_6_e3_6_n4_";
    static final String TABLES = "files_of_interest", REPORTS = "files_of_interest_out";
    static final String[] KINDS = {"median", "0.5IQR"};
    static final String[] FULL = {"-prefix", PREFIX, "-tasks", "3"};

    static int pass = 0, fail = 0;
    static File work, fixtures, fixture11;
    static String jar, referenceJar, shippedJar, jriDir, minerR, rHome, javaBin;

    interface Test {
        /* null when the check holds, otherwise what was found */
        String run() throws Exception;
    }

    interface Change {
        String of(String text);
    }

    /* What one child process left behind. */
    static final class Run {
        int exit;
        boolean timedOut;
        String stdout = "", stderr = "";

        /* the lines of standard error, without what the JVM itself says */
        String[] errLines() {
            List<String> l = new ArrayList<String>();
            for (String s : stderr.split("\n")) if (s.trim().length() > 0 && !s.startsWith("Picked up JAVA_TOOL_OPTIONS") && !s.startsWith("WARNING: ")) l.add(s);
            return l.toArray(new String[0]);
        }

        String ending() {
            return timedOut ? "stopped by the test" : "exit " + exit;
        }
    }

    public static void main(String[] args) {
        try {
            jar = need("jar");
            referenceJar = need("referenceJar");
            shippedJar = need("shippedJar");
            jriDir = need("jriDir");
            minerR = need("minerR");
            rHome = need("rHome");
            work = new File(need("work"));
            fixtures = new File(need("fixtures"));
            fixture11 = new File(need("fixture11"));
            javaBin = new File(System.getProperty("java.home"), "bin/java").getPath();
            if (!work.mkdirs()) throw new IllegalStateException("cannot create " + work);
            makeTasks();
            everyCell();
            System.out.println("ISSUE140 AVERAGED TABLES SUMMARY pass=" + pass + " fail=" + fail);
            System.exit(fail == 0 ? 0 : 1);
        } catch (Throwable e) {
            System.out.println("ISSUE140 AVERAGED TABLES ERROR " + e);
            e.printStackTrace(System.out);
            System.exit(2);
        }
    }

    // ------------------------------------------------------------------ helpers

    static String need(String property) {
        String v = System.getProperty("issue140." + property);
        if (v == null || v.length() == 0) throw new IllegalStateException("system property issue140." + property + " is not set");
        return v;
    }

    static String read(File f) throws Exception {
        return new String(Files.readAllBytes(f.toPath()), StandardCharsets.UTF_8);
    }

    static void write(File f, String s) throws Exception {
        Files.write(f.toPath(), s.getBytes(StandardCharsets.UTF_8));
    }

    static File dir(File f) {
        if (!f.isDirectory() && !f.mkdirs()) throw new IllegalStateException("cannot create " + f);
        return f;
    }

    /* A text with the directories of this test run written as words. */
    static String portable(String s) {
        return s.replace(work.getPath(), "WORK").replace(fixtures.getPath(), "FIXTURES").replace(fixture11.getPath(), "FIXTURE11").replace('\t', ' ');
    }

    static void check(String label, String what, Test t) {
        String found;
        try {
            found = t.run();
        } catch (Throwable e) {
            found = "the check failed: " + e;
        }
        if (found == null) pass++;
        else fail++;
        System.out.println(portable((found == null ? "PASS " : "FAIL ") + label + ": " + what + (found == null ? "" : " [" + (found.length() > 600 ? found.substring(0, 600) + "..." : found).replace('\n', ' ') + "]")));
    }

    static void copyTree(File from, File to) throws Exception {
        dir(to);
        for (File f : from.listFiles()) {
            if (f.isDirectory()) copyTree(f, new File(to, f.getName()));
            else Files.copy(f.toPath(), new File(to, f.getName()).toPath());
        }
    }

    /* Every file under a directory: its path there, then its bytes as text. */
    static Map<String, String> tree(File d) throws Exception {
        Map<String, String> all = new TreeMap<String, String>();
        tree(d, "", all);
        return all;
    }

    static void tree(File d, String at, Map<String, String> into) throws Exception {
        File[] l = d.listFiles();
        for (int i = 0; l != null && i < l.length; i++) {
            if (l[i].isDirectory()) {
                into.put(at + l[i].getName() + "/", "a directory");
                tree(l[i], at + l[i].getName() + "/", into);
            } else into.put(at + l[i].getName(), new String(Files.readAllBytes(l[i].toPath()), StandardCharsets.ISO_8859_1));
        }
    }

    /* Starts a process with a time limit and reads its two streams from files. */
    static Run child(File dir, List<String> cmd, Map<String, String> env, File log) throws Exception {
        Run r = new Run();
        ProcessBuilder pb = new ProcessBuilder(cmd);
        pb.directory(dir);
        pb.environment().remove("CLASSPATH");
        pb.environment().remove("JAVA_TOOL_OPTIONS");
        if (env != null) pb.environment().putAll(env);
        File out = new File(log.getPath() + ".out"), err = new File(log.getPath() + ".err");
        pb.redirectInput(new File("/dev/null"));
        pb.redirectOutput(out);
        pb.redirectError(err);
        Process p = pb.start();
        if (p.waitFor(TIMEOUT_SECONDS, TimeUnit.SECONDS)) {
            r.exit = p.exitValue();
        } else {
            for (ProcessHandle h : p.descendants().toArray(ProcessHandle[]::new)) h.destroyForcibly();
            p.destroyForcibly();
            if (!p.waitFor(KILL_SECONDS, TimeUnit.SECONDS)) throw new IllegalStateException("a process was killed and is still there after " + KILL_SECONDS + " s");
            r.timedOut = true;
            r.exit = -1;
        }
        r.stdout = read(out);
        r.stderr = read(err);
        return r;
    }

    /* One null task, with the arguments MAKflow writes into its task file. */
    static Run makeNull(String theJar, File d, int seed, String crits, String... more) throws Exception {
        List<String> cmd = new ArrayList<String>(Arrays.asList(javaBin, "--enable-native-access=ALL-UNNAMED", "-Djava.library.path=" + jriDir, "-Xmx1G",
                "-cp", theJar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath(), "DataMining.MakeNull",
                "-source", minerR, "-intxt", new File(fixtures, "expr_main.txt").getPath(), "-inR", new File(fixtures, "expr_main.Rdata").getPath(),
                "-out", new File(d, TABLES).getPath() + "/" + PREFIX + "_" + seed, "-gmin", "3", "-gmax", "6", "-emin", "3", "-emax", "6", "-nsamp", "4",
                "-genes", new File(fixtures, "expr_main_geneids.txt").getPath(), "-seed", "" + seed, "-crits", crits, "-frxnsign", "F", "-abs", "0,0,0", "-debug", "n"));
        if (crits.contains("MAXTF")) cmd.addAll(Arrays.asList("-inTF", new File(fixture11, "tf_map.txt").getPath()));
        if (crits.toLowerCase().contains("feat")) cmd.addAll(Arrays.asList("-infeat", new File(fixture11, "feat_main.txt").getPath()));
        cmd.addAll(Arrays.asList(more));
        return child(dir(d), cmd, null, new File(d, "task-" + seed + "-" + crits));
    }

    /* Three null tasks, seeds 1 to 3. */
    static File tasks(String theJar, String name, String crits, String... more) throws Exception {
        File d = new File(work, name);
        for (int seed = 1; seed <= 3; seed++) {
            Run r = makeNull(theJar, d, seed, crits, more);
            if (r.timedOut || r.exit != 0) throw new IllegalStateException("null task " + seed + " of " + name + ": " + r.ending() + ", " + Arrays.asList(r.errLines()));
        }
        System.out.println("RUN " + name + ": three null tasks, -crits " + crits + " " + Arrays.asList(more) + ", exit 0");
        return d;
    }

    /* A case: a copy of the tables and the reports of made tasks. */
    static File caseOf(String name, File from) throws Exception {
        File d = dir(new File(work, name));
        for (String sub : new String[]{TABLES, REPORTS})
            if (new File(from, sub).isDirectory()) copyTree(new File(from, sub), new File(d, sub));
        return d;
    }

    static String table(String crit, String kind, int seed) {
        return PREFIX + "_" + seed + (crit.equals("MSER") || crit.equals("FEMR") ? "_abs000" : "") + "_expr_" + crit + "_" + kind + "_" + seed + ".txt";
    }

    /* InterPolateNulls in the directory of a case, with relative paths as MAKflow gives them. */
    static Run ipn(String theJar, File d, String out, String... more) throws Exception {
        List<String> cmd = new ArrayList<String>(Arrays.asList(javaBin, "-cp", theJar, "DataMining.InterPolateNulls", TABLES + "/", out));
        cmd.addAll(Arrays.asList(more));
        return child(d, cmd, null, new File(d, "ipn-" + new File(theJar).getName() + "-" + out.replace('/', '-').replace(PREFIX, "P")));
    }

    static void observed(String label, Run r, File out) throws Exception {
        System.out.println(portable("OBSERVED " + label + ": " + r.ending() + "; in the output directory " + (out.isDirectory() ? "" + tree(out).size() + " files" : "nothing, it is not there")
                + "; lines that say writing " + count(r.stdout, "writing ") + "; standard error: " + (r.errLines().length == 0 ? "nothing" : r.errLines()[0].replaceAll("^.*; reason=|; call=.*$", "").replace(PREFIX, "PREFIX"))));
    }

    static int count(String text, String start) {
        int n = 0;
        for (String s : text.split("\n")) if (s.startsWith(start)) n++;
        return n;
    }

    /* null, or why the run does not end with the status and one failure line whose reason holds the parts */
    static String failure(Run r, int status, String... parts) {
        if (r.timedOut || r.exit != status) return r.ending();
        String[] l = r.errLines();
        if (l.length != 1) return l.length + " lines on standard error" + (l.length > 0 ? ": " + l[0] : "");
        if (!l[0].startsWith("MAK FAILED exit=" + status + "; ") || l[0].split("; ").length != 9) return l[0];
        for (String s : parts) if (!l[0].contains(s)) return "no '" + s + "' in " + l[0];
        return null;
    }

    /* null, or how two maps of files differ */
    static String same(Map<String, String> got, Map<String, String> want) {
        if (!got.keySet().equals(want.keySet())) {
            TreeSet<String> missing = new TreeSet<String>(want.keySet()), more = new TreeSet<String>(got.keySet());
            missing.removeAll(got.keySet());
            more.removeAll(want.keySet());
            return "missing " + missing + ", too many " + more;
        }
        for (String n : want.keySet()) if (!want.get(n).equals(got.get(n))) return n + " differs";
        return want.isEmpty() ? "there is nothing to compare" : null;
    }

    /* The averages that the reference jar makes of a case. */
    static Map<String, String> reference(File d) throws Exception {
        File out = dir(new File(d, "reference"));
        Run r = ipn(referenceJar, d, "reference/" + PREFIX);
        if (r.timedOut || r.exit != 0) throw new IllegalStateException("the reference jar on " + d.getName() + ": " + r.ending() + ", " + Arrays.asList(r.errLines()));
        return tree(out);
    }

    // ------------------------------------------------------------------ the null tasks

    /* made by the reference jar, unchunked and chunked */
    static File made, madeChunked;

    static void makeTasks() throws Exception {
        System.out.println("== 0. The null tasks ==");
        made = tasks(referenceJar, "tasks", "MSER_feat_MAXTF");
        madeChunked = tasks(referenceJar, "tasks-chunked", "MSER_feat_MAXTF", "-chunked", "y");
    }

    // ------------------------------------------------------------------ 1. every cell is seen (#136)

    /* One table of task 2 changed; both forms of the command refuse the directory and write nothing. */
    static void refused(String name, String crit, Change change, String... parts) throws Exception {
        File d = caseOf(name, made);
        String table = table(crit, "median", 2);
        File f = new File(d, TABLES + "/" + table);
        String before = read(f), after = change.of(before);
        if (before.equals(after)) throw new IllegalStateException(name + " changes nothing");
        write(f, after);
        for (boolean full : new boolean[]{false, true}) {
            String form = full ? "full" : "two";
            File out = dir(new File(d, "out-" + form));
            Run r = full ? ipn(jar, d, "out-full/" + PREFIX, FULL) : ipn(jar, d, "out-two/" + PREFIX);
            String label = "cells " + name + " (" + form + ")";
            observed(label, r, out);
            String[] all = new String[parts.length + 1];
            all[0] = "1 thing is wrong with the null tables in " + TABLES + "/: [1] the table " + table + " ";
            System.arraycopy(parts, 0, all, 1, parts.length);
            check(label, "status 2 and one failure line that names the file and says: " + Arrays.asList(parts), () -> failure(r, 2, all));
            check(label, "nothing is written", () -> tree(out).isEmpty() ? null : "" + tree(out).keySet());
        }
    }

    /* the lines of a table with one of them changed, counted from 1 */
    static Change line(int n, Change c) {
        return t -> {
            String[] l = t.split("\n", -1);
            l[n - 1] = c.of(l[n - 1]);
            return String.join("\n", l);
        };
    }

    static void everyCell() throws Exception {
        System.out.println("== 1. Every cell of a table is seen (issue 136) ==");
        String both = "where every row of a table over both sizes has the same number", vector = "where the row of values of a vector has one cell less than its row of sizes";
        Change cut = s -> s.substring(0, s.lastIndexOf('\t'));
        refused("two-more-cells", "MSER", line(2, s -> s + "\tNaN\t0.5"), "has 7 cells in row 2 and 5 in row 1, " + both);
        refused("more-cells-all-empty", "MSER", line(3, s -> s + "\t\t"), "has 7 cells in row 3 and 5 in row 1, " + both);
        refused("one-empty-cell-more", "MSER", line(5, s -> s + "\t"), "has 6 cells in row 5 and 5 in row 1, " + both);
        refused("a-short-row", "MSER", line(4, cut), "has 4 cells in row 4 and 5 in row 1, " + both);
        refused("a-short-first-row", "MSER", line(1, cut), "has 5 cells in row 2 and 4 in row 1, " + both);
        refused("an-empty-line-between", "MSER", line(3, s -> s + "\n"), "has an empty line, row 4 of 6");
        refused("an-empty-line-at-the-end", "MSER", t -> t + "\n", "has an empty line, row 6 of 6");
        refused("an-empty-line-first", "MSER", t -> "\n" + t, "has an empty line, row 1 of 6");
        refused("a-comment-line-first", "MSER", t -> "# joined by hand\n" + t, "has 5 cells in row 2 and 1 in row 1, " + both);
        refused("a-comment-line-as-wide", "MSER", t -> "#\ta\tb\tc\td\n" + t, "does not begin with an empty cell");
        refused("sizes-moved-by-one", "MSER", line(1, s -> s.substring(1) + "\t7"), "does not begin with an empty cell");
        refused("cut-in-the-last-number", "MSER", t -> t.substring(0, t.length() - 4), "does not end with the end of a line");

        refused("vector-two-more-cells", "feat", line(2, s -> s + "\tNaN\t0.5"), "has 6 cells in row 2 and 5 in row 1, " + vector);
        refused("vector-more-cells-all-empty", "feat", line(2, s -> s + "\t\t"), "has 6 cells in row 2 and 5 in row 1, " + vector);
        refused("vector-one-value-more", "MAXTF", line(2, s -> s + "\t0.5"), "has 5 cells in row 2 and 5 in row 1, " + vector);
        refused("vector-one-value-NaN-more", "MAXTF", line(2, s -> s + "\tNaN"), "has 5 cells in row 2 and 5 in row 1, " + vector);
        refused("vector-a-value-less", "feat", line(2, cut), "has 3 cells in row 2 and 5 in row 1, " + vector);
        refused("vector-a-size-more", "feat", line(1, s -> s + "\t7"), "has 4 cells in row 2 and 6 in row 1, " + vector);
        refused("vector-sizes-without-the-empty-cell", "feat", line(1, s -> s.substring(1)), "has 4 cells in row 2 and 4 in row 1, " + vector);
        refused("vector-sizes-moved-by-one", "feat", line(1, s -> s.substring(1) + "\t7"), "does not begin with an empty cell");
        refused("vector-an-empty-line-between", "feat", line(1, s -> s + "\n"), "has an empty line, row 2 of 3");
        refused("vector-an-empty-line-at-the-end", "MAXTF", t -> t + "\n", "has an empty line, row 3 of 3");
        refused("vector-cut-in-the-last-number", "MAXTF", t -> t.substring(0, t.length() - 4), "does not end with the end of a line");

        //complete tables of the three jars, on both paths. The shipped jar writes a chunked vector
        //in another form, which master refuses, and does not always finish it: MSER alone there.
        complete("complete-reference", made, true);
        complete("complete-reference-chunked", madeChunked, true);
        complete("complete-shipped", tasks(shippedJar, "tasks-shipped", "MSER_feat_MAXTF"), false);
        complete("complete-shipped-chunked", tasks(shippedJar, "tasks-shipped-chunked", "MSER", "-chunked", "y"), false);
        complete("complete-under-test", tasks(jar, "tasks-under-test", "MSER_feat_MAXTF"), false);
        complete("complete-under-test-chunked", tasks(jar, "tasks-under-test-chunked", "MSER", "-chunked", "y"), false);
    }

    /* A complete directory: the files of the reference jar. The shipped jar writes no reports, so
       only the tasks of the reference jar are also averaged with their number. */
    static void complete(String name, File from, boolean reports) throws Exception {
        File d = caseOf(name, from);
        Map<String, String> want = reference(d);
        for (boolean full : reports ? new boolean[]{false, true} : new boolean[]{false}) {
            String form = full ? "full" : "two";
            File out = dir(new File(d, "out-" + form));
            Run r = full ? ipn(jar, d, "out-full/" + PREFIX, FULL) : ipn(jar, d, "out-two/" + PREFIX);
            observed(name + " (" + form + ")", r, out);
            check(name + " (" + form + ")", "status 0, nothing on standard error, and the " + want.size() + " averages of the reference jar, byte for byte", () ->
                    r.exit != 0 || r.errLines().length > 0 ? r.ending() + ", " + Arrays.asList(r.errLines()) : same(tree(out), want));
        }
    }
}
