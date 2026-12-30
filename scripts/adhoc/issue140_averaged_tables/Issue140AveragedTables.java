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
    static final String PREFIX = "expr_main_nulls_abs000_g3_6_e3_6_n4_";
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
            unwritten();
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
    /* the criteria of a run that MAKflow accepts, which has no label for MSER, feat and MAXTF together */
    static File madeFlow;

    static void makeTasks() throws Exception {
        System.out.println("== 0. The null tasks ==");
        made = tasks(referenceJar, "tasks", "MSER_feat_MAXTF");
        madeChunked = tasks(referenceJar, "tasks-chunked", "MSER_feat_MAXTF", "-chunked", "y");
        madeFlow = tasks(referenceJar, "tasks-flow", "MSER_FEMR_FEAT");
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

    // ------------------------------------------------------------------ 2. a table is written, or the run says it was not (#140)

    static String raw(String crit, String kind) {
        return PREFIX + crit + "_" + kind + "_raw.txt";
    }

    static final String[] ORDER = {raw("MSER", "median"), raw("MSER", "0.5IQR"), raw("MAXTF", "median"), raw("MAXTF", "0.5IQR"), raw("FEAT", "median"), raw("FEAT", "0.5IQR")};

    /* The temporary name of an averaged table: 32 hexadecimal digits of the digest of its name, and .part. */
    static String tempName(String name) throws Exception {
        byte[] digest = java.security.MessageDigest.getInstance("SHA-256").digest(name.getBytes(StandardCharsets.UTF_8));
        String s = "";
        for (int i = 0; i < 16; i++) s += String.format("%02x", digest[i] & 0xff);
        return s + ".part";
    }

    /* An output directory with the six tables of an earlier run, which have other bytes than those of this one. */
    static File earlier(File d, String out) throws Exception {
        File o = dir(new File(d, out));
        for (String n : ORDER) write(new File(o, n), "\t3\nan earlier run\t" + n + "\n");
        return o;
    }

    /* The run ends with status 3 and one line that names the file; the output directory is as it was. */
    static void leftAlone(String name, File d, String out, String table, String part) throws Exception {
        File o = new File(d, out);
        Map<String, String> before = tree(o);
        Run r = ipn(jar, d, out + "/" + PREFIX, FULL);
        observed("write " + name, r, o);
        check("write " + name, "status 3 and one failure line, which names " + table + " and says: " + part, () ->
                failure(r, 3, "stage=averaged tables; ", "reason=could not write the averaged table " + out + "/" + table + ": ", part, "No averaged table of this run is in place"));
        check("write " + name, "the output directory is as it was: no new file, no temporary file, the tables of an earlier run unchanged", () ->
                before.equals(tree(o)) ? null : before.keySet() + " became " + tree(o).keySet());
        check("write " + name, "no line of standard output says writing", () -> count(r.stdout, "writing ") == 0 ? null : count(r.stdout, "writing ") + " lines");
    }

    static void unwritten() throws Exception {
        System.out.println("== 2. An averaged table is written, or the run says it was not (issue 140) ==");
        File d = caseOf("write", made);
        final Map<String, String> want = reference(d);
        leftAlone("missing-directory", d, "not-there", ORDER[0], "NoSuchFileException");
        write(new File(d, "a-file"), "text\n");
        leftAlone("a-file-in-place-of-the-directory", d, "a-file", ORDER[0], "a-file/");
        final File closed = earlier(d, "closed");
        if (!closed.setWritable(false, false) || Files.isWritable(closed.toPath())) throw new IllegalStateException("a directory that cannot be written cannot be made; the tests must not run as root");
        try {
            leftAlone("directory-that-cannot-be-written", d, "closed", ORDER[0], "AccessDeniedException");
        } finally {
            closed.setWritable(true, true);
        }
        for (int i : new int[]{0, 5}) {
            File o = earlier(d, "blocked-" + i);
            Files.delete(new File(o, ORDER[i]).toPath());
            write(new File(dir(new File(o, ORDER[i])), "kept.txt"), "kept\n");
            leftAlone("directory-at-the-name-of-table-" + (i + 1), d, "blocked-" + i, ORDER[i], "it is a directory");
        }
        //the temporary file of the third table cannot be written: those of the first two are removed
        final String temp = tempName(ORDER[2]);
        File o = earlier(d, "blocked-temporary");
        write(new File(dir(new File(o, temp)), "kept.txt"), "kept\n");
        leftAlone("directory-at-a-temporary-name", d, "blocked-temporary", ORDER[2], temp + ": a directory is in the way of the temporary file");
        check("write temporary-name", "the smoothing would not take a temporary file, whatever the prefix holds", () -> temp.matches("[0-9a-f]{32}\\.part") ? null : temp);

        //a rename that fails after others: the third target is a file that the system does not let go
        final File locked = earlier(d, "locked");
        final File third = new File(locked, ORDER[2]);
        final Map<String, String> before = tree(locked);
        if (child(d, Arrays.asList("/usr/bin/chflags", "uchg", third.getPath()), null, new File(d, "chflags-on")).exit != 0) throw new IllegalStateException("chflags uchg failed; this case needs macOS or a BSD");
        final Run r;
        try {
            r = ipn(jar, d, "locked/" + PREFIX, FULL);
        } finally {
            child(d, Arrays.asList("/usr/bin/chflags", "nouchg", third.getPath()), null, new File(d, "chflags-off"));
        }
        observed("write a-rename-fails", r, locked);
        check("write a-rename-fails", "status 3 and one failure line, which names the third table and the two that are already in place", () ->
                failure(r, 3, "stage=averaged tables; ", "reason=could not write the averaged table locked/" + ORDER[2] + ": ", "rename ", ". Already in place: locked/" + ORDER[0] + ", locked/" + ORDER[1] + "; "));
        check("write a-rename-fails", "the first two tables are those of this run, the other four those of the earlier one, and no temporary file is left", () -> {
            Map<String, String> mixed = new TreeMap<String, String>(before);
            for (int i = 0; i < 2; i++) mixed.put(ORDER[i], want.get(ORDER[i]));
            return same(tree(locked), mixed);
        });
        check("write a-rename-fails", "standard output says writing for the two tables that have their names and for no other", () ->
                writing(r).equals(Arrays.asList("locked/" + ORDER[0], "locked/" + ORDER[1])) ? null : "" + writing(r));

        //a complete run over the tables of an earlier one
        final File over = earlier(d, "over");
        final Run ok = ipn(jar, d, "over/" + PREFIX, FULL);
        observed("write over-an-earlier-run", ok, over);
        check("write over-an-earlier-run", "status 0, and the directory holds the averages of the reference jar, byte for byte, and nothing else", () -> ok.exit != 0 ? ok.ending() : same(tree(over), want));
        check("write over-an-earlier-run", "standard output says writing for the six tables, in the order of before", () -> {
            List<String> l = new ArrayList<String>();
            for (String n : ORDER) l.add("over/" + n);
            return writing(ok).equals(l) ? null : "" + writing(ok);
        });

        //MAKflow says for status 3 that the tables could not be written
        for (final boolean toFile : new boolean[]{true, false}) {
            String name = "flow-cannot-write" + (toFile ? "" : "-stdout-off");
            final File w = workspace(name, madeFlow);
            final File four = dir(new File(w, "level4.1"));
            write(new File(four, "InterPolateNulls.out"), "");
            four.setWritable(false, false);
            final Run m;
            try {
                m = mak(name, 4, 5, "MSER_FEMR_feat", toFile, false);
            } finally {
                four.setWritable(true, true);
            }
            observedFlow(name, m, w);
            check(name, "MAKflow ends with status 1 at level 4, and its ERROR line says that the averaged tables could not be written, where, and in which file the reason is; it does not ask to check the null tasks", () -> {
                String l = errorLine(m);
                String log = w.getPath() + "/" + (toFile ? "level4.1/InterPolateNulls.out" : "level4.0/runInterpolate.sh.out");
                if (m.exit != 1 || m.stdout.contains("LEVEL 4 COMPLETED") || m.stdout.contains("\nLEVEL 5\n")) return flowLines(m);
                if (!l.startsWith("ERROR: InterPolateNulls ended with status 3 and the averaged tables could not be written to " + w.getPath() + "/level4.1/. Its output, with the line that says why, is in " + log)) return l;
                if (l.contains("MakeNull")) return l;
                return count(read(new File(log)), "MAK FAILED exit=3; ") == 1 ? null : "no such failure line in " + log;
            });
        }
    }

    /* the files that standard output says were written */
    static List<String> writing(Run r) {
        List<String> l = new ArrayList<String>();
        for (String s : r.stdout.split("\n")) if (s.startsWith("writing ")) l.add(s.substring(8));
        return l;
    }

    // ------------------------------------------------------------------ MAKflow

    /* A workspace as levels 1 to 3 leave it: the data, the tables and the reports of the null tasks. */
    static File workspace(String name, File from) throws Exception {
        File w = dir(new File(work, name));
        File one = dir(new File(w, "level1.1"));
        for (String n : new String[]{"expr_main.Rdata", "expr_main_geneids.txt", "expr_main_expids.txt"}) Files.copy(new File(fixtures, n).toPath(), new File(one, n).toPath());
        Files.copy(new File(fixtures, "expr_main.txt").toPath(), new File(w, "expr_main.txt").toPath());
        for (String sub : new String[]{TABLES, REPORTS}) copyTree(new File(from, sub), new File(w, "level2.1/" + sub));
        return w;
    }

    static int flowRuns = 0;

    /* One run of MAKflow in a workspace, which is its working directory. The java of level 4 is
       found on PATH and takes its classes from CLASSPATH, as on a cluster. Without smoothing
       there is no R on PATH: level 5, where it starts, writes its script and smooths nothing. */
    static Run mak(String workspace, int start, int stop, String crit, boolean stdoutToFile, boolean smoothing) throws Exception {
        String params = "R = " + minerR + "\nstart = " + start + "\nstop = " + stop + "\ndata = expr_main.txt\ncrit = " + crit + "\n"
                + (crit.toLowerCase().contains("feat") ? "feat = " + new File(fixture11, "feat_main.txt").getPath() + "\n" : "")
                + (crit.contains("MAXTF") ? "TF = " + new File(fixture11, "tf_map.txt").getPath() + "\n" : "")
                + "localpath = " + work.getPath() + "/\nworkspace = " + workspace + "\nabs = 0,0,0\nimin = 3\nimax = 6\njmin = 3\njmax = 6\nnsamp = 4\nmaxnulljobs = 3\n";
        flowRuns++;
        File log = new File(work, "makflow-" + flowRuns + "-" + workspace + "-" + start + "-" + stop);
        write(new File(log.getPath() + ".parameters"), params);
        List<String> cmd = new ArrayList<String>(Arrays.asList(javaBin, "DataMining.MAKflow", "-parameters", log.getPath() + ".parameters"));
        if (!stdoutToFile) cmd.addAll(Arrays.asList("-stdout", "n"));
        Map<String, String> env = new TreeMap<String, String>();
        env.put("CLASSPATH", jar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath());
        env.put("PATH", new File(javaBin).getParent() + ":" + (smoothing ? rHome + "/bin:" : "") + "/usr/bin:/bin");
        return child(new File(work, workspace), cmd, env, log);
    }

    /* the lines of MAKflow that say where it is */
    static String flowLines(Run r) {
        String s = r.ending();
        for (String l : r.stdout.split("\n")) if (l.startsWith("LEVEL ")) s += ", " + l.replaceAll(": [0-9.E-]+ s", "");
        return s + (errorLine(r).length() == 0 ? "" : ", " + errorLine(r));
    }

    /* the ERROR line, apart from the one about the account of the cluster, which every run here has */
    static String errorLine(Run r) {
        String s = "";
        for (String l : r.stdout.split("\n")) if (l.startsWith("ERROR: ") && !l.contains("account and/or partition")) s += (s.length() == 0 ? "" : " AND ") + l;
        return s;
    }

    static void observedFlow(String label, Run r, File w) throws Exception {
        System.out.println(portable("OBSERVED " + label + ": " + flowLines(r) + "; files in level4.1 " + tree(new File(w, "level4.1")).size() + (r.errLines().length == 0 ? "" : "; standard error: " + r.errLines()[0])).replace(PREFIX, "PREFIX"));
    }
}
