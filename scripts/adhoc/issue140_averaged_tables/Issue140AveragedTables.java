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
            criteriaOfTheRun();
            labels();
            levels();
            smoothing();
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
            if (Files.isSymbolicLink(l[i].toPath())) into.put(at + l[i].getName(), "a link to " + Files.readSymbolicLink(l[i].toPath()));
            else if (l[i].isDirectory()) {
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
        if (crits.toUpperCase().contains("MAXTF")) cmd.addAll(Arrays.asList("-inTF", new File(fixture11, "tf_map.txt").getPath()));
        if (crits.toLowerCase().contains("feat")) cmd.addAll(Arrays.asList("-infeat", new File(fixture11, "feat_main.txt").getPath()));
        cmd.addAll(Arrays.asList(more));
        return child(dir(d), cmd, null, new File(d, "task-" + seed + "-" + crits.substring(0, Math.min(crits.length(), 200))));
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

    /* The averages that the reference jar makes of a case. It knows a scale table only by its name of
       before issue 40, 0.5IQR. So it gets tables named halfIQR, which only the jar under test writes, as a
       copy under that name, and its averages get the name halfIQR again. No value is changed. */
    static Map<String, String> reference(File d) throws Exception {
        boolean now = false;
        for (String n : new File(d, TABLES).list()) now |= n.contains("_halfIQR_");
        File from = now ? new File(d, "as-before") : d;
        if (now) for (String sub : new String[]{TABLES, REPORTS})
            if (new File(d, sub).isDirectory()) for (File f : new File(d, sub).listFiles())
                Files.copy(f.toPath(), new File(dir(new File(from, sub)), f.getName().replace("_halfIQR_", "_0.5IQR_")).toPath());
        File out = dir(new File(from, "reference"));
        Run r = ipn(referenceJar, from, "reference/" + PREFIX);
        if (r.timedOut || r.exit != 0) throw new IllegalStateException("the reference jar on " + d.getName() + ": " + r.ending() + ", " + Arrays.asList(r.errLines()));
        if (!now) return tree(out);
        Map<String, String> averages = new TreeMap<String, String>();
        for (Map.Entry<String, String> e : tree(out).entrySet()) averages.put(e.getKey().replace("_0.5IQR_", "_halfIQR_"), e.getValue());
        return averages;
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
            String name = "flow-cannot-write" + (toFile ? "-log-there" : "-stdout-off");
            final File w = workspace(name, madeFlow);
            final File four = dir(new File(w, "level4.1"));
            //with a log of an earlier run that can be written, InterPolateNulls is started and finds out itself
            if (toFile) write(new File(four, "InterPolateNulls.out"), "");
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

        //the log of InterPolateNulls cannot be opened: in a directory that cannot be written, and an earlier log that cannot be written (#160)
        for (final boolean there : new boolean[]{false, true}) {
            String name = there ? "flow-cannot-write-the-log" : "flow-cannot-write";
            final File w = workspace(name, madeFlow);
            final File four = dir(new File(w, "level4.1")), log = new File(four, "InterPolateNulls.out");
            if (there) write(log, "an earlier log\n");
            final File held = there ? log : four;
            held.setWritable(false, false);
            final Run m;
            try {
                m = mak(name, 4, 5, "MSER_FEMR_feat", true, false);
            } finally {
                held.setWritable(true, true);
            }
            observedFlow(name, m, w);
            check(name, "MAKflow ends with status 1 at level 4, before InterPolateNulls is started; its ERROR line says that the averaged tables could not be written, where, which log could not be opened and why, and does not ask to check the null tasks", () -> {
                String l = errorLine(m);
                if (m.exit != 1 || m.stdout.contains("LEVEL 4 COMPLETED") || m.stdout.contains("\nLEVEL 5\n") || m.errLines().length > 0) return flowLines(m) + ", " + Arrays.asList(m.errLines());
                if (!l.startsWith("ERROR: InterPolateNulls was not started and the averaged tables could not be written to " + w.getPath() + "/level4.1/. Its log " + log.getPath() + " cannot be opened for writing: ")
                        || !l.contains("(Permission denied)") || l.contains("MakeNull")) return l;
                return new File(w, "level4.0/runInterpolate.sh").exists() ? "the script was written" : null;
            });
            check(name, there ? "level4.1 holds the earlier log as it was, and nothing else" : "level4.1 is empty", () -> {
                Map<String, String> l = tree(four);
                return !there ? (l.isEmpty() ? null : "" + l.keySet()) : l.size() != 1 ? "" + l.keySet() : read(log).equals("an earlier log\n") ? null : "the log was changed";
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

    static int flowRuns = 0;

    /* One run of MAKflow in a workspace, which is its working directory. The java of level 4 is
       found on PATH and takes its classes from CLASSPATH, as on a cluster. Without smoothing
       a stand-in for R is on PATH: level 5, where it starts, writes its script and fits nothing. */
    static Run mak(String workspace, int start, int stop, String crit, boolean stdoutToFile, boolean smoothing) throws Exception {
        return mak(jar, workspace, start, stop, crit, stdoutToFile, smoothing);
    }

    static Run mak(String theJar, String workspace, int start, int stop, String crit, boolean stdoutToFile, boolean smoothing) throws Exception {
        String params = "R = " + minerR + "\nstart = " + start + "\nstop = " + stop + "\ndata = expr_main.txt\ncrit = " + crit + "\n"
                + (crit.toLowerCase().contains("feat") ? "feat = " + new File(fixture11, "feat_main.txt").getPath() + "\n" : "")
                + (crit.contains("MAXTF") ? "TF = " + new File(fixture11, "tf_map.txt").getPath() + "\n" : "")
                + "localpath = " + work.getPath() + "/\nworkspace = " + workspace + "\nabs = 0,0,0\nimin = 3\nimax = 6\njmin = 3\njmax = 6\nnsamp = 4\nmaxnulljobs = 3\n"
                + "log = y\n"; //the default of the two jars differs (issue 219)
        flowRuns++;
        File log = new File(work, "makflow-" + flowRuns + "-" + workspace + "-" + start + "-" + stop);
        write(new File(log.getPath() + ".parameters"), params);
        List<String> cmd = new ArrayList<String>(Arrays.asList(javaBin, "DataMining.MAKflow", "-parameters", log.getPath() + ".parameters"));
        if (!stdoutToFile) cmd.addAll(Arrays.asList("-stdout", "n"));
        Map<String, String> env = new TreeMap<String, String>();
        env.put("CLASSPATH", theJar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath());
        env.put("PATH", new File(javaBin).getParent() + ":" + (smoothing ? rHome + "/bin" : standInForR()) + ":/usr/bin:/bin");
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

    // ------------------------------------------------------------------ 3. the criteria of the run (#141)

    static Map<String, String> only(Map<String, String> files, String... crits) {
        Map<String, String> l = new TreeMap<String, String>();
        for (String n : files.keySet()) for (String c : crits) if (n.equals(raw(c, "median")) || n.equals(raw(c, "0.5IQR"))) l.put(n, files.get(n));
        return l;
    }

    static int asks = 0;

    /* InterPolateNulls with -crits, and with the prefix and the number of the tasks unless they are not wanted */
    static Run ask(File d, String crits, boolean tasks, String... more) throws Exception {
        String out = "out-" + ++asks;
        dir(new File(d, out));
        List<String> args = new ArrayList<String>();
        if (tasks) args.addAll(Arrays.asList(FULL));
        args.addAll(Arrays.asList("-crits", crits));
        args.addAll(Arrays.asList(more));
        Run r = ipn(jar, d, out + "/" + PREFIX, args.toArray(new String[0]));
        observed("crits " + d.getName() + " -crits " + crits, r, new File(d, out));
        return r;
    }

    static Map<String, String> left(File d) throws Exception {
        return tree(new File(d, "out-" + asks));
    }

    static void averages(File d, String crits, boolean tasks, Map<String, String> want) throws Exception {
        final Run r = ask(d, crits, tasks);
        final Map<String, String> got = left(d);
        check("crits " + d.getName() + " -crits " + crits, "status 0, and exactly the averages " + want.keySet().toString().replace(PREFIX, "") + " of the reference jar, byte for byte", () ->
                r.exit != 0 ? r.ending() + ", " + Arrays.asList(r.errLines()) : same(got, want));
    }

    static void notAveraged(File d, String crits, String stage, String... parts) throws Exception {
        final Run r = ask(d, crits, true);
        final Map<String, String> got = left(d);
        final String[] all = Arrays.copyOf(parts, parts.length + 1);
        all[parts.length] = "stage=" + stage + "; ";
        check("crits " + d.getName() + " -crits " + crits, "status 2, one failure line, nothing written, and the reason: " + Arrays.asList(parts), () -> {
            String f = failure(r, 2, all);
            return f != null ? f : got.isEmpty() ? null : "" + got.keySet();
        });
    }

    static void criteriaOfTheRun() throws Exception {
        System.out.println("== 3. InterPolateNulls -crits: the criteria of the run (issue 141) ==");
        final File d = caseOf("asked", made);
        final Map<String, String> want = reference(d);
        averages(d, "MSER", true, only(want, "MSER"));
        final Run one = ask(d, "MSER", true);
        check("crits passed-by", "standard output lists the 12 tables of the two other criteria as passed by, each with its criterion, and says writing for two", () -> {
            int n = 0;
            for (String c : new String[]{"feat", "MAXTF"}) for (String k : KINDS) for (int s = 1; s <= 3; s++)
                if (one.stdout.contains("passed by: " + table(c, k, s) + " (a table of " + c.toUpperCase() + ", which -crits does not ask for)\n")) n++;
            return n == 12 && writing(one).size() == 2 ? null : n + " such lines, writing " + writing(one);
        });
        averages(d, "FEAT", true, only(want, "FEAT"));
        averages(d, "maxtf,mser", true, only(want, "MSER", "MAXTF"));
        averages(d, "MSER_feat_MAXTF", true, want);
        averages(d, "MSER_FEMRnonull", true, only(want, "MSER"));
        averages(d, "MSER", false, only(want, "MSER"));

        //what is not asked for is not read and not compared
        final File broken = caseOf("asked-others-broken", made);
        write(new File(broken, TABLES + "/" + table("feat", "median", 2)), "no table\n");
        Files.delete(new File(broken, TABLES + "/" + table("MAXTF", "0.5IQR", 3)).toPath());
        averages(broken, "MSER", true, only(want, "MSER"));
        notAveraged(broken, "MSER_feat", "null tables", table("feat", "median", 2));

        //every task still needs a report that says outcome ok
        final File failed = caseOf("asked-a-task-failed", made);
        for (File f : new File(failed, REPORTS).listFiles()) if (f.getName().endsWith("_2.txt")) write(f, read(f).replaceFirst("outcome\tok", "outcome\tfailed"));
        notAveraged(failed, "MSER", "null tables", "the redraw report of seed 2 does not say outcome ok");
        final File bare = caseOf("asked-a-report-missing", made);
        for (File f : new File(bare, REPORTS).listFiles()) if (f.getName().endsWith("_3.txt")) Files.delete(f.toPath());
        notAveraged(bare, "MSER", "null tables", "there is no redraw report for task 3 of 3");

        notAveraged(d, "MSER_FEMR", "null tables", "[1] there is no table of FEMR, which -crits asks for");
        notAveraged(d, "FEMR", "null tables", "1 thing is wrong", "[1] there is no table of FEMR, which -crits asks for");
        notAveraged(d, "MSER_XYZ", "arguments", "the option -crits MSER_XYZ: the criterion label XYZ is not known");
        notAveraged(d, "MSER__FEMR", "arguments", "an empty criterion label");
        notAveraged(d, "", "arguments", "an empty criterion label");
        notAveraged(d, "MSERnonull", "arguments", "the option -crits names no criterion that has a null table: MSERnonull");
        final Run twice = ask(d, "MSER", true, "-crits", "FEAT");
        check("crits twice", "status 2: the option -crits is given twice", () -> failure(twice, 2, "the option -crits is given twice"));
        final Run bareOption = ipn(jar, d, "none/", "-crits");
        check("crits without-a-value", "status 2: the option -crits has no value", () -> failure(bareOption, 2, "the option -crits has no value"));

        //the table of MSERMAXTF is named MSER
        final File joined = tasks(referenceJar, "tasks-joined", "MSERMAXTF");
        final Map<String, String> wantJoined = reference(joined);
        averages(joined, "MSERMAXTF", true, wantJoined);
        notAveraged(joined, "MSER", "null tables", "1 thing is wrong", "the null tasks of MSER were given the criterion as MSERMAXTF for the seeds 1-3, and -crits asks for MSER");
        notAveraged(d, "MSERMAXTF", "null tables", "the null tasks of MSER were given the criterion as MSER for the seeds 1-3, and -crits asks for MSERMAXTF");

        //without the number of tasks: a task of another criterion alone is not missed among those asked for
        final File more = caseOf("asked-another-task", made);
        Run four = makeNull(referenceJar, more, 4, "FEMR");
        if (four.exit != 0) throw new IllegalStateException("null task 4: " + four.ending());
        averages(more, "MSER", false, only(want, "MSER"));
    }

    // ------------------------------------------------------------------ 4. which tables a criterion gets

    static void labels() throws Exception {
        System.out.println("== 4. The averaged tables of every label that MAKflow accepts, against real files ==");
        //one task with every criterion that can be scored here; LARS needs a package that is not installed, and there is no interaction data
        String[] real = {"MSER", "MADR", "KENDALLR", "FEMR", "MSE", "MSEC", "MEAN", "MEDRMEAN", "MEDCMEAN", "FEMC", "CORR", "CORC", "KENDALLC", "EUCR", "EUCC", "FEAT", "KENDALL", "FEM", "COR", "EUC",
                "MAXTF", "BINARY", "BINARYR", "BINARYC", "SPEARMANC", "SPEARMANR", "SPEARMAN"};
        String[] copied = {"LARS", "LARSRE", "LARSCE", "INTER"};
        final File d = dir(new File(work, "every-label"));
        Run r = makeNull(referenceJar, d, 1, String.join("_", real));
        if (r.exit != 0) throw new IllegalStateException("the null task with every criterion: " + r.ending() + ", " + Arrays.asList(r.errLines()));
        for (String c : copied) for (String k : KINDS) {
            boolean vector = c.equals("INTER");
            String from = PREFIX + "_1" + (vector ? "" : "_abs000") + "_expr_" + (vector ? "FEAT" : "MSER") + "_" + k + "_1.txt";
            Files.copy(new File(d, TABLES + "/" + from).toPath(), new File(d, TABLES + "/" + from.replace(vector ? "_FEAT_" : "_MSER_", "_" + c + "_")).toPath());
        }
        for (File f : new File(d, REPORTS).listFiles()) Files.delete(f.toPath());
        final Map<String, String> files = reference(d);
        final Run probe = child(d, Arrays.asList(javaBin, "-cp", need("classes") + File.pathSeparator + jar, "Issue140LabelProbe", PREFIX, "0.5IQR"), null, new File(d, "probe"));
        final Map<String, String> said = new TreeMap<String, String>();
        final TreeSet<String> every = new TreeSet<String>();
        for (String l : probe.stdout.split("\n")) {
            if (l.startsWith("LABEL\t")) every.add(l.split("\t")[1]);
            if (l.startsWith("PROBE\t")) said.put(l.split("\t")[1], l.split("\t")[2]);
        }
        System.out.println("OBSERVED labels: the reference jar leaves " + files.size() + " averages of one task with " + real.length + " criteria, and of copies for " + Arrays.asList(copied) + "; the probe names the tables of " + said.size() + " labels, " + probe.ending());
        check("labels every-table", "the task leaves two averages for each of the 27 criteria, and the copies two for each of the other four", () -> files.size() == 62 ? null : files.size() + " files");
        check("labels every-label", "for every label without nonull the named tables are the two real files of each of its parts, and together they are all the files", () -> {
            if (probe.exit != 0 || every.size() < 200 || !said.keySet().equals(every)) return probe.ending() + ", " + said.size() + " of " + every.size() + " labels, " + Arrays.asList(probe.errLines());
            TreeSet<String> all = new TreeSet<String>();
            for (String l : said.keySet()) {
                if (l.contains("NONULL")) continue; //the next three checks
                TreeSet<String> want = new TreeSet<String>(), got = new TreeSet<String>(Arrays.asList(said.get(l).substring(1, said.get(l).length() - 1).split(", ")));
                for (String p : l.split("_")) for (String k : KINDS) want.add(raw(p, k));
                if (!got.equals(want) || !files.keySet().containsAll(got)) return l + ": " + said.get(l);
                all.addAll(got);
            }
            return all.equals(files.keySet()) ? null : "never named: " + files.keySet() + " without " + all;
        });

        //The labels with nonull (#161). What is expected of each is what MakeNull of the reference jar does with
        //the same label: the tables it leaves, or the part it refuses. The single criteria go to it in one run.
        final TreeSet<String> single = new TreeSet<String>();
        final Map<String, String> parts = new TreeMap<String, String>(), refused = new TreeMap<String, String>();
        for (String l : every) if (l.contains("NONULL")) {
            if (!l.contains("_")) {
                single.add(l);
                continue;
            }
            File one = new File(work, "nonull-" + l);
            Run m = makeNull(referenceJar, one, 1, l);
            if (m.exit == 0) parts.put(l, "" + tablesLeft(one));
            else refused.put(l, failure(m, 2) != null ? "MakeNull: " + failure(m, 2) : "refused: " + m.errLines()[0].replaceAll("^.*; reason=-crits " + l + ": |; .*$", ""));
        }
        final File all = new File(work, "nonull-single");
        final Run none = single.isEmpty() ? null : makeNull(referenceJar, all, 1, String.join("_", single));
        System.out.println("OBSERVED labels with nonull: " + single.size() + " are one criterion, and MakeNull of the reference jar given all of them: " + (none == null ? "not run" : none.ending() + ", tables " + tablesLeft(all)));
        System.out.println("OBSERVED labels with nonull: of the others MakeNull makes tables or none for " + parts.toString().replace(PREFIX, "") + " and refuses " + refused);
        check("labels nonull", "each of the 27 labels that are one criterion with nonull names no table, and MakeNull makes none for them", () -> {
            if (none == null || none.exit != 0 || !tablesLeft(all).isEmpty()) return none == null ? "no labels" : none.ending() + ", " + tablesLeft(all);
            Map<String, String> want = new TreeMap<String, String>();
            for (String l : single) want.put(l, "[]");
            return asMakeNull(probe, said, want, 27);
        });
        check("labels nonull-in-a-part", "each of the 7 labels that join criteria, some or all with nonull, names the two averages of the criteria that MakeNull makes tables for, and no other", () -> asMakeNull(probe, said, parts, 7));
        check("labels nonull-refused", "each of the 7 labels with nonull or noninvert behind an underscore is refused as MakeNull refuses it, with the name of that part", () -> asMakeNull(probe, said, refused, 7));
    }

    /* the averages that belong to the medians and the ranges that the first null task left in a directory, in alphabetical order */
    static TreeSet<String> tablesLeft(File d) {
        TreeSet<String> l = new TreeSet<String>();
        String[] names = new File(d, TABLES).list();
        java.util.regex.Pattern averaged = java.util.regex.Pattern.compile(java.util.regex.Pattern.quote(PREFIX) + "_1(?:_abs000)?_expr_(.+)_(median|0\\.5IQR)_1\\.txt");
        if (names != null) for (String n : names) {
            java.util.regex.Matcher m = averaged.matcher(n);
            if (m.matches()) l.add(raw(m.group(1), m.group(2)));
        }
        return l;
    }

    /* null, or the first label for which the probe did not say what is wanted; a probe that failed or passed a label by is a failure */
    static String asMakeNull(Run probe, Map<String, String> said, Map<String, String> want, int size) {
        if (probe.exit != 0) return "the probe: " + probe.ending() + ", " + Arrays.asList(probe.errLines());
        if (want.size() != size) return want.size() + " labels: " + want.keySet();
        for (String l : want.keySet()) {
            String s = said.get(l);
            if (s == null) return l + " is missing";
            if (s.startsWith("[") && s.length() > 2) s = "" + new TreeSet<String>(Arrays.asList(s.substring(1, s.length() - 1).split(", ")));
            if (!s.equals(want.get(l))) return l + ": " + s + ", and MakeNull: " + want.get(l);
        }
        return null;
    }

    // ------------------------------------------------------------------ 5. levels 4 and 5 of MAKflow

    static final String CRIT = "MSER_FEMR_feat";
    static final String[] THREE = {raw("FEAT", "0.5IQR"), raw("FEAT", "median"), raw("FEMR", "0.5IQR"), raw("FEMR", "median"), raw("MSER", "0.5IQR"), raw("MSER", "median")};

    /* the same six in the order in which level 5 names them, which is that of InterPolateNulls */
    static final String[] NEEDED = {raw("MSER", "median"), raw("MSER", "0.5IQR"), raw("FEMR", "median"), raw("FEMR", "0.5IQR"), raw("FEAT", "median"), raw("FEAT", "0.5IQR")};

    static Map<String, String> four(File w) throws Exception {
        return tree(new File(w, "level4.1"));
    }

    /* the files at the top of level4.1, without the log */
    static Map<String, String> top(File w) throws Exception {
        Map<String, String> l = new TreeMap<String, String>();
        for (Map.Entry<String, String> e : four(w).entrySet()) if (!e.getKey().contains("/") && !e.getKey().equals("InterPolateNulls.out")) l.put(e.getKey(), e.getValue());
        return l;
    }

    static boolean smoothingStarted(File w) {
        return new File(w, "level5.0/expr_main_smooth.R").exists() || new File(w, "level5.0/Rsmooth_shell.sh").exists();
    }

    /* a run that completes levels 4 and 5, and leaves these tables at the top of level4.1 */
    static void completes(final String label, final Run r, final File w, final Map<String, String> want) throws Exception {
        observedFlow(label, r, w);
        final Map<String, String> got = top(w);
        check(label, "levels 4 and 5 complete with status 0, the script of the smoothing is written, and level4.1 holds the " + want.size() + " averages of this run, byte for byte those of the reference jar, and nothing else beside its log and what was set aside", () ->
                r.exit != 0 || !r.stdout.contains("\nLEVEL 4 COMPLETED") || !r.stdout.contains("\nLEVEL 5 COMPLETED") || !smoothingStarted(w) ? flowLines(r) : same(got, want));
    }

    /* level 5 stops: status 1, the message, no exception, the smoothing is not started, and level4.1 is as it was */
    static void fiveStops(final String label, final File w, String crit, final String... parts) throws Exception {
        final Map<String, String> before = four(w);
        final Run r = mak(w.getName(), 5, 5, crit, true, false);
        observedFlow(label, r, w);
        check(label, "a start at level 5 ends with status 1, no exception, no script of the smoothing, level4.1 as it was, and a message that says: " + Arrays.asList(parts).toString().replace(PREFIX, ""), () -> {
            String l = errorLine(r);
            if (r.exit != 1 || r.stdout.contains("LEVEL 5 COMPLETED")) return flowLines(r);
            if (r.errLines().length > 0) return r.errLines()[0];
            for (String p : parts) if (!l.contains(p)) return "no '" + p + "' in " + l;
            return smoothingStarted(w) ? "the smoothing was started" : before.equals(four(w)) ? null : "level4.1 was changed";
        });
    }

    static String list(String... names) {
        return String.join(", ", names);
    }

    static void levels() throws Exception {
        System.out.println("== 5. MAKflow: level 5 smooths the averaged tables of its run and no others (issue 141) ==");
        final Map<String, String> want = reference(caseOf("flow-reference", madeFlow));
        final String not = "Level 5 smooths the averaged tables of this run and no others, and ";

        //a normal run, and then a start at level 5 on what it left
        final File normal = workspace("flow-normal", madeFlow);
        final Run n = mak("flow-normal", 4, 5, CRIT, true, false);
        completes("flow-normal", n, normal, want);
        check("flow-normal", "nothing was set aside, and nothing is said about it", () -> new File(normal, "level4.1/set_aside_1").exists() || n.stdout.contains("SET ASIDE") ? "something was" : null);
        final Run again = mak("flow-normal", 5, 5, CRIT, true, false);
        check("flow-normal", "a second start at level 5 completes too", () -> again.exit == 0 && again.stdout.contains("\nLEVEL 5 COMPLETED") ? null : flowLines(again));

        //a refusal over the tables of an earlier run, then a start at level 5
        final File refused = workspace("flow-refused", madeFlow);
        mak("flow-refused", 4, 4, CRIT, true, false);
        final File table = new File(refused, "level2.1/" + TABLES + "/" + table("FEMR", "median", 2));
        write(table, read(table).replaceFirst("\n", "\tNaN\n"));
        final Run no = mak("flow-refused", 4, 5, CRIT, true, false);
        observedFlow("flow-refused", no, refused);
        check("flow-refused", "level 4 ends with status 1 and the status 2 of InterPolateNulls; level4.1 holds no averaged table, and the six of the earlier run are in set_aside_1, byte for byte", () -> {
            if (no.exit != 1 || !errorLine(no).startsWith("ERROR: InterPolateNulls ended with status 2 and the null tables in ") || no.stdout.contains("\nLEVEL 5\n")) return flowLines(no);
            return !top(refused).isEmpty() ? "" + top(refused).keySet() : same(tree(new File(refused, "level4.1/set_aside_1")), want);
        });
        check("flow-refused", "standard output says once what was moved, from where and where to", () ->
                count(no.stdout, "SET ASIDE: ") == 1 && no.stdout.contains(refused.getPath() + "/level4.1/ from before this level 4, so it was moved to " + refused.getPath() + "/level4.1/set_aside_1/: " + list(THREE) + "\n") ? null : count(no.stdout, "SET ASIDE: ") + " lines");
        //with no averaged table there the names are those that null tasks of this version give (issue 40)
        fiveStops("flow-refused", refused, CRIT, not + refused.getPath() + "/level4.1/ does not hold " + list(NEEDED).replace("0.5IQR", "halfIQR") + ". Nothing was smoothed. Please run level 4");

        //what another run and other hands left: every name that the smoothing takes, and some that it does not
        final File other = workspace("flow-other-prefix", madeFlow);
        final File four = new File(other, "level4.1");
        mak("flow-other-prefix", 4, 4, CRIT, true, false);
        final String[] taken = {"d_raw.txt", "l_raw.txt", "other_nulls_abs000_g3_9_e3_9_n4_MSER_median_raw.txt", "x_raw.txt.bak", "y_raw_txt"}, stay = {".hidden_raw.txt", "Zraw.TXT", "z_rawtxt", "z_raw.csv"};
        write(new File(dir(new File(four, "d_raw.txt")), "inside.txt"), "inside\n");
        Files.createSymbolicLink(new File(four, "l_raw.txt").toPath(), new File("nowhere").toPath());
        for (int i = 2; i < taken.length; i++) write(new File(four, taken[i]), taken[i] + "\n");
        for (String s : stay) write(new File(four, s), s + "\n");
        write(new File(dir(new File(four, "kept")), "k_raw.txt"), "kept\n");
        Files.delete(new File(four, "l_raw.txt").toPath());
        Files.createSymbolicLink(new File(four, "l_raw.txt").toPath(), new File("InterPolateNulls.out").toPath());
        fiveStops("flow-other-prefix", other, CRIT, not + four.getPath() + "/ also holds, not of this run, " + list(taken) + ". Nothing was smoothed.");
        final Run moved = mak("flow-other-prefix", 4, 5, CRIT, true, false);
        observedFlow("flow-other-prefix", moved, other);
        check("flow-other-prefix", "from level 4 the run completes, and set_aside_1 holds all five and the six tables of before: the directory with its file, the link as a link", () -> {
            File a = new File(four, "set_aside_1");
            if (moved.exit != 0 || !moved.stdout.contains("\nLEVEL 5 COMPLETED")) return flowLines(moved);
            TreeSet<String> names = new TreeSet<String>(Arrays.asList(taken));
            names.addAll(Arrays.asList(THREE));
            if (!names.equals(new TreeSet<String>(Arrays.asList(a.list())))) return "" + Arrays.asList(a.list());
            for (int i = 2; i < taken.length; i++) if (!read(new File(a, taken[i])).equals(taken[i] + "\n")) return taken[i];
            return read(new File(a, "d_raw.txt/inside.txt")).equals("inside\n") && Files.isSymbolicLink(new File(a, "l_raw.txt").toPath()) ? null : "the directory or the link";
        });
        check("flow-other-prefix", "what the smoothing does not take stays where it is: " + Arrays.asList(stay) + " and a table in a subdirectory", () -> {
            for (String s : stay) if (!read(new File(four, s)).equals(s + "\n")) return s;
            return read(new File(four, "kept/k_raw.txt")).equals("kept\n") ? null : "kept/k_raw.txt";
        });

        //an earlier run with more criteria
        final File more = workspace("flow-more-criteria", madeFlow);
        mak(referenceJar, "flow-more-criteria", 4, 4, CRIT, true, false);
        fiveStops("flow-more-criteria", more, "MSER", not + more.getPath() + "/level4.1/ also holds, not of this run, " + list(THREE[0], THREE[1], THREE[2], THREE[3]) + ". Nothing was smoothed.");
        completes("flow-more-criteria", mak("flow-more-criteria", 4, 5, "MSER", true, false), more, only(want, "MSER"));

        //one table missing, one empty, one a directory
        final File holes = workspace("flow-holes", madeFlow);
        mak("flow-holes", 4, 4, CRIT, true, false);
        Files.delete(new File(holes, "level4.1/" + THREE[1]).toPath());
        fiveStops("flow-holes a-table-missing", holes, CRIT, "/level4.1/ does not hold " + THREE[1] + ". Nothing");
        write(new File(holes, "level4.1/" + THREE[4]), "");
        fiveStops("flow-holes and-one-empty", holes, CRIT, "/level4.1/ does not hold " + THREE[1] + "; holds as an empty file, or as something that is not a file, " + THREE[4] + ". Nothing");
        dir(new File(holes, "level4.1/" + THREE[1]));
        fiveStops("flow-holes a-directory-at-the-name", holes, CRIT, "/level4.1/ holds as an empty file, or as something that is not a file, " + THREE[4] + ", " + THREE[1] + ". Nothing");

        //the log alone, nothing, and no directory
        final File log = workspace("flow-log-alone", madeFlow);
        write(new File(dir(new File(log, "level4.1")), "InterPolateNulls.out"), "a log\n");
        fiveStops("flow-log-alone", log, CRIT, "/level4.1/ does not hold " + list(NEEDED).replace("0.5IQR", "halfIQR") + ". Nothing");
        final File none = workspace("flow-no-directory", madeFlow);
        fiveStops("flow-no-directory", none, CRIT, "ERROR: The directory where the raw null files should be located: " + none.getPath() + "/level4.1/ is empty. ");
        dir(new File(none, "level4.1"));
        fiveStops("flow-empty-directory", none, CRIT, "ERROR: The directory where the raw null files should be located: " + none.getPath() + "/level4.1/ is empty. ");

        //a directory that is there and cannot be listed (#160)
        final File hidden = workspace("flow-cannot-list", madeFlow);
        mak("flow-cannot-list", 4, 4, CRIT, true, false);
        final File unread = new File(hidden, "level4.1");
        final Map<String, String> held5 = four(hidden);
        unread.setReadable(false, false);
        final Run u;
        try {
            u = mak("flow-cannot-list", 5, 5, CRIT, true, false);
        } finally {
            unread.setReadable(true, true);
        }
        observedFlow("flow-cannot-list", u, hidden);
        check("flow-cannot-list", "a start at level 5 ends with status 1, no exception, no script of the smoothing, level4.1 as it was, and a message that says that the directory cannot be listed", () -> {
            if (u.exit != 1 || u.errLines().length > 0) return flowLines(u) + ", " + Arrays.asList(u.errLines());
            if (!errorLine(u).contains(not + unread.getPath() + "/ cannot be listed. Nothing was smoothed. ")) return errorLine(u);
            return smoothingStarted(hidden) ? "the smoothing was started" : held5.equals(four(hidden)) ? null : "level4.1 was changed";
        });

        //no null tables at all: the message of before in place of an exception, and nothing old is left to smooth
        final File gone = workspace("flow-no-null-tables", madeFlow);
        mak("flow-no-null-tables", 4, 4, CRIT, true, false);
        for (File f : new File(gone, "level2.1/" + TABLES).listFiles()) Files.delete(f.toPath());
        Files.delete(new File(gone, "level2.1/" + TABLES).toPath());
        final Run g = mak("flow-no-null-tables", 4, 5, CRIT, true, false);
        observedFlow("flow-no-null-tables", g, gone);
        check("flow-no-null-tables", "level 4 ends with status 1 and its message about the empty directory, without an exception, and the averaged tables of the earlier run are set aside", () ->
                g.exit != 1 || g.errLines().length > 0 || !errorLine(g).startsWith("ERROR: The directory where null output files should be located: ") ? flowLines(g) + ", " + Arrays.asList(g.errLines())
                        : !top(gone).isEmpty() ? "" + top(gone).keySet() : same(tree(new File(gone, "level4.1/set_aside_1")), want));

        //level 4 three times, each time with other bytes left from before, and a directory of the next name made by hand
        final File three = workspace("flow-three-times", madeFlow);
        mak("flow-three-times", 4, 4, CRIT, true, false);
        for (String s : THREE) write(new File(three, "level4.1/" + s), "after run 1 " + s);
        mak("flow-three-times", 4, 4, CRIT, true, false);
        for (String s : THREE) write(new File(three, "level4.1/" + s), "after run 2 " + s);
        write(new File(dir(new File(three, "level4.1/set_aside_2")), THREE[0]), "made by hand");
        completes("flow-three-times", mak("flow-three-times", 4, 5, CRIT, true, false), three, want);
        check("flow-three-times", "every table of before is still there: those of the first run in set_aside_1, those of the second in set_aside_3, and the directory made by hand as it was", () -> {
            for (String s : THREE) {
                if (!read(new File(three, "level4.1/set_aside_1/" + s)).equals("after run 1 " + s)) return "set_aside_1/" + s;
                if (!read(new File(three, "level4.1/set_aside_3/" + s)).equals("after run 2 " + s)) return "set_aside_3/" + s;
            }
            return Arrays.asList(new File(three, "level4.1/set_aside_2").list()).equals(Arrays.asList(THREE[0])) && read(new File(three, "level4.1/set_aside_2/" + THREE[0])).equals("made by hand") ? null : "set_aside_2";
        });

        //a file that cannot be moved, and a directory in which none can be made
        final File held = workspace("flow-cannot-move", madeFlow);
        mak("flow-cannot-move", 4, 4, CRIT, true, false);
        Files.delete(new File(held, "level4.0/runInterpolate.sh").toPath());
        final String third = new File(held, "level4.1/" + THREE[2]).getPath();
        if (child(work, Arrays.asList("/usr/bin/chflags", "uchg", third), null, new File(work, "chflags-on")).exit != 0) throw new IllegalStateException("chflags uchg failed; this case needs macOS or a BSD");
        final Run h;
        try {
            h = mak("flow-cannot-move", 4, 5, CRIT, true, false);
        } finally {
            child(work, Arrays.asList("/usr/bin/chflags", "nouchg", third), null, new File(work, "chflags-off"));
        }
        observedFlow("flow-cannot-move", h, held);
        check("flow-cannot-move", "level 4 ends with status 1, names the file that could not be moved and the two that were, does not start InterPolateNulls, and every table is still on disk", () -> {
            String l = errorLine(h), at = held.getPath() + "/level4.1/";
            if (h.exit != 1 || new File(held, "level4.0/runInterpolate.sh").exists()) return flowLines(h);
            if (!l.contains(at + THREE[2] + " could not be moved to " + at + "set_aside_1/: ") || !l.contains(" Already moved to " + at + "set_aside_1/: " + THREE[0] + ", " + THREE[1] + ". InterPolateNulls was not started.")) return l;
            Map<String, String> all = new TreeMap<String, String>(top(held));
            all.putAll(tree(new File(held, "level4.1/set_aside_1")));
            return same(all, want);
        });
        final File shut = workspace("flow-cannot-make-a-directory", madeFlow);
        mak("flow-cannot-make-a-directory", 4, 4, CRIT, true, false);
        final File at = new File(shut, "level4.1");
        at.setWritable(false, false);
        final Run c;
        try {
            c = mak("flow-cannot-make-a-directory", 4, 5, CRIT, true, false);
        } finally {
            at.setWritable(true, true);
        }
        observedFlow("flow-cannot-make-a-directory", c, shut);
        check("flow-cannot-make-a-directory", "level 4 ends with status 1, says that the directory could not be made and that nothing was moved, and the tables are where they were", () ->
                c.exit != 1 || !errorLine(c).contains("the directory " + at.getPath() + "/set_aside_1 could not be made: ") || !errorLine(c).contains(". Nothing was moved. InterPolateNulls was not started.") ? flowLines(c) : same(top(shut), want));

        //the reverse of the run with fewer criteria: one that the null tasks do not have
        final File mser = tasks(referenceJar, "tasks-mser", "MSER");
        final File lacks = workspace("flow-a-criterion-more", mser);
        final Run l = mak("flow-a-criterion-more", 4, 5, "MSER_FEMR", true, false);
        observedFlow("flow-a-criterion-more", l, lacks);
        check("flow-a-criterion-more", "null tasks of MSER alone and crit = MSER_FEMR: level 4 ends with status 1, no averaged table is written, and the failure line names FEMR", () -> {
            if (l.exit != 1 || l.stdout.contains("\nLEVEL 5\n") || !errorLine(l).startsWith("ERROR: InterPolateNulls ended with status 2 ")) return flowLines(l);
            return !top(lacks).isEmpty() ? "" + top(lacks).keySet() : read(new File(lacks, "level4.1/InterPolateNulls.out")).contains("there is no table of FEMR, which -crits asks for") ? null : "the failure line does not name it";
        });
    }

    // ------------------------------------------------------------------ 6. the real smoothing

    /* the smoothed tables in level5.1, without the log of R */
    static Map<String, String> smoothed(File w) throws Exception {
        Map<String, String> l = new TreeMap<String, String>();
        for (Map.Entry<String, String> e : tree(new File(w, "level5.1")).entrySet()) if (e.getKey().endsWith("_full.txt")) l.put(e.getKey(), e.getValue());
        return l;
    }

    static void smoothing() throws Exception {
        System.out.println("== 6. Levels 4 and 5 with the real smoothing in R, against the reference jar ==");
        for (final String crit : new String[]{CRIT, "MSER"}) {
            String name = crit.equals(CRIT) ? "smoothing-normal" : "smoothing-fewer-criteria";
            final File w = workspace(name, madeFlow), ref = workspace(name + "-reference", madeFlow);
            Run a = mak(referenceJar, ref.getName(), 4, 5, crit, true, true);
            if (a.exit != 0) throw new IllegalStateException("the reference jar: " + flowLines(a));
            final Run r = mak(name, 4, 5, crit, true, true);
            observedFlow(name, r, w);
            final Map<String, String> want = new TreeMap<String, String>();
            for (Map.Entry<String, String> e : smoothed(ref).entrySet()) if (crit.equals(CRIT) || e.getKey().startsWith(PREFIX + "MSER_")) want.put(e.getKey(), e.getValue());
            System.out.println("OBSERVED " + name + ": null tasks of " + CRIT + ", crit = " + crit + ": smoothed by the jar under test " + smoothed(w).size() + ", by the reference jar " + smoothed(ref).size());
            check(name, "null tasks of " + CRIT + " and crit = " + crit + ": both levels complete with status 0, and level5.1 holds the " + (crit.equals(CRIT) ? 6 : 2) + " smoothed tables of this run and no other, byte for byte those of the reference jar", () ->
                    r.exit != 0 || !r.stdout.contains("\nLEVEL 5 COMPLETED") || want.size() != (crit.equals(CRIT) ? 6 : 2) ? flowLines(r) + ", " + want.size() + " to compare" : same(smoothed(w), want));
        }
    }
}
