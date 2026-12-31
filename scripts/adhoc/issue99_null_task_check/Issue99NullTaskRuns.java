// Date: 2026-12-28
// Issue: realmarcin/MAK #99 (the interpolation runs only on a complete set of null tables), with
//        #118 (InterPolateNulls takes only the tables of the null tasks), and the review
//        findings #131 to #135.
// Purpose: Child-process tests of DataMining.InterPolateNulls and of level 4 of DataMining.MAKflow.
//        The directories of null tables are made here by real MakeNull runs of the jar under
//        test on the small synthetic fixture of the issue 11 tests, one run for a seed, named
//        the way MAKflow names its null tasks, with three criteria: MSER, whose null is a
//        table over both sizes, and feat and MAXTF, whose nulls are vectors. Each case is a
//        copy of that directory with something missing, added or changed. InterPolateNulls is
//        then run on it as a separate process, with the MAK jar alone on the class path, in
//        the two-argument form of before and in the form MAKflow uses now, and the tests
//        check the exit status, the lines on standard error, the files written and that the
//        input is untouched. What a complete directory gives is compared, cell for cell,
//        with averages worked out here, and, byte for byte, with what a reference jar
//        writes from the same directory. MAKflow is run at level 2 to write its task file,
//        the tasks are run as they are written, and level 4 is run on what they left.
//        The same checks run against any MAK jar; an older jar is expected to fail many.
//        For each run an OBSERVED line says what the jar under test did, with the
//        directories of the test run written as words.
// Inputs: system properties issue99.jar (MAK jar under test), issue99.jriDir (JRI.jar and
//        libjri), issue99.work (new directory for the runs), issue99.fixtures (directory with
//        the generated fixture files), issue99.fixture11 (the fixture directory of the
//        issue 11 tests), issue99.minerR (the real Miner.R), issue99.referenceJar (a MAK jar
//        whose InterPolateNulls gives the reference output for a complete directory). The
//        environment must carry R_HOME, and R_LIBS if needed.
// Outputs: one directory per case under issue99.work; issue99.work/complete-outputs with
//        the six files the two-argument form writes from the complete directory; one RUN
//        line per run, one PASS or FAIL line per check, OBSERVED lines and a summary line on
//        standard output. Exit status 0 when every check passes, 1 when a check fails, 2
//        when the tests could not run.
// Run it through issue99_run_tests.sh in this directory.

import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.concurrent.TimeUnit;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

public class Issue99NullTaskRuns {

    static final int TIMEOUT_SECONDS = 120, KILL_SECONDS = 20;
    /* the prefix of the null tasks, built the way MAKflow builds it: it ends in an underscore */
    static final String PREFIX = "fx_nulls_abs000_g3_6_e3_6_n4_";
    /* the prefix of an older run that left its files in the same directory */
    static final String OLD = "old_nulls_abs000_g3_6_e3_6_n4_";
    static final String CRITS = "MSER_feat_MAXTF";
    /* the part of a table name that names the criterion, and the criterion in the name of an output file */
    static final String[] KEY = {"abs000_expr_MSER", "expr_feat", "expr_MAXTF"}, OUT = {"MSER", "FEAT", "MAXTF"};
    static final boolean[] VECTOR = {false, true, true};
    static final String[] KINDS = {"median", "halfIQR"};
    static final String TABLES = "files_of_interest", REPORTS = "files_of_interest_out";
    static final String NONE = "; call=none; block=none; R error=none; start=none; report=none";

    static int pass = 0, fail = 0;
    static File work, fixtures, fixture11, noLibrary;
    static String jar, jriDir, minerR, referenceJar, javaBin;
    static boolean nativeFlag;

    interface Test {
        /* null when the check holds, otherwise what was found */
        String run() throws Exception;
    }

    interface Change {
        void run(File tables, File reports) throws Exception;
    }

    /* What one child process left behind. */
    static final class Run {
        String label;
        int exit;
        boolean timedOut;
        String stdout = "", stderr = "";
        /* for a run of InterPolateNulls: where it was to write, the names it wrote, and whether its input is as it was */
        File outDir;
        List<String> files = new ArrayList<String>();
        boolean inputUnchanged = true;

        /* the lines of standard error, without what the JVM itself says about its options */
        String[] errLines() {
            List<String> l = new ArrayList<String>();
            for (String s : stderr.split("\n")) if (s.trim().length() > 0 && !s.startsWith("Picked up JAVA_TOOL_OPTIONS") && !s.startsWith("WARNING: ")) l.add(s);
            return l.toArray(new String[0]);
        }

        /* the one line of the failure, or null */
        String line() {
            String[] l = errLines();
            return l.length == 1 && l[0].startsWith("MAK FAILED") ? l[0] : null;
        }

        String ending() {
            return timedOut ? "stopped by the test" : "exit " + exit;
        }
    }

    public static void main(String[] args) {
        try {
            tests();
            System.out.println("ISSUE99 NULL TASK RUNS SUMMARY pass=" + pass + " fail=" + fail);
            System.exit(fail == 0 ? 0 : 1);
        } catch (Throwable e) {
            System.out.println("ISSUE99 NULL TASK RUNS ERROR " + e);
            e.printStackTrace(System.out);
            System.exit(2);
        }
    }

    static String read(File f) throws Exception {
        return new String(Files.readAllBytes(f.toPath()), StandardCharsets.UTF_8);
    }

    static void write(File f, String s) throws Exception {
        Files.write(f.toPath(), s.getBytes(StandardCharsets.UTF_8));
    }

    static String need(String property) {
        String v = System.getProperty(property);
        if (v == null || v.length() == 0) throw new IllegalStateException("system property " + property + " is not set");
        return v;
    }

    /* A text with the directories of this test run written as words. */
    static String portable(String s) {
        return s.replace(work.getPath(), "WORK").replace(fixtures.getPath(), "FIXTURES").replace(fixture11.getPath(), "FIXTURE11").replace(minerR, "MINER_R").replace(jriDir, "JRI_DIR");
    }

    static void check(String label, String what, Test t) {
        String found;
        try {
            found = t.run();
        } catch (Throwable e) {
            found = "the check itself failed: " + e;
        }
        if (found == null) {
            pass++;
            System.out.println("PASS " + label + ": " + what);
        } else {
            fail++;
            String shown = portable(found.replace('\n', ' '));
            System.out.println("FAIL " + label + ": " + what + " [" + (shown.length() > 700 ? shown.substring(0, 700) + " ..." : shown) + "]");
        }
    }

    /* The nine fields of a failure line, or null when the line is not one. */
    static String[] fields(String line) {
        if (line == null) return null;
        Matcher m = Pattern.compile("^MAK FAILED exit=([^;]*); sequence=([^;]*); stage=([^;]*); reason=([^;]*); call=([^;]*); block=([^;]*); R error=([^;]*); start=([^;]*); report=([^;]*)$").matcher(line);
        if (!m.matches()) return null;
        String[] f = new String[9];
        for (int i = 0; i < 9; i++) f[i] = m.group(i + 1);
        return f;
    }

    static String sha(File f) throws Exception {
        byte[] d = MessageDigest.getInstance("SHA-256").digest(Files.readAllBytes(f.toPath()));
        StringBuilder sb = new StringBuilder();
        for (byte b : d) sb.append(Integer.toHexString(0x100 + (b & 0xff)).substring(1));
        return sb.toString();
    }

    /* Every name under a directory with what it is: the digest of a file that can be read, or its kind. */
    static void snapshot(File d, String prefix, Map<String, String> into) throws Exception {
        File[] fs = d.listFiles();
        if (fs == null) {
            into.put(prefix, d.exists() ? "not a directory, or not readable" : "absent");
            return;
        }
        Arrays.sort(fs);
        for (File f : fs) {
            Path p = f.toPath();
            if (Files.isSymbolicLink(p)) into.put(prefix + f.getName(), "link to " + Files.readSymbolicLink(p));
            else if (f.isDirectory()) {
                into.put(prefix + f.getName(), "directory");
                snapshot(f, prefix + f.getName() + "/", into);
            } else into.put(prefix + f.getName(), f.canRead() ? sha(f) : "file that cannot be read, " + f.length() + " bytes");
        }
    }

    static Map<String, String> inputOf(File caseDir) throws Exception {
        Map<String, String> m = new TreeMap<String, String>();
        snapshot(new File(caseDir, TABLES), TABLES + "/", m);
        snapshot(new File(caseDir, REPORTS), REPORTS + "/", m);
        return m;
    }

    static void copyTree(File from, File to) throws Exception {
        if (!to.mkdirs()) throw new IllegalStateException("cannot create " + to);
        File[] fs = from.listFiles();
        Arrays.sort(fs);
        for (File f : fs) {
            if (f.isDirectory()) copyTree(f, new File(to, f.getName()));
            else Files.copy(f.toPath(), new File(to, f.getName()).toPath(), StandardCopyOption.COPY_ATTRIBUTES);
        }
    }

    static String table(String prefix, int seed, int crit, String kind) {
        return prefix + "_" + seed + "_" + KEY[crit] + "_" + kind + "_" + seed + ".txt";
    }

    static String report(String prefix, int seed, String crits) {
        return prefix + "_" + seed + "_abs000_redraws_" + crits.replace('_', '-') + "_" + seed + ".txt";
    }

    /* Starts a process with a time limit and reads its two streams from files. */
    static Run child(String label, File dir, List<String> cmd, Map<String, String> env, File out, File err) throws Exception {
        Run r = new Run();
        r.label = label;
        ProcessBuilder pb = new ProcessBuilder(cmd);
        pb.directory(dir);
        pb.environment().remove("CLASSPATH");
        pb.environment().remove("JAVA_TOOL_OPTIONS");
        if (env != null) pb.environment().putAll(env);
        pb.redirectInput(new File("/dev/null"));
        pb.redirectOutput(out);
        pb.redirectError(err);
        Process p = pb.start();
        if (p.waitFor(TIMEOUT_SECONDS, TimeUnit.SECONDS)) {
            r.exit = p.exitValue();
        } else {
            p.destroyForcibly();
            if (!p.waitFor(KILL_SECONDS, TimeUnit.SECONDS))
                throw new IllegalStateException("the process of " + label + " was killed and is still there after " + KILL_SECONDS + " s");
            r.timedOut = true;
            r.exit = -1;
        }
        r.stdout = read(out);
        r.stderr = read(err);
        return r;
    }

    static List<String> java() {
        List<String> cmd = new ArrayList<String>();
        cmd.add(javaBin);
        return cmd;
    }

    /* One null task: a MakeNull run of the jar under test, with the arguments MAKflow writes
       into its task file: -out with the prefix, an underscore and the number of the task, and
       that number as the seed. */
    static Run makeNull(File caseDir, String prefix, int seed, String crits, String... more) throws Exception {
        File logs = new File(caseDir, "makenull-logs");
        logs.mkdirs();
        List<String> cmd = java();
        if (nativeFlag) cmd.add("--enable-native-access=ALL-UNNAMED");
        cmd.addAll(Arrays.asList("-Djava.library.path=" + jriDir, "-Xmx1G", "-cp", jar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath(), "DataMining.MakeNull",
                "-source", minerR, "-intxt", new File(fixtures, "expr_main.txt").getPath(), "-inR", new File(fixtures, "expr_main.Rdata").getPath(),
                "-out", new File(caseDir, TABLES).getPath() + "/" + prefix + "_" + seed, "-gmin", "3", "-gmax", "6", "-emin", "3", "-emax", "6", "-nsamp", "4",
                "-genes", new File(fixtures, "expr_main_geneids.txt").getPath(), "-seed", "" + seed, "-crits", crits));
        if (crits.contains("MAXTF")) cmd.addAll(Arrays.asList("-inTF", new File(fixture11, "tf_map.txt").getPath()));
        if (crits.contains("feat")) cmd.addAll(Arrays.asList("-infeat", new File(fixture11, "feat_main.txt").getPath()));
        cmd.addAll(Arrays.asList("-frxnsign", "F", "-abs", "0,0,0", "-debug", "n"));
        cmd.addAll(Arrays.asList(more));
        String tag = prefix.startsWith("old") ? "old-" + seed : "" + seed;
        Run r = child("task " + tag, caseDir, cmd, null, new File(logs, "task-" + tag + ".out"), new File(logs, "task-" + tag + ".err"));
        System.out.println(portable("RUN MakeNull task " + tag + " in " + caseDir.getName() + ": -crits " + crits + ", " + r.ending()));
        return r;
    }

    /* A case: a copy of a made directory, changed. */
    static File caseOf(String name, File from, Change change) throws Exception {
        File d = new File(work, name);
        if (!d.mkdirs()) throw new IllegalStateException("cannot create " + d);
        for (String sub : new String[]{TABLES, REPORTS}) {
            File src = new File(from, sub);
            if (src.isDirectory()) copyTree(src, new File(d, sub));
        }
        if (change != null) change.run(new File(d, TABLES), new File(d, REPORTS));
        return d;
    }

    /* Runs InterPolateNulls of a jar in the directory of a case, with relative paths as MAKflow
       gives them. The form names the output directory; the arguments after the two of before
       are given. The class path holds the MAK jar alone unless withJri is set: then JRI.jar is
       on it and the library path is an empty directory. */
    static Run ipn(String theJar, File caseDir, String form, boolean withJri, String... more) throws Exception {
        File out = new File(caseDir, "out-" + form);
        if (!out.mkdirs()) throw new IllegalStateException("cannot create " + out);
        Map<String, String> before = inputOf(caseDir);
        List<String> cmd = java();
        if (withJri) cmd.add("-Djava.library.path=" + noLibrary.getPath());
        cmd.addAll(Arrays.asList("-cp", withJri ? theJar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath() : theJar, "DataMining.InterPolateNulls",
                TABLES + "/", "out-" + form + "/" + PREFIX));
        cmd.addAll(Arrays.asList(more));
        Run r = child(caseDir.getName() + " " + form, caseDir, cmd, null, new File(caseDir, "stdout-" + form + ".log"), new File(caseDir, "stderr-" + form + ".log"));
        r.outDir = out;
        String[] names = out.list();
        Arrays.sort(names);
        r.files.addAll(Arrays.asList(names));
        r.inputUnchanged = before.equals(inputOf(caseDir));
        return r;
    }

    static final String[] FULL = {"-prefix", PREFIX, "-tasks", "3"};

    /* the two forms that every case is run in: the two arguments of before, and what MAKflow passes now */
    static Run two(File caseDir) throws Exception {
        return observed(ipn(jar, caseDir, "two", false), "the two arguments of before");
    }

    static Run full(File caseDir) throws Exception {
        return observed(ipn(jar, caseDir, "full", false, FULL), "-prefix and -tasks 3");
    }

    static File completeOutputs;

    /* What the jar under test did in a run of InterPolateNulls, in one line. */
    static Run observed(Run r, String form) throws Exception {
        String[] lines = r.errLines();
        String same = "nothing to compare";
        if (completeOutputs != null && r.files.size() > 0) {
            int differ = 0;
            for (String n : r.files) {
                File c = new File(completeOutputs, n);
                if (!c.isFile() || !Arrays.equals(Files.readAllBytes(c.toPath()), Files.readAllBytes(new File(r.outDir, n).toPath()))) differ++;
            }
            same = differ == 0 ? "the files of the complete directory" : differ + " of them not those of the complete directory";
        }
        System.out.println(portable("RUN " + r.label + ": InterPolateNulls with " + form + ", " + r.ending() + ", files written " + r.files.size()));
        System.out.println(portable("OBSERVED " + r.label + " (" + form + "): " + r.ending() + "; files written " + r.files.size() + (r.files.size() > 0 ? ", " + same : "")
                + "; input " + (r.inputUnchanged ? "unchanged" : "changed") + "; lines on standard error " + lines.length + "; the first: " + (lines.length == 0 ? "none" : lines[0])));
        return r;
    }

    /* A refused run: it ends by itself with status 2; standard error holds exactly one line,
       the failure line, with nine fields, exit=2, the stage, and a reason that holds every
       part given; no output file is written and the input is as it was; standard output
       lists as many things as the reason counts and says that nothing is written. A part
       that starts with "=" is the whole reason. */
    static void refused(final Run r, final String stage, final String... parts) {
        check(r.label, "the run ends by itself with status 2", () -> !r.timedOut && r.exit == 2 ? null : r.ending());
        check(r.label, "standard error holds exactly one line, the failure line, with nine fields, exit=2 and stage=" + stage + ", and its reason holds: " + Arrays.asList(parts), () -> {
            String line = r.line();
            if (line == null) return r.errLines().length + " lines" + (r.errLines().length > 0 ? ": " + r.errLines()[0] : "");
            String[] f = fields(line);
            if (f == null || line.split("; ", -1).length != 9 || !line.endsWith(NONE)) return line;
            if (!f[0].equals("2") || !f[1].equals("none") || !f[2].equals(stage)) return line;
            for (String p : parts)
                if (p.startsWith("=") ? !f[3].equals(p.substring(1)) : !f[3].contains(p)) return "the reason does not hold '" + p + "': " + f[3];
            return null;
        });
        check(r.label, "no output file is written, and nothing in the input directories is changed", () ->
                r.files.isEmpty() && r.inputUnchanged ? null : "files written " + r.files + ", input " + (r.inputUnchanged ? "unchanged" : "changed"));
    }

    /* The same, for an incomplete or unusable set of tables: the reason counts what is wrong,
       and standard output lists each thing and says that nothing is written. */
    static void incomplete(final Run r, final int things, final String... parts) {
        String[] all = new String[parts.length + 1];
        all[0] = things + (things == 1 ? " thing is" : " things are") + " wrong with the null tables in " + TABLES + "/:";
        System.arraycopy(parts, 0, all, 1, parts.length);
        refused(r, "null tables", all);
        check(r.label, "standard output lists the " + things + (things == 1 ? " thing" : " things") + " and says that nothing is written", () -> {
            int n = 0;
            for (String s : r.stdout.split("\n")) if (s.startsWith("NOT COMPLETE ")) n++;
            return n == things && r.stdout.contains("\nnothing is written\n") ? null : n + " lines";
        });
    }

    /* The cells of a tab-delimited file as numbers; a cell that is no number is NaN. */
    static double[][] cells(File f) throws Exception {
        String[] lines = read(f).split("\n");
        double[][] c = new double[lines.length][];
        for (int i = 0; i < lines.length; i++) {
            String[] s = lines[i].split("\t", -1);
            c[i] = new double[s.length];
            for (int j = 0; j < s.length; j++) {
                try {
                    c[i][j] = Double.parseDouble(s[j]);
                } catch (NumberFormatException e) {
                    c[i][j] = Double.NaN;
                }
            }
        }
        return c;
    }

    /* The average the tool owes for one criterion and one kind of table, worked out here: the
       tables whose names start with one of the prefixes, in the order of the directory
       listing, added one after the other and divided by their number. A table over both
       sizes keeps its row and its column of sizes, which are averaged like the cells, and its
       first cell, which is no number. A vector is the row of sizes without its first cell,
       and the row of values. Returns null when there is no such table. */
    static double[][] average(File tables, String[] prefixes, int crit, String kind) throws Exception {
        double[][] sum = null;
        int n = 0;
        for (String name : tables.list()) {
            boolean mine = false;
            for (String p : prefixes) if (name.startsWith(p + "_")) mine = true;
            if (!mine || !name.matches(".*_" + Pattern.quote(KEY[crit] + "_" + kind) + "_[0-9]+\\.txt")) continue;
            double[][] t = cells(new File(tables, name));
            if (VECTOR[crit]) t = new double[][]{Arrays.copyOfRange(t[0], 1, t[0].length), t[1]};
            if (sum == null) sum = t;
            else {
                double[][] next = new double[sum.length][sum[0].length];
                for (int i = 0; i < sum.length; i++) for (int j = 0; j < sum[0].length; j++) next[i][j] = sum[i][j] + t[i][j];
                sum = next;
            }
            n++;
        }
        if (sum == null) return null;
        double[][] avg = new double[sum.length][sum[0].length];
        for (int i = 0; i < sum.length; i++) for (int j = 0; j < sum[0].length; j++) avg[i][j] = sum[i][j] / n;
        return avg;
    }

    /* A run on a usable directory: it ends by itself with exit 0 and nothing on standard
       error, writes exactly the two files of each of the three criteria, each of them, cell
       for cell, the average worked out here over the tables with the given prefixes, and
       leaves its input as it was. */
    static void averaged(final Run r, final File caseDir, final String what, final String... prefixes) {
        check(r.label, "the run ends by itself with exit 0 and nothing on standard error, and writes the two files of each of the three criteria", () -> {
            if (r.timedOut || r.exit != 0) return r.ending();
            if (r.errLines().length != 0) return r.errLines().length + " lines on standard error: " + r.errLines()[0];
            List<String> owed = new ArrayList<String>();
            for (String c : OUT) for (String k : KINDS) owed.add(PREFIX + c + "_" + k + "_raw.txt");
            java.util.Collections.sort(owed);
            return r.files.equals(owed) ? null : r.files.toString();
        });
        check(r.label, "each file holds, cell for cell, the average worked out here over " + what + ", added in the order of the directory listing; the input directories are unchanged", () -> {
            if (!r.inputUnchanged) return "the input changed";
            for (int c = 0; c < OUT.length; c++)
                for (String k : KINDS) {
                    File f = new File(r.outDir, PREFIX + OUT[c] + "_" + k + "_raw.txt");
                    if (!f.isFile()) return f.getName() + " is missing";
                    double[][] got = cells(f), want = average(new File(caseDir, TABLES), prefixes, c, k);
                    if (want == null || got.length != want.length) return f.getName() + " has " + got.length + " rows";
                    for (int i = 0; i < want.length; i++) {
                        if (got[i].length != want[i].length) return f.getName() + ": row " + (i + 1) + " has " + got[i].length + " cells";
                        for (int j = 0; j < want[i].length; j++)
                            if (Double.doubleToLongBits(got[i][j]) != Double.doubleToLongBits(want[i][j])) return f.getName() + ": row " + (i + 1) + ", cell " + (j + 1) + " is " + got[i][j] + ", not " + want[i][j];
                    }
                }
            return null;
        });
    }

    /* The files of a run are, byte for byte, those the reference jar writes from the same
       directory with the two arguments of before. */
    static void asReference(final Run r, final File caseDir, final String tag) throws Exception {
        final Run ref = ipn(referenceJar, caseDir, "reference-" + tag, false);
        System.out.println(portable("RUN " + ref.label + ": InterPolateNulls of the reference jar, the two arguments of before, " + ref.ending() + ", files written " + ref.files.size()));
        check(r.label, "the files are, byte for byte, those that the reference jar writes from the same directory with the two arguments of before", () -> {
            if (ref.timedOut || ref.exit != 0 || ref.files.isEmpty()) return "the reference run: " + ref.ending() + ", " + ref.files.size() + " files";
            if (!ref.files.equals(r.files)) return r.files + " against " + ref.files;
            for (String n : ref.files)
                if (!Arrays.equals(Files.readAllBytes(new File(ref.outDir, n).toPath()), Files.readAllBytes(new File(r.outDir, n).toPath()))) return n + " differs";
            return null;
        });
    }

    /* A run ended by itself with exit 0, printed nothing on standard error, left its input as it
       was, and wrote the files of another run, byte for byte. */
    static void sameFiles(final Run r, final Run other, final String what) {
        check(r.label, what, () -> {
            if (r.timedOut || r.exit != 0) return r.ending();
            if (r.errLines().length != 0) return r.errLines().length + " lines on standard error: " + r.errLines()[0];
            if (!r.inputUnchanged) return "the input changed";
            if (r.files.isEmpty() || !r.files.equals(other.files)) return r.files + " against " + other.files;
            for (String n : r.files)
                if (!Arrays.equals(Files.readAllBytes(new File(r.outDir, n).toPath()), Files.readAllBytes(new File(other.outDir, n).toPath()))) return n + " differs";
            return null;
        });
    }

    static int count(String[] names, String start) {
        int n = 0;
        for (String s : names) if (s.startsWith(start)) n++;
        return n;
    }

    static int countMatching(String[] names, String regex) {
        int n = 0;
        for (String s : names) if (s.matches(regex)) n++;
        return n;
    }

    /* Standard output says that a name was passed by, and why. */
    static void passedBy(final Run r, final String name, final String why) {
        check(r.label, "standard output lists " + name + " as passed by: " + why, () ->
                r.stdout.contains("\npassed by: " + name + " (" + why + ")\n") ? null : "no such line");
    }

    static void tests() throws Exception {
        jar = new File(need("issue99.jar")).getCanonicalPath();
        referenceJar = new File(need("issue99.referenceJar")).getCanonicalPath();
        jriDir = new File(need("issue99.jriDir")).getCanonicalPath();
        work = new File(need("issue99.work")).getCanonicalFile();
        fixtures = new File(need("issue99.fixtures")).getCanonicalFile();
        fixture11 = new File(need("issue99.fixture11")).getCanonicalFile();
        minerR = new File(need("issue99.minerR")).getCanonicalPath();
        javaBin = new File(System.getProperty("java.home"), "bin/java").getPath();
        String spec = System.getProperty("java.specification.version");
        nativeFlag = !spec.startsWith("1.") && Integer.parseInt(spec) >= 24;
        if (work.exists()) throw new IllegalStateException("work directory exists: " + work);
        if (!work.mkdirs()) throw new IllegalStateException("cannot create " + work);
        noLibrary = new File(work, "empty-library-path");
        if (!noLibrary.mkdirs()) throw new IllegalStateException("cannot create " + noLibrary);

        System.out.println("== 1. The null tasks ==");
        //three tasks, as MAKflow writes them, in one directory; the cases below are copies of it
        final File made = new File(work, "made");
        if (!new File(made, TABLES).mkdirs()) throw new IllegalStateException("cannot create " + made);
        final Run[] tasks = new Run[3];
        for (int seed = 1; seed <= 3; seed++) tasks[seed - 1] = makeNull(made, PREFIX, seed, CRITS);
        check("null-tasks", "three MakeNull tasks with the criteria MSER, feat and MAXTF end with exit 0 and leave, for every seed, a median table and a halfIQR table of each criterion", () -> {
            for (Run t : tasks) if (t.timedOut || t.exit != 0) return t.label + ": " + t.ending();
            for (int seed = 1; seed <= 3; seed++)
                for (int c = 0; c < KEY.length; c++)
                    for (String k : KINDS) if (!new File(made, TABLES + "/" + table(PREFIX, seed, c, k)).isFile()) return table(PREFIX, seed, c, k) + " is missing";
            return null;
        });
        check("null-tasks", "each task leaves its redraw report, with the first line outcome ok, in the directory beside the tables whose name ends in _out", () -> {
            for (int seed = 1; seed <= 3; seed++) {
                File f = new File(made, REPORTS + "/" + report(PREFIX, seed, CRITS));
                if (!f.isFile()) return f.getName() + " is missing";
                if (!read(f).startsWith("outcome\tok\n")) return f.getName() + " starts with " + read(f).split("\n")[0];
            }
            return null;
        });
        String[] madeNames = new File(made, TABLES).list();
        System.out.println("OBSERVED the directory of the three tasks holds " + (madeNames == null ? 0 : madeNames.length) + " files; the reports directory "
                + (new File(made, REPORTS).isDirectory() ? "holds " + new File(made, REPORTS).list().length : "is absent"));
        //the report of a task for a jar whose MakeNull writes none: the cases need one to take away or to change
        final String okReport = "outcome\tok\nsamples_per_cell\t4\ncriteria_passed_by\tnone\n";
        //a fourth task, and an older run with another prefix, one criterion and the seed 7, each in a copy
        final File made4 = caseOf("made-four-tasks", made, null);
        final Run task4 = makeNull(made4, PREFIX, 4, CRITS);
        final File madeOld = caseOf("made-with-an-older-run", made, null);
        final Run older = makeNull(madeOld, OLD, 7, "MSER");
        check("null-tasks", "a fourth task and an older run with another prefix end with exit 0", () ->
                !task4.timedOut && task4.exit == 0 && !older.timedOut && older.exit == 0 ? null : task4.ending() + " and " + older.ending());

        System.out.println("== 2. A complete directory ==");
        final File complete = caseOf("complete", made, null);
        final Run c2 = ipn(jar, complete, "two", false);
        completeOutputs = new File(work, "complete-outputs");
        copyTree(c2.outDir, completeOutputs);
        observed(c2, "the two arguments of before");
        averaged(c2, complete, "the three seeds", PREFIX);
        asReference(c2, complete, "two");
        check(c2.label, "standard output says how many files were taken for each label and for which seeds, lists the 27 names it passed by, and says that the number and the prefix of the tasks were not given", () -> {
            int taken = 0, passed = 0;
            for (String s : c2.stdout.split("\n")) {
                if (s.matches("taken for EXPR_(MSER|FEAT|MAXTF)_(MEDIAN|HALFIQR): 3 files, seeds 1-3")) taken++;
                if (s.startsWith("passed by: ") && s.endsWith(" (the name holds no table label)")) passed++;
            }
            if (taken != 6 || passed != 27) return taken + " lines of files taken, " + passed + " names passed by";
            return c2.stdout.contains("\nthe number of null tasks was not given (-tasks): ") && c2.stdout.contains("\nthe prefix of the null tasks was not given (-prefix): ")
                    && c2.stdout.contains("\nredraw reports in " + REPORTS + ": 3 seeds, each with outcome ok") ? null : "a line is missing";
        });
        final Run c3 = observed(ipn(jar, complete, "debug", false, "y"), "the two arguments and the debug flag");
        averaged(c3, complete, "the three seeds", PREFIX);
        sameFiles(c3, c2, "with the debug flag as the third argument the files are those of the two-argument form");
        final Run cf = full(complete);
        averaged(cf, complete, "the three seeds", PREFIX);
        asReference(cf, complete, "full");
        check(cf.label, "standard output does not say that the number or the prefix of the tasks was not given", () ->
                cf.exit == 0 && !cf.stdout.contains("was not given") ? null : "it says so, or the run failed");
        final Run cOrder = observed(ipn(jar, complete, "options-turned", false, "n", "-tasks", "3", "-prefix", PREFIX), "the debug flag, then -tasks 3 and -prefix");
        sameFiles(cOrder, c2, "with the debug flag and the two options in the other order the files are those of the two-argument form");
        final Run cPrefix = observed(ipn(jar, complete, "prefix-only", false, "-prefix", PREFIX), "-prefix alone");
        sameFiles(cPrefix, c2, "with -prefix alone the files are those of the two-argument form");
        final Run cTasks = observed(ipn(jar, complete, "tasks-only", false, "-tasks", "3"), "-tasks 3 alone");
        sameFiles(cTasks, c2, "with -tasks alone the files are those of the two-argument form");
        final Run cJri = observed(ipn(jar, complete, "with-jri-jar", true, FULL), "-prefix and -tasks 3, JRI.jar on the class path and an empty library path");
        sameFiles(cJri, c2, "with JRI.jar on the class path and no JRI library to load the files are those of the two-argument form");
        //tables of before the redraw reports: no directory beside the tables
        final File noReports = caseOf("no-reports-directory", made, (t, r) -> {
            if (r.isDirectory()) for (File f : r.listFiles()) f.delete();
            r.delete();
        });
        final Run nr = two(noReports);
        averaged(nr, noReports, "the three seeds", PREFIX);
        check(nr.label, "standard output says that there is no reports directory and that no report was read", () ->
                nr.stdout.contains("\nredraw reports: there is no directory " + REPORTS + ", so no report was read\n") ? null : "no such line");
        //the directory of the reports is there and empty: the 2022 jar makes it and writes no report
        final File emptyReports = caseOf("empty-reports-directory", made, (t, r) -> {
            r.mkdirs();
            for (File f : r.listFiles()) f.delete();
        });
        final Run er = two(emptyReports);
        averaged(er, emptyReports, "the three seeds", PREFIX);
        check(er.label, "standard output says that no redraw report was found, and does not say that seeds have the outcome ok", () ->
                er.stdout.contains("\nredraw reports: no redraw report was found in " + REPORTS + "; passed by 0 names\n") && !er.stdout.contains("each with outcome ok") ? null : "no such line, or the other one");
        final Run nrFull = full(noReports);
        incomplete(nrFull, 1, "[1] there is no redraw report for the tasks 1-3 of 3 in " + REPORTS);

        System.out.println("== 3. The redraw reports ==");
        final File reportMissing = caseOf("report-of-task-2-missing", made, (t, r) -> new File(r, report(PREFIX, 2, CRITS)).delete());
        incomplete(full(reportMissing), 1, "[1] there is no redraw report for task 2 of 3 in " + REPORTS);
        incomplete(two(reportMissing), 1, "[1] there is no redraw report for seed 2, which has tables, in " + REPORTS + ", where other seeds have one");
        final File reportFailed = caseOf("report-of-task-2-says-failed", made, (t, r) -> {
            r.mkdirs();
            write(new File(r, report(PREFIX, 2, CRITS)), "outcome\tfailed\nsamples_per_cell\t4\n");
        });
        String saysFailed = "[1] the redraw report of seed 2 does not say outcome ok: the first line of " + report(PREFIX, 2, CRITS) + " is 'outcome failed'";
        incomplete(full(reportFailed), 1, saysFailed);
        incomplete(two(reportFailed), 1, saysFailed);
        final Run failedJri = observed(ipn(jar, reportFailed, "with-jri-jar", true, FULL), "-prefix and -tasks 3, JRI.jar on the class path and an empty library path");
        incomplete(failedJri, 1, saysFailed);
        final File reportEmpty = caseOf("report-of-task-2-is-empty", made, (t, r) -> {
            r.mkdirs();
            write(new File(r, report(PREFIX, 2, CRITS)), "");
        });
        incomplete(full(reportEmpty), 1, "[1] the redraw report of seed 2 does not say outcome ok: the first line of " + report(PREFIX, 2, CRITS) + " is missing");
        final File twoReports = caseOf("two-reports-for-task-2", made, (t, r) -> {
            r.mkdirs();
            //made as the others were, so that the second report is the one thing that is wrong
            File first = new File(r, report(PREFIX, 2, CRITS));
            write(new File(r, report(PREFIX, 2, "MSER")), first.isFile() ? read(first) : okReport);
        });
        incomplete(full(twoReports), 1, "[1] there are 2 redraw reports for task 2: ");
        //a semicolon in what a report says: in the failure line it is a comma, so that the line keeps its nine fields
        final File semicolon = caseOf("report-with-a-semicolon-in-its-first-line", made, (t, r) -> {
            r.mkdirs();
            write(new File(r, report(PREFIX, 2, CRITS)), "outcome\tfailed; and more\n");
        });
        final Run semicolonRun = full(semicolon);
        incomplete(semicolonRun, 1, "[1] the redraw report of seed 2 does not say outcome ok: the first line of " + report(PREFIX, 2, CRITS) + " is 'outcome failed, and more'");
        check(semicolonRun.label, "standard output has the first line of the report with its semicolon, and the failure line has a comma there", () ->
                semicolonRun.stdout.contains(" is 'outcome failed; and more'\n") && semicolonRun.line() != null && !fields(semicolonRun.line())[3].contains(";") ? null : "not so");
        //A report of another run, whose whole prefix is a start of the prefix of the null tasks and
        //whose criteria are written as a digest. It is not a shortened report of these tasks: its
        //name is far from the longest a file system takes.
        final String foreign = "fx_nulls_abs000_redraws_30criteria-0123456789abcdef_2.txt";
        final File foreignKilled = caseOf("report-of-another-run-and-task-2-left-no-report", made, (t, r) -> {
            r.mkdirs();
            new File(r, report(PREFIX, 2, CRITS)).delete();
            write(new File(r, foreign), okReport);
        });
        final Run foreignKilledRun = full(foreignKilled);
        incomplete(foreignKilledRun, 1, "[1] there is no redraw report for task 2 of 3 in " + REPORTS);
        check(foreignKilledRun.label, "standard output lists the report of the other run as passed by among the reports", () ->
                foreignKilledRun.stdout.contains("\npassed by among the reports: " + foreign + " (the name does not start with " + PREFIX + "_)\n") ? null : "no such line");
        final File foreignComplete = caseOf("report-of-another-run-beside-a-complete-set", made, (t, r) -> {
            r.mkdirs();
            write(new File(r, foreign), okReport);
        });
        final Run foreignCompleteRun = full(foreignComplete);
        averaged(foreignCompleteRun, foreignComplete, "the three seeds", PREFIX);
        sameFiles(foreignCompleteRun, c2, "the files are those of the complete directory: the report of the other run is passed by");
        //The tasks ended and left their reports, and the tables of one seed are not here.
        final File tablesLost = caseOf("tables-of-seed-3-lost", made, (t, r) -> {
            for (File f : t.listFiles()) if (f.getName().startsWith(PREFIX + "_3_")) f.delete();
        });
        incomplete(two(tablesLost), 1, "[1] there is no table for seed 3, which has a redraw report in " + REPORTS);
        incomplete(observed(ipn(jar, tablesLost, "prefix-only", false, "-prefix", PREFIX), "-prefix alone"), 1, "[1] there is no table for seed 3, which has a redraw report in " + REPORTS);
        incomplete(full(tablesLost), 3, "[1] there is no table of MSER for task 3 of 3", "[2] there is no table of MAXTF for task 3 of 3", "[3] there is no table of FEAT for task 3 of 3");
        final File reportsIsFile = caseOf("reports-directory-is-a-file", made, (t, r) -> {
            if (r.isDirectory()) for (File f : r.listFiles()) f.delete();
            r.delete();
            write(r, "not a directory\n");
        });
        incomplete(two(reportsIsFile), 1, "[1] the directory of the redraw reports cannot be read: " + REPORTS);
        //a task that the scheduler killed before it wrote anything
        final File taskGone = caseOf("task-2-left-nothing", made, (t, r) -> {
            for (File f : t.listFiles()) if (f.getName().startsWith(PREFIX + "_2_")) f.delete();
            if (r.isDirectory()) for (File f : r.listFiles()) if (f.getName().startsWith(PREFIX + "_2_")) f.delete();
        });
        incomplete(full(taskGone), 4, "[1] there is no redraw report for task 2 of 3 in " + REPORTS, "[2] there is no table of MSER for task 2 of 3",
                "[3] there is no table of MAXTF for task 2 of 3", "[4] there is no table of FEAT for task 2 of 3");
        final Run goneTwo = two(taskGone);
        averaged(goneTwo, taskGone, "the two seeds that are left: without the number of tasks the missing one cannot be seen", PREFIX);
        check(goneTwo.label, "standard output says that the number of tasks was not given and that a task that left nothing cannot be seen", () ->
                goneTwo.stdout.contains("\nthe number of null tasks was not given (-tasks): a task that left neither a table nor a redraw report cannot be seen\n") ? null : "no such line");
        //a task that failed for real: a directory sits at the name of one of its tables
        final File failedTask = caseOf("task-2-failed-at-a-table", made, (t, r) -> {
            for (File f : t.listFiles()) if (f.getName().startsWith(PREFIX + "_2_")) f.delete();
            if (r.isDirectory()) for (File f : r.listFiles()) if (f.getName().startsWith(PREFIX + "_2_")) f.delete();
            if (!new File(t, table(PREFIX, 2, 1, "halfIQR")).mkdir()) throw new IllegalStateException("cannot create the directory");
        });
        final Run failedRun = makeNull(failedTask, PREFIX, 2, CRITS);
        new File(failedTask, TABLES + "/" + table(PREFIX, 2, 1, "halfIQR")).delete();
        final String[] left = new File(failedTask, TABLES).list();
        int leftOfTwo = 0;
        for (String n : left) if (n.startsWith(PREFIX + "_2_")) leftOfTwo++;
        System.out.println("OBSERVED a MakeNull task with a directory at the name of its halfIQR table of feat: " + failedRun.ending() + "; files of the task among the tables " + leftOfTwo
                + "; first line of its report: " + (new File(failedTask, REPORTS + "/" + report(PREFIX, 2, CRITS)).isFile() ? read(new File(failedTask, REPORTS + "/" + report(PREFIX, 2, CRITS))).split("\n")[0].replace('\t', ' ') : "no report"));
        check("task-2-failed-at-a-table", "the MakeNull task ends with status 3 and leaves a report with the first line outcome failed", () -> {
            File f = new File(failedTask, REPORTS + "/" + report(PREFIX, 2, CRITS));
            return !failedRun.timedOut && failedRun.exit == 3 && f.isFile() && read(f).startsWith("outcome\tfailed\n") ? null : failedRun.ending() + ", report " + (f.isFile() ? read(f).split("\n")[0] : "absent");
        });
        for (final Run r : new Run[]{full(failedTask), two(failedTask)}) {
            refused(r, "null tables", "the redraw report of seed 2 does not say outcome ok", "there is no halfIQR table of FEAT for seed 2, which has a median table");
        }

        //A prefix so long that MakeNull shortens the names of its reports and cuts the prefix in
        //them: the reports do not start with the prefix of the null tasks, and are still theirs.
        final StringBuilder longName = new StringBuilder("long");
        while (longName.length() < 212) longName.append("_prefix");
        final String longPrefix = longName.substring(0, 212) + "_";
        final File longMade = new File(work, "made-with-a-long-prefix");
        if (!new File(longMade, TABLES).mkdirs()) throw new IllegalStateException("cannot create " + longMade);
        final Run[] longTasks = {makeNull(longMade, longPrefix, 1, "MSER_FEMR_feat_MAXTF"), makeNull(longMade, longPrefix, 2, "MSER_FEMR_feat_MAXTF")};
        final String[] longReports = new File(longMade, REPORTS).isDirectory() ? new File(longMade, REPORTS).list() : new String[0];
        Arrays.sort(longReports);
        System.out.println("OBSERVED two MakeNull tasks with a prefix of 213 bytes and four criteria: " + longTasks[0].ending() + " and " + longTasks[1].ending() + "; reports " + longReports.length
                + "; reports whose name starts with the prefix " + count(longReports, longPrefix + "_") + "; with the criteria written as a digest " + countMatching(longReports, ".*_redraws_4criteria-[0-9a-f]{16}_[12]\\.txt"));
        check("long-prefix", "two MakeNull tasks with a prefix of 213 bytes end with exit 0 and leave two reports whose names are shortened and do not start with the prefix", () ->
                longTasks[0].exit == 0 && longTasks[1].exit == 0 && longReports.length == 2 && count(longReports, longPrefix + "_") == 0
                        && countMatching(longReports, ".*_redraws_4criteria-[0-9a-f]{16}_[12]\\.txt") == 2 ? null : Arrays.asList(longReports).toString());
        final File longCase = caseOf("long-prefix", longMade, null);
        final Run longRun = observed(ipn(jar, longCase, "full", false, "-prefix", longPrefix, "-tasks", "2"), "-prefix and -tasks 2");
        check(longRun.label, "the run ends with exit 0, writes the two files of each of the four criteria, and says that it read the reports of two seeds", () ->
                !longRun.timedOut && longRun.exit == 0 && longRun.files.size() == 8 && longRun.errLines().length == 0
                        && longRun.stdout.contains("\nredraw reports in " + REPORTS + ": 2 seeds, each with outcome ok; passed by 0 names\n") ? null : longRun.ending() + ", files " + longRun.files.size());
        final File longFailed = caseOf("long-prefix-and-a-report-says-failed", longMade, (t, r) -> {
            if (longReports.length == 2) write(new File(r, longReports[1]), "outcome\tfailed\n");
        });
        final Run longFailedRun = observed(ipn(jar, longFailed, "full", false, "-prefix", longPrefix, "-tasks", "2"), "-prefix and -tasks 2");
        incomplete(longFailedRun, 1, "[1] the redraw report of seed 2 does not say outcome ok: the first line of ");

        System.out.println("== 4. A table without its partner ==");
        final File medianOnly = caseOf("median-without-halfIQR", made, (t, r) -> new File(t, table(PREFIX, 2, 0, "halfIQR")).delete());
        for (final Run r : new Run[]{full(medianOnly), two(medianOnly)})
            incomplete(r, 1, "[1] there is no halfIQR table of MSER for seed 2, which has a median table");
        final File iqrOnly = caseOf("halfIQR-without-median", made, (t, r) -> new File(t, table(PREFIX, 2, 1, "median")).delete());
        for (final Run r : new Run[]{full(iqrOnly), two(iqrOnly)})
            incomplete(r, 1, "[1] there is no median table of FEAT for seed 2, which has a halfIQR table");
        final File bothGone = caseOf("both-tables-of-one-criterion-missing", made, (t, r) -> {
            new File(t, table(PREFIX, 3, 2, "median")).delete();
            new File(t, table(PREFIX, 3, 2, "halfIQR")).delete();
        });
        incomplete(full(bothGone), 1, "[1] there is no table of MAXTF for task 3 of 3");

        System.out.println("== 5. A seed above the number of tasks ==");
        final File four = caseOf("four-tasks", made4, null);
        final Run fourOfThree = full(four);
        incomplete(fourOfThree, 4, "[1] there is a redraw report of seed 4, which is not one of the 3 tasks: ", "[2] there are tables of MSER for seed 4, which is not among the 3 tasks",
                "[3] there are tables of MAXTF for seed 4, which is not among the 3 tasks", "[4] there are tables of FEAT for seed 4, which is not among the 3 tasks");
        final Run fourOfFour = observed(ipn(jar, four, "tasks-4", false, "-prefix", PREFIX, "-tasks", "4"), "-prefix and -tasks 4");
        averaged(fourOfFour, four, "the four seeds", PREFIX);
        final Run fourTwo = two(four);
        averaged(fourTwo, four, "the four seeds", PREFIX);
        final Run fourOfFive = observed(ipn(jar, four, "tasks-5", false, "-prefix", PREFIX, "-tasks", "5"), "-prefix and -tasks 5");
        incomplete(fourOfFive, 4, "[1] there is no redraw report for task 5 of 5 in " + REPORTS, "there is no table of MSER for task 5 of 5");

        System.out.println("== 6. Names that are not tables of the null tasks ==");
        final String aMedian = table(PREFIX, 2, 0, "median");
        final File bak = caseOf("copy-that-ends-in-bak", made, (t, r) -> Files.copy(new File(t, aMedian).toPath(), new File(t, aMedian + ".bak").toPath()));
        for (final Run r : new Run[]{full(bak), two(bak)}) {
            averaged(r, bak, "the three seeds", PREFIX);
            sameFiles(r, c2, "the files are those of the complete directory");
            passedBy(r, aMedian + ".bak", "the name does not end in .txt");
        }
        final String[] editors = {aMedian + "~", "." + aMedian + ".swp", "#" + aMedian + "#"};
        final File editor = caseOf("leftovers-of-an-editor", made, (t, r) -> {
            for (String n : editors) Files.copy(new File(t, aMedian).toPath(), new File(t, n).toPath());
        });
        for (final Run r : new Run[]{full(editor), two(editor)}) {
            sameFiles(r, c2, "the files are those of the complete directory");
            for (String n : editors) passedBy(r, n, "the name does not end in .txt");
        }
        //an older run: a prefix of its own, one criterion, the seed 7, with its report
        final File old = caseOf("older-run-with-another-prefix", madeOld, null);
        final Run oldFull = full(old);
        averaged(oldFull, old, "the three seeds of the null tasks", PREFIX);
        sameFiles(oldFull, c2, "the files are those of the complete directory: the tables of the older run are not in the averages");
        passedBy(oldFull, table(OLD, 7, 0, "median"), "the name does not start with " + PREFIX + "_");
        passedBy(oldFull, table(OLD, 7, 0, "halfIQR"), "the name does not start with " + PREFIX + "_");
        check(oldFull.label, "standard output lists the report of the older run as passed by among the reports", () ->
                oldFull.stdout.contains("\npassed by among the reports: " + report(OLD, 7, "MSER") + " (the name does not start with " + PREFIX + "_)\n") ? null : "no such line");
        final Run oldTwo = two(old);
        averaged(oldTwo, old, "the tables of both prefixes: with the two arguments of before the tables of the older run are still taken, four for MSER", PREFIX, OLD);
        check(oldTwo.label, "the two files of MSER are not those of the complete directory, the other four are", () -> {
            for (String n : oldTwo.files) {
                boolean same = Arrays.equals(Files.readAllBytes(new File(oldTwo.outDir, n).toPath()), Files.readAllBytes(new File(completeOutputs, n).toPath()));
                if (same == n.contains("MSER")) return n + (same ? " is the same" : " differs");
            }
            return oldTwo.files.size() == 6 ? null : oldTwo.files.toString();
        });
        final Run oldPrefix = observed(ipn(jar, old, "prefix-only", false, "-prefix", PREFIX), "-prefix alone");
        sameFiles(oldPrefix, c2, "with -prefix alone the tables of the older run are passed by and the files are those of the complete directory");
        final Run oldTasks = observed(ipn(jar, old, "tasks-only", false, "-tasks", "3"), "-tasks 3 alone");
        incomplete(oldTasks, 2, "[1] there is a redraw report of seed 7, which is not one of the 3 tasks: ", "[2] there are tables of MSER for seed 7, which is not among the 3 tasks");
        //a copy made by a file manager: the name of a table with something after the seed
        final String aCopy = aMedian.replace(".txt", " copy.txt");
        final File copy = caseOf("copy-with-a-name-that-has-no-seed", made, (t, r) -> Files.copy(new File(t, aMedian).toPath(), new File(t, aCopy).toPath()));
        for (final Run r : new Run[]{full(copy), two(copy)})
            incomplete(r, 1, "[1] the seed of the table " + aCopy + " cannot be read: its name does not end in EXPR_MSER_MEDIAN, an underscore, the seed and .txt");
        //a second file for one seed: the copy a file system makes beside a file, whose name starts with ._
        final File twin = caseOf("second-table-for-one-seed", made, (t, r) -> Files.copy(new File(t, aMedian).toPath(), new File(t, "._" + aMedian).toPath()));
        final Run twinFull = full(twin);
        sameFiles(twinFull, c2, "with the prefix given the second file is passed by and the files are those of the complete directory");
        passedBy(twinFull, "._" + aMedian, "the name does not start with " + PREFIX + "_");
        incomplete(two(twin), 1, "[1] there are 2 median tables of MSER for seed 2: ");

        System.out.println("== 6b. A table label inside the prefix of the null tasks ==");
        //MAKflow builds the prefix from the name of the data file. A data file named
        //expr_feat_median_study.txt gives every file of the null tasks the label of a vector
        //criterion at its start, and one named expr_MSER_median_study.txt that of a table over
        //both sizes. The directories are the made one with every file renamed.
        for (final String inPrefix : new String[]{"expr_feat_median_study", "expr_MSER_median_study"}) {
            final String labelled = inPrefix + "_nulls_abs000_g3_6_e3_6_n4_";
            final File d = caseOf("label-in-the-prefix-" + inPrefix, made, (t, r) -> {
                for (File dir : new File[]{t, r})
                    if (dir.isDirectory()) for (File f : dir.listFiles())
                        if (f.getName().startsWith(PREFIX + "_") && !f.renameTo(new File(dir, labelled + f.getName().substring(PREFIX.length())))) throw new IllegalStateException("cannot rename " + f);
            });
            final Run withPrefix = observed(ipn(jar, d, "full", false, "-prefix", labelled, "-tasks", "3"), "-prefix and -tasks 3");
            averaged(withPrefix, d, "the three seeds", labelled);
            final Run prefixOnly = observed(ipn(jar, d, "prefix-only", false, "-prefix", labelled), "-prefix alone");
            averaged(prefixOnly, d, "the three seeds", labelled);
            final Run without = two(d);
            refused(without, "null tables", "holds more than one table label");
        }

        System.out.println("== 7. A file that is not a table under the name of a table ==");
        final File text = caseOf("text-under-the-name-of-a-table", made, (t, r) -> write(new File(t, aMedian), "this is not a table\nat all\n"));
        for (final Run r : new Run[]{full(text), two(text)})
            incomplete(r, 1, "[1] the table " + aMedian + " ");
        final String aVector = table(PREFIX, 2, 1, "median");
        final String[][] cellsWrong = {{"a-word-in-a-cell", "NA"}, {"NaN-in-a-cell", "NaN"}, {"Infinity-in-a-cell", "Infinity"}};
        for (final String[] cw : cellsWrong) {
            final File d = caseOf(cw[0], made, (t, r) -> {
                String[] lines = read(new File(t, aMedian)).split("\n");
                String[] row = lines[2].split("\t", -1);
                row[2] = cw[1];
                lines[2] = String.join("\t", row);
                write(new File(t, aMedian), String.join("\n", lines) + "\n");
            });
            for (final Run r : new Run[]{full(d), two(d)})
                incomplete(r, 1, "[1] the table " + aMedian + " holds a cell that is not a finite number, in row 3, column 3 of what is read");
        }
        final File vectorWord = caseOf("a-word-in-a-vector", made, (t, r) -> {
            String[] lines = read(new File(t, aVector)).split("\n");
            String[] row = lines[1].split("\t", -1);
            row[1] = "none";
            lines[1] = String.join("\t", row);
            write(new File(t, aVector), String.join("\n", lines) + "\n");
        });
        incomplete(full(vectorWord), 1, "[1] the table " + aVector + " holds a cell that is not a finite number, in row 2, column 2 of what is read");
        //a vector has two rows: a file under the label of a vector criterion with another number is refused
        final File vectorRows = caseOf("a-vector-with-three-rows", made, (t, r) -> {
            String s = read(new File(t, aVector));
            write(new File(t, aVector), s + s.split("\n")[1] + "\n");
        });
        for (final Run r : new Run[]{full(vectorRows), two(vectorRows)})
            incomplete(r, 1, "[1] the table " + aVector + " has 3 rows where a table under the label of a vector criterion has two, a row of sizes and a row of values");
        final File vectorOneRow = caseOf("a-vector-with-one-row", made, (t, r) -> write(new File(t, aVector), read(new File(t, aVector)).split("\n")[0] + "\n"));
        incomplete(full(vectorOneRow), 1, "[1] the table " + aVector + " has 1 row where a table under the label of a vector criterion has two, a row of sizes and a row of values");
        //two tasks, and the two tables of MSER of the second have a row less: two tables of each size, so no sizes are those of most
        final String anIqr = table(PREFIX, 2, 0, "halfIQR");
        final File tie = caseOf("as-many-tables-of-one-size-as-of-another", made, (t, r) -> {
            for (File f : t.listFiles()) if (f.getName().startsWith(PREFIX + "_3_")) f.delete();
            if (r.isDirectory()) for (File f : r.listFiles()) if (f.getName().startsWith(PREFIX + "_3_")) f.delete();
            for (String n : new String[]{aMedian, anIqr}) {
                String[] lines = read(new File(t, n)).split("\n");
                write(new File(t, n), String.join("\n", Arrays.copyOf(lines, lines.length - 1)) + "\n");
            }
        });
        final Run tieRun = observed(ipn(jar, tie, "tasks-2", false, "-prefix", PREFIX, "-tasks", "2"), "-prefix and -tasks 2");
        incomplete(tieRun, 1, "[1] the tables of MSER do not have the same sizes, and no sizes are those of more than half of them: ", " differ");
        check(tieRun.label, "the reason does not say that most tables have one of the sizes", () ->
                tieRun.line() != null && !tieRun.line().contains("most") ? null : "it says most, or there is no line");
        final File shorter = caseOf("a-table-with-a-row-less", made, (t, r) -> {
            String[] lines = read(new File(t, aMedian)).split("\n");
            write(new File(t, aMedian), String.join("\n", Arrays.copyOf(lines, lines.length - 1)) + "\n");
        });
        for (final Run r : new Run[]{full(shorter), two(shorter)})
            incomplete(r, 1, "[1] the table " + aMedian + " has other sizes than most tables of MSER, such as ");
        final File otherSizes = caseOf("a-table-of-other-gene-sizes", made, (t, r) -> {
            String[] lines = read(new File(t, aMedian)).split("\n");
            lines[lines.length - 1] = "7" + lines[lines.length - 1].substring(lines[lines.length - 1].indexOf('\t'));
            write(new File(t, aMedian), String.join("\n", lines) + "\n");
        });
        incomplete(full(otherSizes), 1, "[1] the table " + aMedian + " has other sizes than most tables of MSER, such as ");
        final File empty = caseOf("an-empty-file-under-the-name-of-a-table", made, (t, r) -> write(new File(t, aMedian), ""));
        incomplete(full(empty), 1, "[1] the table " + aMedian + " ");
        final File dirAt = caseOf("a-directory-under-the-name-of-a-table", made, (t, r) -> {
            new File(t, aMedian).delete();
            if (!new File(t, aMedian).mkdir()) throw new IllegalStateException("cannot create the directory");
        });
        incomplete(full(dirAt), 1, "[1] the table " + aMedian + " ");
        final File locked = caseOf("a-table-that-cannot-be-read", made, (t, r) -> new File(t, aMedian).setReadable(false, false));
        final Run lockedRun = full(locked);
        new File(locked, TABLES + "/" + aMedian).setReadable(true, true);
        incomplete(lockedRun, 1, "[1] the table " + aMedian + " ");
        //several things at once: the line names all of them
        final File several = caseOf("several-things-at-once", made, (t, r) -> {
            r.mkdirs();
            write(new File(r, report(PREFIX, 1, CRITS)), "outcome\tfailed\n");
            new File(t, table(PREFIX, 2, 0, "halfIQR")).delete();
            write(new File(t, table(PREFIX, 3, 2, "median")), "no table; and a semicolon\n");
            Files.copy(new File(t, aVector).toPath(), new File(t, aVector + ".bak").toPath());
        });
        final Run severalRun = full(several);
        check(severalRun.label, "standard output of the refused run says what was taken for each label and lists the copy that ends in .bak as passed by", () -> {
            int taken = 0;
            for (String s : severalRun.stdout.split("\n")) if (s.matches("taken for EXPR_(MSER|FEAT|MAXTF)_(MEDIAN|HALFIQR): [23] files, seeds .*")) taken++;
            return taken == 6 && severalRun.stdout.contains("\npassed by: " + aVector + ".bak (the name does not end in .txt)\n") ? null : taken + " lines of files taken, or no line for the copy";
        });
        incomplete(severalRun, 3, "[1] the redraw report of seed 1 does not say outcome ok: ", "[2] there is no halfIQR table of MSER for seed 2, which has a median table",
                "[3] the table " + table(PREFIX, 3, 2, "median") + " ");

        System.out.println("== 7b. Tables of the chunked path of MakeNull ==");
        //The chunked path writes the tables of the unchunked path (issues 75, 76, 96 and 100):
        //for a vector criterion a vector of two rows, under the name without the abs setting.
        //A complete chunked directory with an ordinary and a vector criterion is averaged.
        final File chunkedMade = new File(work, "made-chunked");
        if (!new File(chunkedMade, TABLES).mkdirs()) throw new IllegalStateException("cannot create " + chunkedMade);
        final Run[] chunkedTasks = new Run[3];
        for (int seed = 1; seed <= 3; seed++) chunkedTasks[seed - 1] = makeNull(chunkedMade, PREFIX, seed, "MSER_MAXTF", "-chunked", "T");
        final File chunkedVector = new File(chunkedMade, TABLES + "/" + table(PREFIX, 1, 2, "median"));
        final int chunkedRows = chunkedVector.isFile() ? read(chunkedVector).split("\n").length : 0;
        System.out.println("OBSERVED three chunked MakeNull tasks with MSER and MAXTF: " + chunkedTasks[0].ending() + ", " + chunkedTasks[1].ending() + ", " + chunkedTasks[2].ending()
                + "; rows of the median table of MAXTF of the first task, under the name of a vector table: " + chunkedRows);
        check("chunked-tables", "three chunked MakeNull tasks with MSER and MAXTF end with exit 0, and their median table of MAXTF is a vector of two rows under the name without the abs setting", () ->
                chunkedTasks[0].exit == 0 && chunkedTasks[1].exit == 0 && chunkedTasks[2].exit == 0 && chunkedRows == 2 ? null : chunkedRows + " rows");
        final File chunked = caseOf("chunked-tables", chunkedMade, null);
        for (final Run r : new Run[]{two(chunked), full(chunked)}) {
            check(r.label, "the run ends by itself with exit 0 and nothing on standard error, and writes the two files of MSER and of MAXTF", () -> {
                if (r.timedOut || r.exit != 0) return r.ending();
                if (r.errLines().length != 0) return r.errLines().length + " lines on standard error: " + r.errLines()[0];
                List<String> owed = new ArrayList<String>();
                for (int c : new int[]{0, 2}) for (String k : KINDS) owed.add(PREFIX + OUT[c] + "_" + k + "_raw.txt");
                java.util.Collections.sort(owed);
                return r.files.equals(owed) ? null : r.files.toString();
            });
            check(r.label, "each file holds, cell for cell, the average worked out here over the tables of the three chunked tasks, added in the order of the directory listing; the input directories are unchanged", () -> {
                if (!r.inputUnchanged) return "the input changed";
                for (int c : new int[]{0, 2})
                    for (String k : KINDS) {
                        File f = new File(r.outDir, PREFIX + OUT[c] + "_" + k + "_raw.txt");
                        if (!f.isFile()) return f.getName() + " is missing";
                        double[][] got = cells(f), want = average(new File(chunked, TABLES), new String[]{PREFIX}, c, k);
                        if (want == null || got.length != want.length) return f.getName() + " has " + got.length + " rows";
                        for (int i = 0; i < want.length; i++) {
                            if (got[i].length != want[i].length) return f.getName() + ": row " + (i + 1) + " has " + got[i].length + " cells";
                            for (int j = 0; j < want[i].length; j++)
                                if (Double.doubleToLongBits(got[i][j]) != Double.doubleToLongBits(want[i][j])) return f.getName() + ": row " + (i + 1) + ", cell " + (j + 1) + " is " + got[i][j] + ", not " + want[i][j];
                        }
                    }
                return null;
            });
        }
        //An older chunked directory. Before issue 76 the chunked path wrote, under the label of
        //a vector criterion and with the abs setting in the name, a table over both sizes. Such
        //a table is not a vector, and a directory that holds one is refused as before. The
        //tables are put into that form here, so that the case does not need an older jar: the
        //table of MSER of each task, which has a row for each experiment size, stands under the
        //older name of the table of MAXTF, and the vector of now is taken away.
        final File olderChunked = caseOf("older-chunked-tables", chunkedMade, (t, r) -> {
            for (int seed = 1; seed <= 3; seed++)
                for (String kind : new String[]{"median", "halfIQR", "mean", "sd"}) {
                    new File(t, table(PREFIX, seed, 2, kind)).delete();
                    Files.copy(new File(t, table(PREFIX, seed, 0, kind)).toPath(), new File(t, PREFIX + "_" + seed + "_abs000_expr_MAXTF_" + kind + "_" + seed + ".txt").toPath(), StandardCopyOption.REPLACE_EXISTING);
                }
        });
        for (final Run r : new Run[]{two(olderChunked), full(olderChunked)})
            incomplete(r, 6, "[1] the table ", "_abs000_expr_MAXTF_median_", " has 5 rows where a table under the label of a vector criterion has two, a row of sizes and a row of values",
                    "_abs000_expr_MAXTF_halfIQR_");
        //Chunked tasks with ordinary criteria only, and no vector criterion anywhere in -crits:
        //tables over both sizes under the labels of such tables. The files are those the
        //reference jar writes from the same directory. What the chunked tables hold is judged
        //in ../issue75_chunked_tables, so the averages of the test are not used here.
        final File chunkedOrdinaryMade = new File(work, "made-chunked-ordinary");
        if (!new File(chunkedOrdinaryMade, TABLES).mkdirs()) throw new IllegalStateException("cannot create " + chunkedOrdinaryMade);
        final Run[] ordinaryTasks = new Run[3];
        for (int seed = 1; seed <= 3; seed++) ordinaryTasks[seed - 1] = makeNull(chunkedOrdinaryMade, PREFIX, seed, "MSER_FEMR", "-chunked", "T");
        check("chunked-ordinary-tables", "three chunked MakeNull tasks with MSER and FEMR end with exit 0", () ->
                ordinaryTasks[0].exit == 0 && ordinaryTasks[1].exit == 0 && ordinaryTasks[2].exit == 0 ? null : ordinaryTasks[0].ending() + ", " + ordinaryTasks[1].ending() + ", " + ordinaryTasks[2].ending());
        final File chunkedOrdinary = caseOf("chunked-ordinary-tables", chunkedOrdinaryMade, null);
        int chunkedTag = 0;
        for (final Run r : new Run[]{two(chunkedOrdinary), full(chunkedOrdinary)}) {
            check(r.label, "the run ends by itself with exit 0 and nothing on standard error, and writes the two files of MSER and of FEMR", () ->
                    !r.timedOut && r.exit == 0 && r.errLines().length == 0 && r.files.size() == 4 && r.inputUnchanged ? null : r.ending() + ", files " + r.files);
            asReference(r, chunkedOrdinary, "chunked-" + (chunkedTag++));
        }

        System.out.println("== 8. The directory and the arguments ==");
        final File emptyDir = caseOf("empty-directory", made, (t, r) -> {
            for (File f : t.listFiles()) f.delete();
            if (r.isDirectory()) for (File f : r.listFiles()) f.delete();
        });
        incomplete(two(emptyDir), 1, "[1] the directory holds no null table");
        incomplete(full(emptyDir), 2, "[1] the directory holds no null table whose name starts with " + PREFIX + "_", "[2] there is no redraw report for the tasks 1-3 of 3 in " + REPORTS);
        //the tables of another prefix only: nothing is taken, and every name is listed with the reason
        final File otherPrefix = caseOf("tables-of-another-prefix-only", made, null);
        final Run otherPrefixRun = observed(ipn(jar, otherPrefix, "another-prefix", false, "-prefix", "another_prefix"), "-prefix with another prefix");
        incomplete(otherPrefixRun, 1, "[1] the directory holds no null table whose name starts with another_prefix_");
        check(otherPrefixRun.label, "standard output of the refused run lists all 45 names of the directory as passed by, each because it does not start with the prefix, and the three reports", () -> {
            int names = 0, reportNames = 0;
            for (String s : otherPrefixRun.stdout.split("\n")) {
                if (s.startsWith("passed by: " + PREFIX + "_") && s.endsWith(" (the name does not start with another_prefix_)")) names++;
                if (s.startsWith("passed by among the reports: " + PREFIX + "_") && s.endsWith(" (the name does not start with another_prefix_)")) reportNames++;
            }
            return names == 45 && reportNames == 3 && ("\n" + otherPrefixRun.stdout).contains("\npassed by in " + TABLES + ": 45 names\n") ? null : names + " names and " + reportNames + " reports";
        });
        final File otherOnly = caseOf("only-files-that-are-passed-by", made, (t, r) -> {
            for (File f : t.listFiles()) if (!f.getName().endsWith("_vals.txt")) f.delete();
            if (r.isDirectory()) for (File f : r.listFiles()) f.delete();
        });
        incomplete(two(otherOnly), 1, "[1] the directory holds no null table");
        final File missing = caseOf("missing-directory", made, (t, r) -> {
            for (File f : t.listFiles()) f.delete();
            t.delete();
        });
        for (final Run r : new Run[]{two(missing), full(missing)})
            refused(r, "null tables", "=the directory of the null tables does not exist: " + TABLES + "/");
        final File unreadable = caseOf("directory-that-cannot-be-read", made, (t, r) -> t.setReadable(false, false));
        final Run unreadableRun = two(unreadable);
        new File(unreadable, TABLES).setReadable(true, true);
        refused(unreadableRun, "null tables", "=the directory of the null tables cannot be read: " + TABLES + "/");
        final File reportsLocked = caseOf("reports-directory-that-cannot-be-read", made, (t, r) -> r.setReadable(false, false));
        final Run reportsLockedRun = two(reportsLocked);
        new File(reportsLocked, REPORTS).setReadable(true, true);
        incomplete(reportsLockedRun, 1, "[1] the directory of the redraw reports cannot be read: " + REPORTS);
        final File isFile = caseOf("directory-is-a-file", made, (t, r) -> {
            for (File f : t.listFiles()) f.delete();
            t.delete();
            write(t, "a file\n");
        });
        refused(two(isFile), "null tables", "=the directory of the null tables is not a directory: " + TABLES + "/");
        //the arguments: each run in a copy of the complete directory, so that a run that goes on would write
        final String needed = "the directory of the null tables and the prefix of the output files are needed, and one debug flag may follow them: ";
        final Object[][] argCases = {
                {"no-arguments", new String[]{}, needed + "the number of such arguments is 0"},
                {"one-argument", new String[]{TABLES + "/"}, needed + "the number of such arguments is 1"},
                {"four-arguments", new String[]{TABLES + "/", "out/" + PREFIX, "n", "more"}, needed + "the number of such arguments is 4"},
                {"tasks-zero", new String[]{TABLES + "/", "out/" + PREFIX, "-tasks", "0"}, "the option -tasks takes a whole number of at least 1: 0"},
                {"tasks-a-word", new String[]{TABLES + "/", "out/" + PREFIX, "-tasks", "three"}, "the option -tasks takes a whole number of at least 1: three"},
                {"tasks-without-a-value", new String[]{TABLES + "/", "out/" + PREFIX, "-prefix", PREFIX, "-tasks"}, "the option -tasks has no value"},
                {"prefix-without-a-value", new String[]{TABLES + "/", "out/" + PREFIX, "-prefix"}, "the option -prefix has no value"},
                {"prefix-twice", new String[]{TABLES + "/", "out/" + PREFIX, "-prefix", PREFIX, "-prefix", PREFIX}, "the option -prefix is given twice"},
                {"unknown-option", new String[]{TABLES + "/", "out/" + PREFIX, "-tasks", "3", "-seeds", "3"}, "the option -seeds is not known"},
        };
        for (final Object[] ac : argCases) {
            final File d = caseOf("arguments-" + ac[0], made, null);
            final File out = new File(d, "out");
            if (!out.mkdirs()) throw new IllegalStateException("cannot create " + out);
            Map<String, String> before = inputOf(d);
            List<String> cmd = java();
            cmd.addAll(Arrays.asList("-cp", jar, "DataMining.InterPolateNulls"));
            cmd.addAll(Arrays.asList((String[]) ac[1]));
            final Run r = child(d.getName(), d, cmd, null, new File(d, "stdout.log"), new File(d, "stderr.log"));
            r.outDir = out;
            r.files.addAll(Arrays.asList(out.list()));
            r.inputUnchanged = before.equals(inputOf(d));
            observed(r, "the arguments " + Arrays.asList((String[]) ac[1]));
            refused(r, "arguments", "=" + ac[2]);
            check(r.label, "standard output holds the syntax, with the two new options", () ->
                    r.stdout.contains("syntax: java DataMining.InterPolateNulls") && r.stdout.contains("-prefix") && r.stdout.contains("-tasks") ? null : "no syntax, or without the options");
        }

        makflow();
    }

    /* MAKflow: level 2 writes the task file, the tasks are run as they are written, and level 4
       is run on what they left. The workspace is the working directory: level 4 gives
       InterPolateNulls relative paths. The java of the task file and of level 4 is found on
       PATH and takes its classes from CLASSPATH, as on a cluster; the JRI library path, which
       the task lines do not carry, comes from JAVA_TOOL_OPTIONS. */
    static void makflow() throws Exception {
        System.out.println("== 9. MAKflow: the task file of level 2, the tasks, and level 4 ==");
        final File flow = new File(work, "makflow");
        final File ws = new File(flow, "ws");
        if (!new File(ws, "level1.1").mkdirs()) throw new IllegalStateException("cannot create " + ws);
        for (String n : new String[]{"expr_main.Rdata", "expr_main_geneids.txt", "expr_main_expids.txt"})
            Files.copy(new File(fixtures, n).toPath(), new File(ws, "level1.1/" + n).toPath());
        Files.copy(new File(fixtures, "expr_main.txt").toPath(), new File(ws, "expr_main.txt").toPath());
        final String nullprefix = "expr_main_nulls_abs000_g3_6_e3_6_n4_";
        final String flowCrits = "MSER-FEMR-FEAT";

        final Run level2 = mak("level 2", flow, "ws", 2, 2, 3, true);
        final File taskFile = new File(ws, "level2.0/expr_main_make_nulls.tasks");
        check("makflow-level-2", "level 2 ends with exit 0 and writes a task file of three MakeNull tasks; task n has -out with the prefix of the null tasks, an underscore and n, and -seed n", () -> {
            if (level2.timedOut || level2.exit != 0 || !taskFile.isFile()) return level2.ending() + ", task file " + (taskFile.isFile() ? "present" : "absent");
            String[] lines = read(taskFile).split("\n");
            if (lines.length != 3) return lines.length + " lines";
            for (int n = 1; n <= 3; n++) {
                String l = lines[n - 1];
                if (!l.contains("DataMining.MakeNull") || !l.contains(" -out " + ws.getPath() + "/level2.1/files_of_interest/" + nullprefix + "_" + n + " ") || !l.contains(" -seed " + n + " "))
                    return "task " + n + ": " + l;
            }
            return null;
        });
        //the tasks, as the scheduler would start them
        final Run run = child("the tasks of the task file", ws, Arrays.asList("bash", taskFile.getPath()), flowEnv(), new File(flow, "tasks.out"), new File(flow, "tasks.err"));
        System.out.println(portable("RUN the task file of level 2 with bash: " + run.ending()));
        final File tables = new File(ws, "level2.1/files_of_interest"), reports = new File(ws, "level2.1/files_of_interest_out");
        check("makflow-tasks", "the three tasks end and leave their tables in level2.1/files_of_interest and their reports, each with the first line outcome ok, in level2.1/files_of_interest_out", () -> {
            if (run.timedOut || run.exit != 0) return run.ending();
            for (int n = 1; n <= 3; n++) {
                File f = new File(reports, nullprefix + "_" + n + "_abs000_redraws_" + flowCrits + "_" + n + ".txt");
                if (!f.isFile() || !read(f).startsWith("outcome\tok\n")) return f.getName() + (f.isFile() ? " starts with " + read(f).split("\n")[0] : " is missing");
                for (String k : KINDS) if (!new File(tables, nullprefix + "_" + n + "_abs000_expr_MSER_" + k + "_" + n + ".txt").isFile()) return "a table of MSER of task " + n + " is missing";
            }
            return null;
        });
        System.out.println("OBSERVED the tasks of MAKflow left " + (tables.isDirectory() ? tables.list().length : 0) + " files among the tables and "
                + (reports.isDirectory() ? reports.list().length + " in the reports directory" : "no reports directory"));

        //each case is a copy of the workspace as the tasks left it
        final String[] owed = {nullprefix + "FEAT_halfIQR_raw.txt", nullprefix + "FEAT_median_raw.txt", nullprefix + "FEMR_halfIQR_raw.txt", nullprefix + "FEMR_median_raw.txt",
                nullprefix + "MSER_halfIQR_raw.txt", nullprefix + "MSER_median_raw.txt"};
        final String script = "java DataMining.InterPolateNulls level2.1/files_of_interest/ level4.1/" + nullprefix + " -prefix " + nullprefix + " -tasks 3 -crits MSER_FEMR_FEAT";
        for (final boolean toFile : new boolean[]{true, false}) {
            final String name = "ws-complete" + (toFile ? "" : "-stdout-off");
            copyTree(ws, new File(flow, name));
            final File w = new File(flow, name);
            final Run r = mak(name, flow, name, 4, 5, 3, toFile);
            observedFlow(r, w);
            check("makflow-" + name, "level 4 on the complete directory ends by itself, says LEVEL 4 COMPLETED and goes on to level 5, and the run ends with exit 0", () ->
                    !r.timedOut && r.exit == 0 && r.stdout.contains("\nLEVEL 4 COMPLETED: ") && r.stdout.contains("\nLEVEL 5\n") && !r.stdout.contains("ERROR: InterPolateNulls") ? null : r.ending() + ", " + flowLines(r));
            check("makflow-" + name, "the script of level 4 gives InterPolateNulls the prefix of the null tasks, their number and the criteria of the run: " + script + (toFile ? " and the redirection of its output" : ""), () -> {
                File f = new File(w, "level4.0/runInterpolate.sh");
                String want = script + (toFile ? " &> level4.1/InterPolateNulls.out" : "");
                return f.isFile() && read(f).equals(want) ? null : f.isFile() ? read(f) : "no script";
            });
            check("makflow-" + name, "level4.1 holds the two files of each of the three criteria, byte for byte those that the reference jar writes from the same directory with the two arguments of before", () -> {
                File refOut = new File(w, "reference-out");
                if (!refOut.mkdirs()) return "cannot create " + refOut;
                List<String> cmd = java();
                cmd.addAll(Arrays.asList("-cp", referenceJar, "DataMining.InterPolateNulls", "level2.1/files_of_interest/", "reference-out/" + nullprefix));
                Run ref = child(name + " reference", w, cmd, null, new File(w, "reference.out"), new File(w, "reference.err"));
                if (ref.timedOut || ref.exit != 0) return "the reference run: " + ref.ending();
                String[] got = refOut.list();
                Arrays.sort(got);
                if (!Arrays.equals(got, owed)) return "the reference jar wrote " + Arrays.asList(got);
                for (String n : owed) {
                    File f = new File(w, "level4.1/" + n);
                    if (!f.isFile()) return n + " is missing";
                    if (!Arrays.equals(Files.readAllBytes(f.toPath()), Files.readAllBytes(new File(refOut, n).toPath()))) return n + " differs";
                }
                return null;
            });
            check("makflow-" + name, "what InterPolateNulls printed is in " + (toFile ? "level4.1/InterPolateNulls.out" : "level4.0/runInterpolate.sh.out") + " and says that six files were written", () -> {
                File f = new File(w, toFile ? "level4.1/InterPolateNulls.out" : "level4.0/runInterpolate.sh.out");
                if (!f.isFile()) return "no such file";
                int n = 0;
                for (String s : read(f).split("\n")) if (s.startsWith("writing level4.1/")) n++;
                return n == 6 ? null : n + " lines that say writing";
            });
        }
        //one report says failed; then the same with the output of the command not sent to a file by MAKflow's script
        for (final boolean toFile : new boolean[]{true, false}) {
            final String name = "ws-a-task-failed" + (toFile ? "" : "-stdout-off");
            copyTree(ws, new File(flow, name));
            final File w = new File(flow, name);
            write(new File(w, "level2.1/files_of_interest_out/" + nullprefix + "_2_abs000_redraws_" + flowCrits + "_2.txt"), "outcome\tfailed\nsamples_per_cell\t4\n");
            final Run r = mak(name, flow, name, 4, 5, 3, toFile);
            observedFlow(r, w);
            stopped(r, w, name, toFile, "the redraw report of seed 2 does not say outcome ok");
        }
        //a table is missing
        {
            final String name = "ws-a-table-missing";
            copyTree(ws, new File(flow, name));
            final File w = new File(flow, name);
            new File(w, "level2.1/files_of_interest/" + nullprefix + "_3_abs000_expr_FEMR_halfIQR_3.txt").delete();
            final Run r = mak(name, flow, name, 4, 5, 3, true);
            observedFlow(r, w);
            stopped(r, w, name, true, "there is no halfIQR table of FEMR for seed 3, which has a median table");
        }
        //the tasks of three seeds, and a parameter file that now asks for two
        {
            final String name = "ws-fewer-tasks-asked-for";
            copyTree(ws, new File(flow, name));
            final File w = new File(flow, name);
            final Run r = mak(name, flow, name, 4, 5, 2, true);
            observedFlow(r, w);
            stopped(r, w, name, true, "there is a redraw report of seed 3, which is not one of the 2 tasks");
        }
        //no directory of tables at all is MAKflow's own check, as before
        {
            final String name = "ws-no-tables";
            copyTree(ws, new File(flow, name));
            final File w = new File(flow, name);
            for (File f : new File(w, "level2.1/files_of_interest").listFiles()) f.delete();
            final Run r = mak(name, flow, name, 4, 5, 3, true);
            observedFlow(r, w);
            check("makflow-" + name, "with an empty directory of tables MAKflow ends with exit 1 by its own check, as before, and does not start InterPolateNulls or level 5", () ->
                    !r.timedOut && r.exit == 1 && r.stdout.contains("is empty. Please check whether the MakeNull task file was successfully run.") && !new File(w, "level4.0/runInterpolate.sh").exists()
                            && !r.stdout.contains("\nLEVEL 5\n") ? null : r.ending() + ", " + flowLines(r));
        }
    }

    /* MAKflow stopped at level 4: exit 1, one ERROR line that names the status of
       InterPolateNulls and the file with its output (two files when the script itself sends the
       output of the command to one: that file, and the one with what the shell printed), no LEVEL 4 COMPLETED, level 5 not
       started and its directories not made, no averaged table in level4.1, and the failure
       line, with the reason, in the file the ERROR line names. */
    static void stopped(final Run r, final File w, final String name, final boolean toFile, final String reason) {
        final String outFile = toFile ? "level4.1/InterPolateNulls.out" : "level4.0/runInterpolate.sh.out";
        check("makflow-" + name, "MAKflow ends by itself with exit 1 and one ERROR line about InterPolateNulls, which names its status 2 and the file with its output" + (toFile ? ", and the file with what the shell itself printed" : ""), () -> {
            if (r.timedOut || r.exit != 1) return r.ending() + ", " + flowLines(r);
            int n = 0;
            String line = null;
            for (String s : r.stdout.split("\n")) if (s.startsWith("ERROR: InterPolateNulls ")) {
                n++;
                line = s;
            }
            String named = toFile ? " is in " + w.getPath() + "/level4.1/InterPolateNulls.out; what the shell itself printed is in " + w.getPath() + "/level4.0/runInterpolate.sh.out."
                    : " is in " + w.getPath() + "/level4.0/runInterpolate.sh.out.";
            return n == 1 && line.startsWith("ERROR: InterPolateNulls ended with status 2 and the null tables in " + w.getPath() + "/level2.1/files_of_interest/ were not interpolated.")
                    && line.contains(named) ? null : n + " such lines" + (line == null ? "" : ": " + line);
        });
        check("makflow-" + name, "level 4 is not reported as completed, level 5 is not started and its directories are not made, and level4.1 holds no averaged table", () -> {
            if (r.stdout.contains("LEVEL 4 COMPLETED") || r.stdout.contains("\nLEVEL 5\n")) return flowLines(r);
            if (new File(w, "level5.0").exists() || new File(w, "level5.1").exists()) return "a directory of level 5 was made";
            String[] in = new File(w, "level4.1").list();
            for (int i = 0; in != null && i < in.length; i++) if (in[i].endsWith("_raw.txt")) return in[i] + " was written";
            return null;
        });
        check("makflow-" + name, "the file the ERROR line names holds the failure line of InterPolateNulls, with exit=2 and the reason: " + reason, () -> {
            File f = new File(w, outFile);
            if (!f.isFile()) return "no file " + outFile;
            int n = 0;
            String line = null;
            for (String s : read(f).split("\n")) if (s.startsWith("MAK FAILED ")) {
                n++;
                line = s;
            }
            String[] fl = fields(line);
            return n == 1 && fl != null && fl[0].equals("2") && fl[3].contains(reason) ? null : n + " failure lines" + (line == null ? "" : ": " + line);
        });
    }

    /* the lines of MAKflow that say where it is */
    static String flowLines(Run r) {
        List<String> l = new ArrayList<String>();
        for (String s : r.stdout.split("\n")) if (s.startsWith("LEVEL ") || s.startsWith("ERROR: InterPolateNulls") || s.startsWith("ERROR: The directory")) l.add(s.length() > 60 ? s.substring(0, 60) : s);
        return l.toString().replaceAll("COMPLETED: [0-9.]+ s", "COMPLETED");
    }

    static void observedFlow(Run r, File w) {
        String[] in = new File(w, "level4.1").list();
        int raw = 0;
        for (int i = 0; in != null && i < in.length; i++) if (in[i].endsWith("_raw.txt")) raw++;
        System.out.println(portable("OBSERVED " + r.label + ": " + r.ending() + "; " + flowLines(r) + "; averaged tables in level4.1: " + raw + "; level 5 directory "
                + (new File(w, "level5.0").exists() ? "made" : "not made")));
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
        //java and a stand-in for R, so that level 5, where it starts, runs no smoothing
        env.put("PATH", new File(System.getProperty("java.home"), "bin").getPath() + ":" + standInForR() + ":/usr/bin:/bin");
        env.put("JAVA_TOOL_OPTIONS", "-Djava.library.path=" + jriDir + (nativeFlag ? " --enable-native-access=ALL-UNNAMED" : ""));
        return env;
    }

    /* One run of MAKflow, from a start level to a stop level, in a workspace under a directory. */
    static Run mak(String label, File flow, String workspace, int start, int stop, int maxnulljobs, boolean stdoutToFile) throws Exception {
        File ws = new File(flow, workspace);
        String params = "R = " + minerR + "\n" + "start = " + start + "\n" + "stop = " + stop + "\n" + "data = expr_main.txt\n" + "crit = MSER_FEMR_feat\n"
                + "feat = " + new File(fixture11, "feat_main.txt").getPath() + "\n" + "localpath = " + flow.getPath() + "/\n" + "workspace = " + workspace + "\n"
                + "abs = 0,0,0\n" + "imin = 3\n" + "imax = 6\n" + "jmin = 3\n" + "jmax = 6\n" + "nsamp = 4\n" + "maxnulljobs = " + maxnulljobs + "\n";
        File p = new File(flow, "parameters-" + workspace + "-" + start + "-" + stop + ".txt");
        write(p, params);
        List<String> cmd = java();
        cmd.addAll(Arrays.asList("DataMining.MAKflow", "-parameters", p.getPath()));
        if (!stdoutToFile) cmd.addAll(Arrays.asList("-stdout", "n"));
        Run r = child(label, ws, cmd, flowEnv(), new File(flow, "makflow-" + workspace + "-" + start + "-" + stop + ".out"), new File(flow, "makflow-" + workspace + "-" + start + "-" + stop + ".err"));
        System.out.println(portable("RUN MAKflow " + label + ": start " + start + ", stop " + stop + ", maxnulljobs " + maxnulljobs + (stdoutToFile ? "" : ", -stdout n") + ", " + r.ending()));
        return r;
    }
}
