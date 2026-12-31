// Date: 2026-12-28
// Issue: realmarcin/MAK #98 (the TF helper never ends the process with status 0 and never returns
//        a made-up score).
// Purpose: Child-process tests of the TF helper and of its callers.
//        1. The helper called directly: Issue98HelperProbe is started once for every case, with
//           the MAK jar under test on the class path, and prints the value with its bits, the
//           list of the list form, the reason of an undefined score, or what was thrown.
//        2. MakeNull with the criterion MAXTF on the small synthetic fixture of the issue 11
//           tests, with a TF map that holds every gene, one that holds no gene of the data and
//           one that holds five of the fourteen.
//        3. RunMiner with a TF map and the TF null table of the issue 11 tests: a valid run, a
//           start block with no gene in the map, and a search that reaches such a block; and
//           MinerFast itself, through Issue98FastRun, on the last two.
//        4. AnnotateSet on small made-up inputs (fixture/annotate), with the TF map of five
//           genes: a list of two blocks inside the map, and the same with a block outside
//           the map between them.
//        The same checks run against any MAK jar; an older jar is expected to fail many. For
//        each run an OBSERVED line says what the jar under test did, with the directories of
//        the test run written as words.
// Inputs: system properties issue98.jar (MAK jar under test), issue98.jriDir (JRI.jar and
//        libjri), issue98.work (new directory for the runs), issue98.fixtures (directory with
//        the generated fixture files), issue98.testDir (this directory), issue98.fixture11
//        (the fixture directory of the issue 11 tests), issue98.minerR (the real Miner.R),
//        issue98.classes (the compiled tests, for Issue98HelperProbe and Issue98FastRun). The environment must
//        carry R_HOME, and R_LIBS if needed.
// Outputs: one directory per run under issue98.work; issue98.work/keep with the files of the
//        valid runs in a form two jars can be compared in; one RUN line per run, one PASS or
//        FAIL line per check, OBSERVED lines and a summary line on standard output. Exit
//        status 0 when every check passes, 1 when a check fails, 2 when the tests could not run.
// Run it through issue98_run_tests.sh in this directory.

import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.concurrent.TimeUnit;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

public class Issue98TFRuns {

    static final int TIMEOUT_SECONDS = 120, KILL_SECONDS = 20;
    static final String STEM = "fx_20261225_-1";
    static final String REPORT = STEM + "_run_failed.txt";
    static final String FULL = STEM + "_S_1_full_top100.txt", PRE = STEM + "_pre_top100.txt", PRM = STEM + "_sesi_parameters.txt", TOP = STEM + "_S_1_toplist.txt";
    static final String[] NORMAL = {FULL, PRE, PRM, TOP};
    static final String NO_GENE = "none of the %d genes of the block is in the TF map";
    static final String PREFIX = "the TF score cannot be computed: ";

    static int pass = 0, fail = 0;
    static File work, fixtures, fixture11, testDir, keep;
    static String jar, jriDir, minerR, classes, javaBin;
    static boolean nativeFlag;
    static final List<Run> RUNS = new ArrayList<Run>();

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
        /* a run the tests expect to fail: it must not end with status 0 */
        boolean owesFailure;
        String stdout = "", stderr = "";

        String[] errLines() {
            List<String> l = new ArrayList<String>();
            for (String s : stderr.split("\n")) if (s.trim().length() > 0 && !s.startsWith("WARNING: ")) l.add(s);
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

        List<String> files(String sub) {
            String[] names = new File(dir, sub).list();
            List<String> l = new ArrayList<String>();
            if (names != null) {
                Arrays.sort(names);
                for (String n : names) if (!n.startsWith("stdout") && !n.startsWith("stderr") && !n.equals("params.txt") && !n.equals("failing_pcauchy.R") && !n.startsWith("expr_main") && !new File(dir, sub + "/" + n).isDirectory()) l.add(n);
            }
            return l;
        }
    }

    public static void main(String[] args) {
        try {
            tests();
            System.out.println("ISSUE98 TF RUNS SUMMARY pass=" + pass + " fail=" + fail);
            System.exit(fail == 0 ? 0 : 1);
        } catch (Throwable e) {
            System.out.println("ISSUE98 TF RUNS ERROR " + e);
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
        return s.replace(work.getPath(), "WORK").replace(fixtures.getPath(), "FIXTURES").replace(fixture11.getPath(), "FIXTURE11").replace(testDir.getPath(), "TESTS").replace(minerR, "MINER_R");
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

    /* Starts a process with a time limit and reads its two streams from files. */
    static Run child(String label, File dir, List<String> cmd, File out, File err) throws Exception {
        Run r = new Run();
        r.label = label;
        r.dir = dir;
        ProcessBuilder pb = new ProcessBuilder(cmd);
        pb.directory(dir);
        pb.environment().remove("CLASSPATH");
        pb.environment().remove("JAVA_TOOL_OPTIONS");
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
        RUNS.add(r);
        return r;
    }

    static List<String> javaWithR() {
        List<String> cmd = new ArrayList<String>();
        cmd.add(javaBin);
        if (nativeFlag) cmd.add("--enable-native-access=ALL-UNNAMED");
        cmd.addAll(Arrays.asList("-Djava.library.path=" + jriDir, "-Xmx1G", "-cp", jar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath()));
        return cmd;
    }

    // ------------------------------------------------------------------ the helper, directly

    /* One case of the helper: the probe is started in a JVM of its own. */
    static Run probe(String name) throws Exception {
        File d = new File(work, "helper");
        d.mkdirs();
        List<String> cmd = new ArrayList<String>(Arrays.asList(javaBin, "-cp", classes + File.pathSeparator + jar, "Issue98HelperProbe", name));
        Run r = child("helper " + name, d, cmd, new File(d, name + ".out"), new File(d, name + ".err"));
        return r;
    }

    static String said(Run r, String name, String what) {
        for (String s : r.stdout.split("\n")) if (s.startsWith("ISSUE98 CASE " + name + " " + what + " ")) return s.substring(("ISSUE98 CASE " + name + " " + what + " ").length());
        return null;
    }

    /* A case: what the score method gives (a value with its bits, or "threw" and the start of
       what was thrown), what the list form gives, and the reason of an undefined score. In
       every case the probe must run to its end: the helper does not end the process. */
    static void helper(final String name, final String score, final String list, final String reason) throws Exception {
        final Run r = probe(name);
        HELPER.put(name, r);
        final boolean done = r.stdout.contains("\nISSUE98 DONE " + name + "\n") || r.stdout.startsWith("ISSUE98 DONE " + name + "\n");
        System.out.println("RUN helper " + name + ": " + r.ending() + (done ? "" : ", ended inside the helper"));
        System.out.println("OBSERVED helper " + name + ": " + r.ending() + (done ? "" : ", the process ended inside the helper") + "; score " + said(r, name, "score") + "; list " + said(r, name, "list")
                + "; reason " + said(r, name, "reason"));
        check("helper " + name, "the helper does not end the process: the case runs to its end, with exit 0", () ->
                !r.timedOut && r.exit == 0 && done ? null : r.ending() + (done ? "" : ", no line that says the case is done"));
        check("helper " + name, "the score is " + score, () -> {
            String s = said(r, name, "score");
            return s != null && (score.startsWith("threw ") ? s.startsWith(score) : s.equals(score)) ? null : "" + s;
        });
        check("helper " + name, "the list form gives " + list, () -> {
            String s = said(r, name, "list");
            return s != null && (list.startsWith("threw ") ? s.startsWith(list) : s.equals(list)) ? null : "" + s;
        });
        check("helper " + name, "the reason of an undefined score is: " + reason, () -> {
            String s = said(r, name, "reason");
            return s != null && (reason.startsWith("threw ") ? s.startsWith(reason) : s.equals(reason)) ? null : "" + s;
        });
    }

    static final String NAN = "NaN bits 7ff8000000000000";
    /* the runs of the helper cases, by the name of the case */
    static final Map<String, Run> HELPER = new TreeMap<String, Run>();

    // ------------------------------------------------------------------ MakeNull

    /* One MakeNull run with the criterion MAXTF and a TF map: gene sizes 3 to 6, four samples
       for a size, the seed 1234. An option given in more replaces the one of the standard
       command, or is added to it. */
    static Run makeNull(String name, String map, String... more) throws Exception {
        File d = new File(work, name);
        if (!new File(d, "tables").mkdirs()) throw new IllegalStateException("cannot create " + d);
        List<String> cmd = javaWithR();
        cmd.addAll(Arrays.asList("DataMining.MakeNull", "-source", minerR, "-intxt", new File(fixtures, "expr_main.txt").getPath(), "-inR", new File(fixtures, "expr_main.Rdata").getPath(),
                "-out", new File(d, "tables").getPath() + "/null", "-gmin", "3", "-gmax", "6", "-emin", "3", "-emax", "6", "-nsamp", "4",
                "-genes", new File(fixtures, "expr_main_geneids.txt").getPath(), "-seed", "1234", "-crits", "MAXTF", "-inTF", map, "-frxnsign", "F", "-abs", "0,0,0", "-debug", "n"));
        for (int a = 0; a + 1 < more.length; a += 2) {
            int at = cmd.indexOf(more[a]);
            if (at != -1) cmd.set(at + 1, more[a + 1]);
            else cmd.addAll(Arrays.asList(more[a], more[a + 1]));
        }
        Run r = child(name, d, cmd, new File(d, "stdout.log"), new File(d, "stderr.log"));
        System.out.println(portable("RUN " + name + ": MakeNull, MAXTF, -inTF " + map + (more.length > 0 ? ", " + String.join(" ", more) : "") + ", " + r.ending()));
        return r;
    }

    static List<String> redrawLines(Run r) {
        List<String> l = new ArrayList<String>();
        for (String s : r.stdout.split("\n")) if (s.startsWith("MakeNull redraw ") && s.contains(" in the cell: ")) l.add(s);
        return l;
    }

    /* the values of the samples that entered the tables, from the values file */
    static List<String> values(Run r) throws Exception {
        List<String> l = new ArrayList<String>();
        File f = new File(r.dir, "tables/null_MAXTF_vals.txt");
        if (f.isFile()) for (String s : read(f).split("[\t\n]")) if (s.trim().length() > 0) l.add(s.trim());
        return l;
    }

    static int ones(List<String> values) {
        int n = 0;
        for (String v : values) if (v.equals("1.0") || v.equals("1")) n++;
        return n;
    }

    static String reportOf(Run r) throws Exception {
        File d = new File(r.dir, "tables_out");
        String[] names = d.list();
        if (names == null) return null;
        for (String n : names) if (n.contains("_redraws_") && n.endsWith(".txt")) return read(new File(d, n));
        return null;
    }

    /* the sum of the column redraws_undefined of a redraw report */
    static int undefinedInReport(String report) {
        int n = 0;
        boolean rows = false;
        for (String s : report.split("\n")) {
            if (s.startsWith("criterion\t")) {
                rows = true;
                continue;
            }
            String[] f = s.split("\t");
            if (rows && f.length >= 5 && f[4].matches("[0-9]+")) n += Integer.parseInt(f[4]);
        }
        return n;
    }

    /* The cells of one table of a run, without the labels of the sizes, sorted; the table is
       found by a part of its name. A table of two lines is a vector, the form of a TF table:
       its second line holds values only. A table of more lines is over both sizes, the form
       the chunked path gave a TF table before issue 76: each line after the first starts
       with a size. */
    static List<Double> cells(Run r, String part) throws Exception {
        List<Double> l = new ArrayList<Double>();
        for (String n : r.files("tables")) {
            if (!n.contains(part)) continue;
            String[] lines = read(new File(r.dir, "tables/" + n)).split("\n");
            for (int k = 1; k < lines.length; k++) {
                String[] f = lines[k].split("\t");
                for (int c = lines.length == 2 ? 0 : 1; c < f.length; c++) if (f[c].trim().length() > 0) l.add(Double.parseDouble(f[c].trim()));
            }
        }
        java.util.Collections.sort(l);
        return l;
    }

    static void observeNull(Run r) throws Exception {
        String report = reportOf(r);
        List<String> v = values(r);
        String[] lines = r.errLines();
        System.out.println(portable("OBSERVED " + r.label + ": " + r.ending() + "; files among the tables " + r.files("tables") + "; first line of the report: "
                + (report == null ? "no report" : report.split("\n")[0].replace('\t', ' ')) + "; redraws " + redrawLines(r).size() + "; values " + v.size() + ", of them exactly 1: " + ones(v)
                + "; lines on standard error " + lines.length + "; the first: " + (lines.length == 0 ? "none" : lines[0])));
    }

    // ------------------------------------------------------------------ the miner

    /* The parameters of the issue 11 tests with the criterion MAXTF, number 213, as the full and
       the preliminary criterion. Since issue 184 a TF map alone does not make a search score TF.
       fast: KENDALL_FEM_MAXTF, number 214, as the full criterion only, with the same null tables,
       because MinerFast makes no move with MAXTF alone, on master too. */
    static String withMAXTF(String params, boolean fast) {
        String full = "\nCRIT_TYPE_INDEX = 198 ", pre = "\nPRECRIT_TYPE_INDEX = 38 ";
        if (!params.contains(full) || !params.contains(pre)) throw new IllegalStateException("the parameter template is not as expected");
        if (!fast) return params.replace(full, "\nCRIT_TYPE_INDEX = 213 ").replace(pre, "\nPRECRIT_TYPE_INDEX = 213 ");
        String mean = " = " + new File(fixture11, "null_table_mean.txt").getPath() + " #\n", sd = " = " + new File(fixture11, "null_table_halfIQR.txt").getPath() + " #\n";
        return params.replace(full, "\nMEANKEND_PATH" + mean + "SDKENDALL_PATH" + sd + "MEANFEM_PATH" + mean + "SDFEM_PATH" + sd + "CRIT_TYPE_INDEX = 214 ");
    }

    /* One run of RunMiner on the fixture, with a TF map and the TF null table of the issue 11
       tests, from a starting block. */
    static Run miner(String name, String map, String start) throws Exception {
        return miner(name, map, start, true, false, 0, false);
    }

    static Run miner(String name, String map, String start, boolean pvalue) throws Exception {
        return miner(name, map, start, pvalue, false, 0, false);
    }

    /* pvalue: the real pcauchy, or, when false, one that fails: the TF p-value cannot be read
       then and the failure line holds the R call with the TF value in it.
       fast: MinerFast itself, through Issue98FastRun, in place of the command RunMiner.
       labels: above 0, the expression data is copied into the directory of the run with a
       file of gene labels that holds that many labels for its fourteen genes.
       directoryAtTrajectory: a directory stands at the name of the trajectory file, so that
       the run, when its search is over, cannot write that file. */
    static Run miner(String name, String map, String start, boolean pvalue, boolean fast, int labels, boolean directoryAtTrajectory) throws Exception {
        File d = new File(work, name);
        if (!d.mkdirs()) throw new IllegalStateException("cannot create " + d);
        String tfLine = "TFTARGETMAP_PATH =  #TF target map file", block = "INIT_BLOCKS = {1,2,3,4/1,2,3} #", data = "EXPR_DATA_PATH = __FIXDIR__/expr_main.txt";
        String params = withMAXTF(read(new File(fixture11, "params_main.template.txt")), fast);
        if (!params.contains(tfLine) || !params.contains(block) || !params.contains(data)) throw new IllegalStateException("the parameter template is not as expected");
        if (labels > 0) {
            Files.copy(new File(fixtures, "expr_main.txt").toPath(), new File(d, "expr_main.txt").toPath());
            Files.copy(new File(fixtures, "expr_main_expids.txt").toPath(), new File(d, "expr_main_expids.txt").toPath());
            String[] labelLines = read(new File(fixtures, "expr_main_geneids.txt")).split("\n");
            write(new File(d, "expr_main_geneids.txt"), String.join("\n", Arrays.copyOf(labelLines, labels)) + "\n");
            params = params.replace(data, "EXPR_DATA_PATH = " + new File(d, "expr_main.txt").getPath());
        }
        params = params.replace("__OUTDIR__", d.getPath()).replace("__FIXDIR__", fixtures.getPath()).replace("__RMETHODS__", pvalue ? minerR : new File(d, "failing_pcauchy.R").getPath())
                .replace(tfLine, "TFTARGETMAP_PATH = " + map + " #TF target map file\nMEANTF_PATH = " + new File(fixture11, "null_table_mean.txt").getPath()
                        + " #\nSDTF_PATH = " + new File(fixture11, "null_table_halfIQR.txt").getPath() + " #")
                .replace(block, "INIT_BLOCKS = {" + start + "} #");
        write(new File(d, "params.txt"), params);
        if (!pvalue)
            write(new File(d, "failing_pcauchy.R"), "source('" + minerR + "')\npcauchy <- function(...) stop('issue 98 injected p-value error')\n");
        if (directoryAtTrajectory && !new File(d, TOP).mkdir()) throw new IllegalStateException("cannot create the directory");
        List<String> cmd = javaWithR();
        if (fast) {
            //the class of the tests that builds RunMinerBackFast stands before the jar on the class path
            cmd.set(cmd.size() - 1, classes + File.pathSeparator + cmd.get(cmd.size() - 1));
            cmd.add("Issue98FastRun");
        } else cmd.add("DataMining.RunMiner");
        cmd.addAll(Arrays.asList("-param", new File(d, "params.txt").getPath(), "-debug", "0"));
        Run r = child(name, d, cmd, new File(d, "stdout.log"), new File(d, "stderr.log"));
        System.out.println(portable("RUN " + name + ": " + (fast ? "MinerFast through Issue98FastRun" : "RunMiner") + ", TF map " + map + ", start " + start + (labels > 0 ? ", " + labels + " gene labels" : "")
                + (directoryAtTrajectory ? ", a directory at the name of the trajectory" : "") + ", " + r.ending() + ", files " + r.files("")));
        return r;
    }

    /* the number in the line "undefined candidate scores skipped: n" of standard output, or -1 */
    static int skipped(Run r) {
        Matcher m = Pattern.compile("(?m)^undefined candidate scores skipped: ([0-9]+)$").matcher(r.stdout);
        return m.find() ? Integer.parseInt(m.group(1)) : -1;
    }

    /* the blocks of the trajectory file of a run, in their order */
    static List<String> trajectory(Run r) throws Exception {
        List<String> l = new ArrayList<String>();
        File top = new File(r.dir, TOP);
        if (top.isFile()) for (String s : read(top).split("\n")) if (s.matches("[0-9]+\t.*")) l.add(s.split("\t")[2]);
        return l;
    }

    /* A search with a TF map of one gene went on past candidates outside the map: exit 0, the
       four output files, a count of skipped candidates above 0, and a trajectory whose blocks
       all hold the gene of the map. */
    static void searchWentOn(final Run r, final String gene) {
        check(r.label, "the run ends by itself with exit 0, nothing on standard error, its four output files and no failure report", () -> {
            if (r.timedOut || r.exit != 0 || r.errLines().length != 0) return r.ending() + ", " + r.errLines().length + " lines on standard error" + (r.errLines().length > 0 ? ": " + r.errLines()[0] : "");
            for (String n : NORMAL) if (!new File(r.dir, n).isFile()) return n + " is missing";
            return new File(r.dir, REPORT).exists() ? "a failure report is there" : null;
        });
        check(r.label, "candidates with no gene in the map were skipped and counted: standard output says that more than 0 undefined candidate scores were skipped", () ->
                skipped(r) > 0 ? null : "the count is " + skipped(r));
        check(r.label, "the trajectory never holds a block outside the map: every block holds gene " + gene, () -> {
            List<String> blocks = trajectory(r);
            if (blocks.isEmpty()) return "no trajectory";
            for (String b : blocks) if (!Arrays.asList(b.split("/")[0].split(",")).contains(gene)) return "the block " + b;
            return null;
        });
    }

    static void ranFast(final Run r) {
        check(r.label, "MinerFast ran: the class of the miner is named once as DataMining.MinerFast", () -> {
            int n = 0;
            for (String s : r.stdout.split("\n")) if (s.equals("ISSUE98 MINER DataMining.MinerFast")) n++;
            return n == 1 ? null : n + " lines that name MinerFast";
        });
    }

    static void observeMiner(Run r) throws Exception {
        String[] lines = r.errLines();
        int trajectory = 0;
        File top = new File(r.dir, TOP);
        String last = "none";
        if (top.isFile()) for (String s : read(top).split("\n")) if (s.matches("[0-9]+\t.*")) {
            trajectory++;
            last = s.split("\t")[2];
        }
        System.out.println(portable("OBSERVED " + r.label + ": " + r.ending() + "; files " + r.files("") + "; blocks in the trajectory file " + trajectory + ", the last " + last
                + "; undefined candidate scores skipped, by standard output: " + (skipped(r) == -1 ? "no such line" : "" + skipped(r)) + "; lines on standard error " + lines.length + "; the first: " + (lines.length == 0 ? "none" : lines[0])));
    }

    /* The data rows of a result file: every line after the first, which holds the parameter path and the run time. */
    static String body(File f) throws Exception {
        String s = read(f);
        return s.substring(s.indexOf('\n') + 1);
    }

    /* A miner run that ended for an undefined TF score: status 1, one failure line with nine
       fields, the stage, the reason, no call and the block; the failure report, which starts
       with that line; none of the four output files. */
    static void undefinedInMiner(final Run r, final String stage, final String reason, final String block) {
        r.owesFailure = true;
        check(r.label, "the run ends by itself with status 1", () -> !r.timedOut && r.exit == 1 ? null : r.ending());
        check(r.label, "standard error holds exactly one line, the failure line, with nine fields: exit=1, stage=" + stage + ", reason=" + reason + ", call=none, block=" + (block == null ? "a block" : block), () -> {
            String line = r.line();
            if (line == null) return r.errLines().length + " lines" + (r.errLines().length > 0 ? ": " + r.errLines()[0] : "");
            String[] f = fields(line);
            if (f == null || line.split("; ", -1).length != 9) return line;
            return f[0].equals("1") && f[2].equals(stage) && f[3].equals(reason) && f[4].equals("none") && (block == null ? f[5].matches("[0-9,]+/[0-9,]+") : f[5].equals(block)) && f[6].equals("none") ? null : line;
        });
        check(r.label, "the failure report is written, starts with the failure line, which names it, and none of the four output files is written", () -> {
            File report = new File(r.dir, REPORT);
            String line = r.line();
            if (!report.isFile() || line == null) return "no report, or no line";
            String[] f = fields(line);
            if (f == null || !f[8].equals(report.getPath()) || !read(report).startsWith(line + "\n")) return line;
            for (String n : NORMAL) if (new File(r.dir, n).exists()) return n + " was written";
            return null;
        });
    }

    // ------------------------------------------------------------------ AnnotateSet

    /* the ten files of a block that is annotated in full; the first is the TF cloud */
    static final String[] ANNOTATION = {"_TFEXP_cloud.txt", "_data.txt", "_geneids.txt", "_textdata.txt", "_TF_cloud.txt", "_GO_cloud.txt", "_TIGR_cloud.txt", "_PATH_cloud.txt", "_experiments_cloud.txt", "_experiments.txt"};

    /* One run of AnnotateSet on the made-up inputs of fixture/annotate, with a list of blocks and a TF map. */
    static Run annotate(String name, String blocks, String map) throws Exception {
        File d = new File(work, name), a = new File(testDir, "fixture/annotate");
        if (!new File(d, "out").mkdirs()) throw new IllegalStateException("cannot create " + d);
        List<String> cmd = javaWithR();
        cmd.addAll(Arrays.asList("DataMining.func.AnnotateSet", "-bic", new File(a, blocks).getPath(), "-expr", new File(fixtures, "expr_main.txt").getPath(), "-tab", new File(a, "genome_annotation.txt").getPath(),
                "-GOT", new File(a, "go_terms.txt").getPath(), "-goyeast", new File(a, "go_genes.txt").getPath(), "-TFEXP", map, "-TFREF", new File(a, "tf_reference.txt").getPath(),
                "-PATH", new File(a, "pathways.txt").getPath(), "-out", new File(d, "out").getPath()));
        Run r = child(name, d, cmd, new File(d, "stdout.log"), new File(d, "stderr.log"));
        System.out.println(portable("RUN " + name + ": AnnotateSet, blocks " + blocks + ", -TFEXP " + map + ", " + r.ending() + ", files written " + r.files("out").size()));
        return r;
    }

    /* the files a block lacks, of its ten, or of the nine without the TF cloud */
    static String missing(Run r, String block, boolean withCloud) {
        String s = "";
        for (int k = withCloud ? 0 : 1; k < ANNOTATION.length; k++) if (!new File(r.dir, "out/" + block + ANNOTATION[k]).isFile()) s += " " + block + ANNOTATION[k];
        return s;
    }

    /* the lines of the TF cloud of a block, or "no file" */
    static String cloud(Run r, String block) throws Exception {
        File f = new File(r.dir, "out/" + block + "_TFEXP_cloud.txt");
        if (!f.isFile()) return "no file";
        List<String> l = new ArrayList<String>();
        for (String s : read(f).split("\n")) if (s.length() > 0) l.add(s);
        return l.toString();
    }

    static void observeAnnotate(Run r) throws Exception {
        String[] lines = r.errLines();
        String blocks = "";
        for (String b : new String[]{"1", "2", "3"}) {
            int n = 0;
            for (String name : r.files("out")) if (name.startsWith(b + "_")) n++;
            if (n > 0) blocks += "; block " + b + ": " + n + " files, TF cloud " + cloud(r, b);
        }
        System.out.println(portable("OBSERVED " + r.label + ": " + r.ending() + "; files written " + r.files("out").size() + blocks + "; lines on standard error " + lines.length + "; the first: " + (lines.length == 0 ? "none" : lines[0])));
    }

    /* Reads where the jar, the fixtures and the work directory are, and makes the work
       directory. The tests of issue 145 (../issue145_tf_places) call it for the helpers of
       this class. */
    static void setUp() throws Exception {
        jar = new File(need("issue98.jar")).getCanonicalPath();
        jriDir = new File(need("issue98.jriDir")).getCanonicalPath();
        work = new File(need("issue98.work")).getCanonicalFile();
        fixtures = new File(need("issue98.fixtures")).getCanonicalFile();
        fixture11 = new File(need("issue98.fixture11")).getCanonicalFile();
        testDir = new File(need("issue98.testDir")).getCanonicalFile();
        minerR = new File(need("issue98.minerR")).getCanonicalPath();
        classes = new File(need("issue98.classes")).getCanonicalPath();
        javaBin = new File(System.getProperty("java.home"), "bin/java").getPath();
        String spec = System.getProperty("java.specification.version");
        nativeFlag = !spec.startsWith("1.") && Integer.parseInt(spec) >= 24;
        if (work.exists()) throw new IllegalStateException("work directory exists: " + work);
        if (!work.mkdirs()) throw new IllegalStateException("cannot create " + work);
        keep = new File(work, "keep");
        if (!keep.mkdirs()) throw new IllegalStateException("cannot create " + keep);
    }

    static void tests() throws Exception {
        setUp();
        final String mapAll = new File(fixture11, "tf_map.txt").getPath(), mapNone = new File(testDir, "fixture/tf_map_none.txt").getPath(),
                mapPart = new File(testDir, "fixture/tf_map_part.txt").getPath(), mapOne = new File(testDir, "fixture/tf_map_one.txt").getPath();

        System.out.println("== 1. The helper, called directly ==");
        //The block is the first three genes. In the plain map their mean ranks are 0.2, 0.5 and
        //0.8 for the TFs t1, t2 and t3: the score is 1 - (0.2 + 0.5) / 2.
        helper("valid", "0.6499999999999999 bits 3fe4cccccccccccc", "[0.6499999999999999, t1, t2]", "none");
        helper("valid-other-order", "0.6499999999999999 bits 3fe4cccccccccccc", "[0.6499999999999999, t3, t1]", "none");
        //what cannot be looked up is thrown
        helper("no-labels", "threw java.lang.IllegalArgumentException: " + PREFIX + "there are no gene labels", "threw java.lang.IllegalArgumentException: " + PREFIX + "there are no gene labels",
                "threw java.lang.IllegalArgumentException: " + PREFIX + "there are no gene labels");
        helper("null-label", "threw java.lang.IllegalArgumentException: " + PREFIX + "gene 2 of the block has no label", "threw java.lang.IllegalArgumentException: " + PREFIX + "gene 2 of the block has no label",
                "threw java.lang.IllegalArgumentException: " + PREFIX + "gene 2 of the block has no label");
        helper("index-past-the-labels", "threw java.lang.IllegalArgumentException: " + PREFIX + "gene 9 of the block is outside the 4 gene labels",
                "threw java.lang.IllegalArgumentException: " + PREFIX + "gene 9 of the block is outside the 4 gene labels", "threw java.lang.IllegalArgumentException: " + PREFIX + "gene 9 of the block is outside the 4 gene labels");
        helper("index-zero", "threw java.lang.IllegalArgumentException: " + PREFIX + "gene 0 of the block is outside the 4 gene labels",
                "threw java.lang.IllegalArgumentException: " + PREFIX + "gene 0 of the block is outside the 4 gene labels", "threw java.lang.IllegalArgumentException: " + PREFIX + "gene 0 of the block is outside the 4 gene labels");
        helper("no-map", "threw java.lang.IllegalArgumentException: " + PREFIX + "there is no TF map", "threw java.lang.IllegalArgumentException: " + PREFIX + "there is no TF map",
                "threw java.lang.IllegalArgumentException: " + PREFIX + "there is no TF map");
        helper("map-without-labels", "threw java.lang.IllegalArgumentException: " + PREFIX + "the TF map has no gene labels", "threw java.lang.IllegalArgumentException: " + PREFIX + "the TF map has no gene labels",
                "threw java.lang.IllegalArgumentException: " + PREFIX + "the TF map has no gene labels");
        helper("no-list-of-genes", "threw java.lang.IllegalArgumentException: " + PREFIX + "the block has no list of genes", "threw java.lang.IllegalArgumentException: " + PREFIX + "the block has no list of genes",
                "threw java.lang.IllegalArgumentException: " + PREFIX + "the block has no list of genes");
        //a list of no genes is a block, and none of its genes is in the map: undefined, not thrown
        helper("empty-list-of-genes", NAN, "[NaN]", String.format(NO_GENE, 0));
        //one gene of the block in the map: the score is made from that gene, as before
        helper("one-gene-in-the-map", "0.75 bits 3fe8000000000000", "[0.75, t1, t2]", "none");
        //no gene in the map: undefined, where it was the best score there is
        helper("no-gene-in-the-map", NAN, "[NaN]", String.format(NO_GENE, 3));
        //a cell that is no number is left out of the mean of its TF, as before
        helper("nan-in-one-cell", "0.625 bits 3fe4000000000000", "[0.625, t1, t2]", "none");
        //A TF with no value for any gene of the block has no mean. It is left out before the places
        //are found, in whatever column it stands: the score is that of the map without it, bit
        //for bit, and the list names the TFs that are left. The three maps without the TF are
        //cases of their own.
        helper("map-without-the-first-tf", "0.34999999999999987 bits 3fd6666666666664", "[0.34999999999999987, t2, t3]", "none");
        helper("map-without-the-middle-tf", "0.4999999999999999 bits 3fdffffffffffffe", "[0.4999999999999999, t1, t3]", "none");
        helper("map-without-the-last-tf", "0.6499999999999999 bits 3fe4cccccccccccc", "[0.6499999999999999, t1, t2]", "none");
        helper("tf-without-a-value-first", "0.34999999999999987 bits 3fd6666666666664", "[0.34999999999999987, t2, t3]", "none");
        helper("tf-without-a-value-in-the-middle", "0.4999999999999999 bits 3fdffffffffffffe", "[0.4999999999999999, t1, t3]", "none");
        helper("tf-without-a-value-last", "0.6499999999999999 bits 3fe4cccccccccccc", "[0.6499999999999999, t1, t2]", "none");
        for (final String where : new String[]{"first", "middle", "last"}) {
            final String with = where.equals("middle") ? "tf-without-a-value-in-the-middle" : "tf-without-a-value-" + where, without = "map-without-the-" + where + "-tf";
            check("helper " + with, "the score and the list are those of the map without that TF, " + without + ", as this jar gives them", () -> {
                String a = said(HELPER.get(with), with, "score"), b = said(HELPER.get(without), without, "score");
                String la = said(HELPER.get(with), with, "list"), lb = said(HELPER.get(without), without, "list");
                return a != null && a.equals(b) && la != null && la.equals(lb) ? null : a + " and " + la + ", against " + b + " and " + lb;
            });
        }
        //A TF whose ranks for the block hold both infinities has no mean either, since their sum is
        //no number: it is left out in the same way.
        helper("tf-with-both-infinities", "0.34999999999999987 bits 3fd6666666666664", "[0.34999999999999987, t2, t3]", "none");
        check("helper tf-with-both-infinities", "the score and the list are those of the map without that TF, map-without-the-first-tf, as this jar gives them", () -> {
            String a = said(HELPER.get("tf-with-both-infinities"), "tf-with-both-infinities", "score"), b = said(HELPER.get("map-without-the-first-tf"), "map-without-the-first-tf", "score");
            String la = said(HELPER.get("tf-with-both-infinities"), "tf-with-both-infinities", "list"), lb = said(HELPER.get("map-without-the-first-tf"), "map-without-the-first-tf", "list");
            return a != null && a.equals(b) && la != null && la.equals(lb) ? null : a + " and " + la + ", against " + b + " and " + lb;
        });
        //no TF with a value: there is no place at all
        helper("tf-without-a-value-is-the-only-one", NAN, "[NaN]", "no TF of the map has a value for any of the 3 genes of the block that are in it");
        helper("infinity-in-a-cell", "0.4999999999999999 bits 3fdffffffffffffe", "[0.4999999999999999, t1, t3]", "none");
        //an infinite rank in a TF that is not among the smallest is passed over, as before; in the one TF of a map it leaves no finite score
        helper("one-tf-with-infinity", NAN, "[NaN]", "the mean ranks of its 3 genes in the TF map give no finite score: the smallest mean ranks found are Infinity");
        //a map of one TF has one place: the score is 1 - m, where it was 1 - m / 2
        helper("one-tf", "0.7999999999999999 bits 3fe9999999999999", "[0.7999999999999999, t1]", "none");
        //Ties count since issue 145: the second place is the second smallest mean, whether or not
        //it equals the first. TFs at one mean m score 1 - m as before, and the list now names
        //the two that take the places, the earlier column first, where it named one.
        helper("every-tf-at-one-mean", "0.5 bits 3fe0000000000000", "[0.5, t1, t2]", "none");
        helper("two-tfs-tied", "0.5 bits 3fe0000000000000", "[0.5, t1, t2]", "none");
        //Two TFs tied at the smallest mean, 0.5, and a third at 0.8: the tied TF takes the second
        //place and the score is 1 - 0.5. Before, both tied TFs were taken away, the third took
        //the second place, and the score was 1 - (0.5 + 0.8) / 2.
        helper("two-of-three-tfs-tied-at-the-smallest-mean", "0.5 bits 3fe0000000000000", "[0.5, t1, t2]", "none");

        System.out.println("== 2. MakeNull with the criterion MAXTF ==");
        final Run nullAll = makeNull("makenull-every-gene-in-the-map", mapAll);
        observeNull(nullAll);
        check(nullAll.label, "the run ends with exit 0, nothing on standard error, the four tables and the values file, a report with outcome ok, and no redraw", () -> {
            if (nullAll.timedOut || nullAll.exit != 0 || nullAll.errLines().length != 0) return nullAll.ending() + ", " + nullAll.errLines().length + " lines on standard error";
            String report = reportOf(nullAll);
            return nullAll.files("tables").size() == 5 && report != null && report.startsWith("outcome\tok\n") && redrawLines(nullAll).isEmpty() ? null : nullAll.files("tables") + ", redraws " + redrawLines(nullAll).size();
        });
        check(nullAll.label, "none of the 16 values is exactly 1: no draw was without a gene in the map", () -> {
            List<String> v = values(nullAll);
            return v.size() == 16 && ones(v) == 0 ? null : v.size() + " values, " + ones(v) + " of them 1";
        });
        //the tables and the report in a form two jars can be compared in
        File keepNull = new File(keep, "makenull-every-gene-in-the-map");
        keepNull.mkdirs();
        for (String n : nullAll.files("tables")) Files.copy(new File(nullAll.dir, "tables/" + n).toPath(), new File(keepNull, n).toPath());
        for (String n : nullAll.files("tables_out")) Files.copy(new File(nullAll.dir, "tables_out/" + n).toPath(), new File(keepNull, n).toPath());

        final Run nullNone = makeNull("makenull-no-gene-in-the-map", mapNone);
        nullNone.owesFailure = true;
        observeNull(nullNone);
        check(nullNone.label, "the run ends by itself with status 1 and exactly one line on standard error, the failure line", () ->
                !nullNone.timedOut && nullNone.exit == 1 && nullNone.line() != null ? null : nullNone.ending() + ", " + nullNone.errLines().length + " lines on standard error");
        check(nullNone.label, "the reason says that the component minTF is undefined because none of the 3 genes of the block is in the TF map, and that the cell has had its 20 redraws; the line names no call", () -> {
            String[] f = fields(nullNone.line());
            if (f == null) return "no failure line";
            return f[0].equals("1") && f[3].equals("the component minTF is undefined (NaN): " + String.format(NO_GENE, 3) + ", and the cell has had its 20 redraws") && f[4].equals("none") && f[5].matches("[0-9,]+/[0-9,]+") ? null : nullNone.line();
        });
        check(nullNone.label, "there are 20 redraws, each with that reason; the report says outcome failed and counts 20 undefined scores; no table and no values file is written", () -> {
            List<String> redraws = redrawLines(nullNone);
            for (String s : redraws) if (!s.endsWith(": the component minTF is undefined (NaN): " + String.format(NO_GENE, 3))) return s;
            String report = reportOf(nullNone);
            if (redraws.size() != 20 || report == null || !report.startsWith("outcome\tfailed\n") || undefinedInReport(report) != 20) return redraws.size() + " redraws, report " + (report == null ? "absent" : report.split("\n")[0]);
            return nullNone.files("tables").isEmpty() ? null : nullNone.files("tables").toString();
        });

        final Run nullPart = makeNull("makenull-five-genes-in-the-map", mapPart);
        observeNull(nullPart);
        final Run nullPartAgain = makeNull("makenull-five-genes-in-the-map-again", mapPart);
        check(nullPart.label, "the run ends with exit 0, nothing on standard error, the four tables and the values file, and a report with outcome ok", () -> {
            if (nullPart.timedOut || nullPart.exit != 0 || nullPart.errLines().length != 0) return nullPart.ending() + ", " + nullPart.errLines().length + " lines on standard error";
            String report = reportOf(nullPart);
            return nullPart.files("tables").size() == 5 && report != null && report.startsWith("outcome\tok\n") ? null : nullPart.files("tables").toString();
        });
        check(nullPart.label, "some draws had no gene in the map: they were drawn again, each redraw says so, the report counts them as undefined scores, and no cell reached the limit of 20", () -> {
            List<String> redraws = redrawLines(nullPart);
            if (redraws.isEmpty()) return "no redraw";
            for (String s : redraws) if (!s.matches(".*: the component minTF is undefined \\(NaN\\): none of the [3-6] genes of the block is in the TF map")) return s;
            String report = reportOf(nullPart);
            if (report == null || undefinedInReport(report) != redraws.size()) return redraws.size() + " redraws, the report counts " + (report == null ? "nothing" : "" + undefinedInReport(report));
            for (String s : report.split("\n")) {
                String[] f = s.split("\t");
                if (f.length >= 5 && f[4].matches("[0-9]+") && Integer.parseInt(f[4]) >= 20) return s;
            }
            return null;
        });
        check(nullPart.label, "none of the 16 values in the values file is exactly 1: no value of the tables comes from a draw without a gene in the map (every rank of this map is above 0, so only such a draw could give 1)", () -> {
            List<String> v = values(nullPart);
            return v.size() == 16 && ones(v) == 0 ? null : v.size() + " values, " + ones(v) + " of them 1";
        });
        check(nullPart.label, "a second run with the same seed has the same redraws and leaves the same tables and the same report, byte for byte", () -> {
            if (!redrawLines(nullPart).equals(redrawLines(nullPartAgain))) return "the redraws differ";
            for (String sub : new String[]{"tables", "tables_out"})
                for (String n : nullPart.files(sub))
                    if (!Arrays.equals(Files.readAllBytes(new File(nullPart.dir, sub + "/" + n).toPath()), Files.readAllBytes(new File(nullPartAgain.dir, sub + "/" + n).toPath()))) return n + " differs";
            return nullPart.files("tables").equals(nullPartAgain.files("tables")) ? null : "other files";
        });

        //The first TF of the map has no value for any gene. It is left out, so the run is that of
        //the map without it: no redraw, and the same tables as with the map of the two other TFs.
        final Run nullEmptyTF = makeNull("makenull-first-tf-without-a-value", new File(testDir, "fixture/tf_map_first_tf_empty.txt").getPath());
        observeNull(nullEmptyTF);
        final Run nullTwoTFs = makeNull("makenull-the-map-without-that-tf", new File(testDir, "fixture/tf_map_two_tfs.txt").getPath());
        observeNull(nullTwoTFs);
        check(nullEmptyTF.label, "the run ends with exit 0, nothing on standard error, a report with outcome ok and no redraw", () -> {
            String report = reportOf(nullEmptyTF);
            if (nullEmptyTF.timedOut || nullEmptyTF.exit != 0 || nullEmptyTF.errLines().length != 0) return nullEmptyTF.ending() + ", " + nullEmptyTF.errLines().length + " lines on standard error";
            return report != null && report.startsWith("outcome\tok\n") && redrawLines(nullEmptyTF).isEmpty() && nullEmptyTF.files("tables").size() == 5 ? null : redrawLines(nullEmptyTF).size() + " redraws, files " + nullEmptyTF.files("tables");
        });
        check(nullEmptyTF.label, "its four tables and its values file are, byte for byte, those of the run with the map without that TF", () -> {
            if (nullTwoTFs.exit != 0 || nullTwoTFs.files("tables").size() != 5 || !nullTwoTFs.files("tables").equals(nullEmptyTF.files("tables"))) return nullTwoTFs.ending() + ", " + nullTwoTFs.files("tables") + " against " + nullEmptyTF.files("tables");
            for (String n : nullTwoTFs.files("tables"))
                if (!Arrays.equals(Files.readAllBytes(new File(nullTwoTFs.dir, "tables/" + n).toPath()), Files.readAllBytes(new File(nullEmptyTF.dir, "tables/" + n).toPath()))) return n + " differs";
            return null;
        });
        //a result that is not finite for another cause: the one TF of the map has an infinite rank for every gene
        final Run nullInfinite = makeNull("makenull-an-infinite-rank", new File(testDir, "fixture/tf_map_infinite_rank.txt").getPath());
        nullInfinite.owesFailure = true;
        observeNull(nullInfinite);
        check(nullInfinite.label, "the run ends by itself with status 1 and one failure line: the component minTF is undefined because the mean ranks give no finite score, and the cell has had its 20 redraws; the report says outcome failed and no table is written", () -> {
            String[] f = fields(nullInfinite.line());
            String report = reportOf(nullInfinite);
            if (nullInfinite.timedOut || nullInfinite.exit != 1 || f == null || report == null) return nullInfinite.ending() + ", " + nullInfinite.errLines().length + " lines on standard error";
            return f[3].equals("the component minTF is undefined (NaN): the mean ranks of its 3 genes in the TF map give no finite score: the smallest mean ranks found are Infinity, and the cell has had its 20 redraws")
                    && report.startsWith("outcome\tfailed\n") && nullInfinite.files("tables").isEmpty() ? null : nullInfinite.line();
        });
        //The chunked path draws its blocks through the same rule. A TF criterion is sampled at the
        //largest experiment size only, on the chunked path as well since issue 76: four cells.
        //With twelve samples for a cell some of its draws have no gene in the map.
        final Run nullPartChunked = makeNull("makenull-five-genes-in-the-map-chunked", mapPart, "-chunked", "T", "-nsamp", "12");
        observeNull(nullPartChunked);
        check(nullPartChunked.label, "the chunked run ends with exit 0 and a report with outcome ok; its draws without a gene in the map were drawn again, each redraw says so, and the report counts them", () -> {
            if (nullPartChunked.timedOut || nullPartChunked.exit != 0 || nullPartChunked.errLines().length != 0) return nullPartChunked.ending() + ", " + nullPartChunked.errLines().length + " lines on standard error";
            List<String> redraws = redrawLines(nullPartChunked);
            String report = reportOf(nullPartChunked);
            if (redraws.isEmpty() || report == null || !report.startsWith("outcome\tok\n")) return redraws.size() + " redraws";
            for (String s : redraws) if (!s.matches(".*: the component minTF is undefined \\(NaN\\): none of the [3-6] genes of the block is in the TF map")) return s;
            return undefinedInReport(report) == redraws.size() ? null : redraws.size() + " redraws, the report counts " + undefinedInReport(report);
        });

        //The tables of that run are summaries of scores that differ, so they cannot show whether a
        //draw that scored 1.0 went in. This map can: its five genes have the same ranks, 0.5, 0.75
        //and 1.0, which are exact in binary, so every block with a gene in the map scores exactly
        //0.375. Each cell is the summary of its own twelve values (issue 75), under the right
        //name (issue 96): the median and the mean of a cell are 0.375 and its IQR and standard
        //deviation are 0. One value of 1.0 in a cell moves its mean and its standard deviation.
        final Run nullSameChunked = makeNull("makenull-five-equal-genes-in-the-map-chunked", new File(testDir, "fixture/tf_map_five_same.txt").getPath(), "-chunked", "T", "-nsamp", "12");
        observeNull(nullSameChunked);
        System.out.println("OBSERVED " + nullSameChunked.label + ", the cells of its tables, sorted: median " + cells(nullSameChunked, "_MAXTF_median_") + "; halfIQR " + cells(nullSameChunked, "_MAXTF_halfIQR_")
                + "; mean " + cells(nullSameChunked, "_MAXTF_mean_") + "; sd " + cells(nullSameChunked, "_MAXTF_sd_"));
        check(nullSameChunked.label, "the chunked run ends with exit 0, nothing on standard error and a report with outcome ok, and its draws without a gene in the map were drawn again", () -> {
            if (nullSameChunked.timedOut || nullSameChunked.exit != 0 || nullSameChunked.errLines().length != 0) return nullSameChunked.ending() + ", " + nullSameChunked.errLines().length + " lines on standard error";
            String report = reportOf(nullSameChunked);
            return report != null && report.startsWith("outcome\tok\n") && !redrawLines(nullSameChunked).isEmpty() ? null : redrawLines(nullSameChunked).size() + " redraws";
        });
        check(nullSameChunked.label, "no draw that scored 1.0 went into its tables: every score of this map is exactly 0.375, and each of the four cells of the tables named median and mean is 0.375", () -> {
            List<Double> median = cells(nullSameChunked, "_MAXTF_median_"), mean = cells(nullSameChunked, "_MAXTF_mean_");
            if (median.size() != 4 || mean.size() != 4) return median.size() + " and " + mean.size() + " cells";
            for (int k = 0; k < 4; k++) if (median.get(k) != 0.375 || mean.get(k) != 0.375) return "a cell of median is " + median.get(k) + ", one of mean is " + mean.get(k);
            return null;
        });
        check(nullSameChunked.label, "each of the four cells of the tables named halfIQR and sd is 0.0: the values of a cell are all the same", () -> {
            List<Double> iqr = cells(nullSameChunked, "_MAXTF_halfIQR_"), sd = cells(nullSameChunked, "_MAXTF_sd_");
            if (iqr.size() != 4 || sd.size() != 4) return iqr.size() + " and " + sd.size() + " cells";
            for (int k = 0; k < 4; k++) if (iqr.get(k) != 0.0 || sd.get(k) != 0.0) return "a cell of halfIQR is " + iqr.get(k) + ", one of sd is " + sd.get(k);
            return null;
        });

        System.out.println("== 3. The miner with a TF map and the TF null table ==");
        final Run valid = miner("miner-every-gene-in-the-map", mapAll, "1,2,3,4/1,2,3");
        observeMiner(valid);
        check(valid.label, "the run ends by itself with exit 0, nothing on standard error, its four output files and no failure report", () -> {
            if (valid.timedOut || valid.exit != 0 || valid.errLines().length != 0) return valid.ending() + ", " + valid.errLines().length + " lines on standard error";
            for (String n : NORMAL) if (!new File(valid.dir, n).isFile()) return n + " is missing";
            return new File(valid.dir, REPORT).exists() ? "a failure report is there" : null;
        });
        check(valid.label, "the TF part was scored: the trajectory has the column TF_crit, and every block has a finite value above 0 in it", () -> {
            String[] lines = read(new File(valid.dir, TOP)).split("\n");
            //the first line starts with the parameter path, so its names stand one place to the right of the values
            int column = Arrays.asList(lines[0].split("\t")).indexOf("TF_crit") - 1;
            int rows = 0;
            for (int k = 1; k < lines.length; k++) {
                String[] f = lines[k].split("\t");
                if (!f[0].matches("[0-9]+")) continue;
                double v = Double.parseDouble(f[column]);
                if (Double.isNaN(v) || Double.isInfinite(v) || v <= 0) return "row " + f[0] + " has " + f[column];
                rows++;
            }
            return column >= 0 && rows > 0 ? null : "no column, or no row";
        });
        File keepMiner = new File(keep, "miner-every-gene-in-the-map");
        keepMiner.mkdirs();
        for (String n : new String[]{FULL, PRE, TOP})
            if (new File(valid.dir, n).isFile()) write(new File(keepMiner, n.replace(".txt", ".body.txt")), body(new File(valid.dir, n)));
        if (new File(valid.dir, PRM).isFile()) write(new File(keepMiner, PRM), portable(read(new File(valid.dir, PRM)).replace(valid.dir.getPath(), "OUT")));

        //the starting block has no gene among the five of the map
        final Run outside = miner("miner-start-block-outside-the-map", mapPart, "6,7,8,9/1,2,3");
        observeMiner(outside);
        undefinedInMiner(outside, "starting block", "the TF score of the block is undefined: " + String.format(NO_GENE, 4), "6,7,8,9/1,2,3");
        //The map holds one gene, g05, and the search starts on a block with it. A candidate that
        //drops that gene has no gene in the map: it is skipped and counted, and the search goes on.
        final Run reached = miner("miner-search-reaches-a-block-outside-the-map", mapOne, "5,6,7,8/1,2,3");
        observeMiner(reached);
        searchWentOn(reached, "5");
        //the same search, and the run cannot write its trajectory: the failure report holds the count
        final Run reachedThenFailed = miner("miner-search-skips-candidates-and-cannot-write-the-trajectory", mapOne, "5,6,7,8/1,2,3", true, false, 0, true);
        reachedThenFailed.owesFailure = true;
        observeMiner(reachedThenFailed);
        check(reachedThenFailed.label, "the run ends with status 3 and one failure line of the stage output, and its failure report holds the row of the skipped candidates with the count of the run above", () -> {
            String[] f = fields(reachedThenFailed.line());
            File report = new File(reachedThenFailed.dir, REPORT);
            if (reachedThenFailed.timedOut || reachedThenFailed.exit != 3 || f == null || !report.isFile()) return reachedThenFailed.ending() + ", " + reachedThenFailed.errLines().length + " lines on standard error";
            return f[2].equals("output") && skipped(reached) > 0 && read(report).contains("\nundefined candidate scores skipped: " + skipped(reached) + "\n") ? null : "the report has no such row; the count of the other run is " + skipped(reached);
        });
        //MinerFast itself: the command RunMinerFast runs Miner (issue 45), so these two runs start
        //the class of the tests that builds RunMinerBackFast.
        //From this starting block the search of master leaves the map in MinerFast as well.
        final Run fastReached = miner("fast-search-reaches-a-block-outside-the-map", mapOne, "1,5/1,2,3", true, true, 0, false);
        observeMiner(fastReached);
        ranFast(fastReached);
        searchWentOn(fastReached, "5");
        final Run fastOutside = miner("fast-start-block-outside-the-map", mapPart, "6,7,8,9/1,2,3", true, true, 0, false);
        observeMiner(fastOutside);
        ranFast(fastOutside);
        undefinedInMiner(fastOutside, "starting block", "the TF score of the block is undefined: " + String.format(NO_GENE, 4), "6,7,8,9/1,2,3");
        //A score that is undefined for another cause, in a miner: the one TF of the map has an
        //infinite rank for every gene, so the starting block has no finite score. Master builds
        //the R call with -Infinity in it, which R cannot read.
        final Run infiniteStart = miner("miner-start-block-with-an-infinite-rank", new File(testDir, "fixture/tf_map_infinite_rank.txt").getPath(), "1,2,3,4/1,2,3");
        observeMiner(infiniteStart);
        undefinedInMiner(infiniteStart, "starting block", "the TF score of the block is undefined: the mean ranks of its 4 genes in the TF map give no finite score: the smallest mean ranks found are Infinity", "1,2,3,4/1,2,3");
        //A lookup that cannot be made, at a candidate: six gene labels for the fourteen genes, and
        //a starting block inside them. A candidate that adds a later gene is thrown by the helper.
        //That is not an undefined score: it ends the run.
        final Run candidateLookup = miner("miner-a-candidate-outside-the-gene-labels", mapAll, "1,2,3,4/1,2,3", true, false, 6, false);
        candidateLookup.owesFailure = true;
        observeMiner(candidateLookup);
        check(candidateLookup.label, "the run ends with status 1 and one failure line of nine fields, at a candidate, with the reason of the helper: a gene of the block is outside the 6 gene labels; the failure report is written", () -> {
            String[] f = fields(candidateLookup.line());
            if (candidateLookup.timedOut || candidateLookup.exit != 1 || f == null) return candidateLookup.ending() + ", " + candidateLookup.errLines().length + " lines on standard error";
            return f[2].equals("candidate pre-criterion") && f[3].matches("java\\.lang\\.IllegalArgumentException: " + Pattern.quote(PREFIX) + "gene ([7-9]|1[0-4]) of the block is outside the 6 gene labels")
                    && f[5].matches("[0-9,]+/[0-9,]+") && new File(candidateLookup.dir, REPORT).isFile() ? null : candidateLookup.line();
        });

        //The value in the text of the R call. At debug 0 the calls are not printed, so two runs
        //have a pcauchy that fails: the p-value cannot be read then, and the failure line of that
        //holds the call. With a start block in the map the call holds the TF score. With a
        //start block outside the map there must be no call: the run ends before it is built.
        final Run callInside = miner("miner-p-value-fails-and-a-start-block-in-the-map", mapPart, "1,2,3,4/1,2,3", false);
        callInside.owesFailure = true;
        observeMiner(callInside);
        check(callInside.label, "the run ends with status 1 and one failure line whose call is the R call of the TF p-value with the TF score of the block, a number below 1", () -> {
            String[] f = fields(callInside.line());
            if (callInside.timedOut || callInside.exit != 1 || f == null) return callInside.ending() + ", " + callInside.errLines().length + " lines on standard error";
            Matcher m = Pattern.compile("^pcauchy\\((0\\.[0-9]+),nullTFData\\[1\\],nullTFData\\[2\\]\\)$").matcher(f[4]);
            return f[3].equals("R returned no result for the TF criterion") && m.matches() && f[5].equals("1,2,3,4/1,2,3") ? null : callInside.line();
        });
        final Run callOutside = miner("miner-p-value-fails-and-a-start-block-outside-the-map", mapPart, "6,7,8,9/1,2,3", false);
        observeMiner(callOutside);
        undefinedInMiner(callOutside, "starting block", "the TF score of the block is undefined: " + String.format(NO_GENE, 4), "6,7,8,9/1,2,3");

        //A lookup that cannot be made, in a command. The miner reads the gene labels from the
        //file beside the expression data. Here that file holds three labels for the fourteen
        //genes, and the starting block holds gene 4: the helper throws, and the failure path
        //of the miner reports it.
        final File shortDir = new File(work, "miner-fewer-gene-labels-than-genes");
        if (!shortDir.mkdirs()) throw new IllegalStateException("cannot create " + shortDir);
        Files.copy(new File(fixtures, "expr_main.txt").toPath(), new File(shortDir, "expr_main.txt").toPath());
        Files.copy(new File(fixtures, "expr_main_expids.txt").toPath(), new File(shortDir, "expr_main_expids.txt").toPath());
        String[] labelLines = read(new File(fixtures, "expr_main_geneids.txt")).split("\n");
        write(new File(shortDir, "expr_main_geneids.txt"), String.join("\n", Arrays.copyOf(labelLines, 3)) + "\n");
        String shortParams = withMAXTF(read(new File(fixture11, "params_main.template.txt")), false).replace("__OUTDIR__", shortDir.getPath())
                .replace("EXPR_DATA_PATH = __FIXDIR__/expr_main.txt", "EXPR_DATA_PATH = " + new File(shortDir, "expr_main.txt").getPath()).replace("__FIXDIR__", fixtures.getPath()).replace("__RMETHODS__", minerR)
                .replace("TFTARGETMAP_PATH =  #TF target map file", "TFTARGETMAP_PATH = " + mapAll + " #TF target map file\nMEANTF_PATH = " + new File(fixture11, "null_table_mean.txt").getPath() + " #\nSDTF_PATH = "
                        + new File(fixture11, "null_table_halfIQR.txt").getPath() + " #");
        write(new File(shortDir, "params.txt"), shortParams);
        List<String> shortCmd = javaWithR();
        shortCmd.addAll(Arrays.asList("DataMining.RunMiner", "-param", new File(shortDir, "params.txt").getPath(), "-debug", "0"));
        final Run shortLabels = child(shortDir.getName(), shortDir, shortCmd, new File(shortDir, "stdout.log"), new File(shortDir, "stderr.log"));
        shortLabels.owesFailure = true;
        System.out.println(portable("RUN " + shortLabels.label + ": RunMiner, three gene labels for fourteen genes, " + shortLabels.ending()));
        observeMiner(shortLabels);
        check(shortLabels.label, "the run ends with status 1 and one failure line of nine fields, at the starting block, with the reason of the helper: gene 4 of the block is outside the 3 gene labels; the failure report is written", () -> {
            String[] f = fields(shortLabels.line());
            if (shortLabels.timedOut || shortLabels.exit != 1 || f == null) return shortLabels.ending() + ", " + shortLabels.errLines().length + " lines on standard error";
            return f[2].equals("starting block") && f[3].equals("java.lang.IllegalArgumentException: " + PREFIX + "gene 4 of the block is outside the 3 gene labels") && f[5].equals("1,2,3,4/1,2,3")
                    && new File(shortDir, REPORT).isFile() ? null : shortLabels.line();
        });

        System.out.println("== 4. AnnotateSet with the TF map of five genes ==");
        //Two blocks inside the map: each gets its ten files, with the two TFs of its places in the TF cloud.
        final Run annotInside = annotate("annotate-two-blocks-in-the-map", "blocks_inside.txt", mapPart);
        observeAnnotate(annotInside);
        check(annotInside.label, "the run ends by itself with exit 0 and nothing on standard error, and each of the two blocks has its ten files", () -> {
            if (annotInside.timedOut || annotInside.exit != 0 || annotInside.errLines().length != 0) return annotInside.ending() + ", " + annotInside.errLines().length + " lines on standard error";
            String missing = missing(annotInside, "1", true) + missing(annotInside, "2", true);
            return missing.length() == 0 && annotInside.files("out").size() == 20 ? null : "missing:" + missing + "; files " + annotInside.files("out").size();
        });
        //In the second block, the genes 2, 3 and 5, t1 and t3 have the same mean rank, a third, and
        //it is the smallest. Since issue 145 both take a place; before, t2 took the second.
        check(annotInside.label, "the TF cloud of the first block names t2 and t3, and that of the second t1 and t3: the TFs of the two places", () ->
                cloud(annotInside, "1").equals("[t2_, _t3]") && cloud(annotInside, "2").equals("[t1_, _t3]") ? null : cloud(annotInside, "1") + " and " + cloud(annotInside, "2"));
        File keepAnnot = new File(keep, "annotate-two-blocks-in-the-map");
        keepAnnot.mkdirs();
        for (String n : annotInside.files("out")) Files.copy(new File(annotInside.dir, "out/" + n).toPath(), new File(keepAnnot, n).toPath());

        //The same two blocks with a block outside the map between them. That block has no TF
        //label: it gets no TF cloud and its other files, and the run goes on to the next block.
        final Run annotOutside = annotate("annotate-a-block-outside-the-map-between-two-inside", "blocks_three.txt", mapPart);
        observeAnnotate(annotOutside);
        check(annotOutside.label, "the run ends by itself with exit 0 and nothing on standard error", () ->
                !annotOutside.timedOut && annotOutside.exit == 0 && annotOutside.errLines().length == 0 ? null
                        : annotOutside.ending() + ", " + annotOutside.errLines().length + " lines on standard error" + (annotOutside.errLines().length > 0 ? ": " + annotOutside.errLines()[0] : ""));
        check(annotOutside.label, "the block outside the map, the second, gets no file 2_TFEXP_cloud.txt", () ->
                new File(annotOutside.dir, "out/2_TFEXP_cloud.txt").exists() ? "the file is there and holds " + cloud(annotOutside, "2") : null);
        check(annotOutside.label, "that block has its nine other files", () -> {
            String missing = missing(annotOutside, "2", false);
            return missing.length() == 0 ? null : "missing:" + missing;
        });
        check(annotOutside.label, "the run goes on: the block after it has its ten files, and its TF cloud names t1 and t3", () -> {
            String missing = missing(annotOutside, "3", true);
            return missing.length() == 0 && cloud(annotOutside, "3").equals("[t1_, _t3]") ? null : "missing:" + missing + "; the cloud holds " + cloud(annotOutside, "3");
        });
        check(annotOutside.label, "the two blocks inside the map have the files of the run without the block between them, byte for byte (the first line of the text data, which holds the number of the block, apart)", () -> {
            String[][] pairs = {{"1", "1"}, {"3", "2"}};
            for (String[] p : pairs)
                for (String n : ANNOTATION) {
                    File a = new File(annotOutside.dir, "out/" + p[0] + n), b = new File(annotInside.dir, "out/" + p[1] + n);
                    if (!a.isFile() || !b.isFile()) return p[0] + n + " or " + p[1] + n + " is missing";
                    String ta = read(a), tb = read(b);
                    if (n.equals("_textdata.txt")) {
                        ta = ta.substring(ta.indexOf('\n') + 1);
                        tb = tb.substring(tb.indexOf('\n') + 1);
                    }
                    if (!ta.equals(tb)) return p[0] + n + " differs from " + p[1] + n;
                }
            return null;
        });

        System.out.println("== every run ==");
        check("all-runs", "every run ended by itself, inside the time allowed", () -> {
            List<String> stopped = new ArrayList<String>();
            for (Run one : RUNS) if (one.timedOut) stopped.add(one.label);
            return stopped.isEmpty() ? null : stopped.toString();
        });
        check("all-runs", "no run that failed ended with status 0: not one that the tests expect to fail, not one that printed a failure line or a stack trace, and not one that ended inside the helper", () -> {
            List<String> wrong = new ArrayList<String>();
            for (Run one : RUNS) {
                if (one.timedOut || one.exit != 0) continue;
                boolean failed = one.owesFailure || one.stderr.contains("MAK FAILED") || one.stdout.contains("MAK FAILED") || one.stderr.contains("Exception")
                        || (one.label.startsWith("helper ") && !one.stdout.contains("ISSUE98 DONE "));
                if (failed) wrong.add(one.label);
            }
            return wrong.isEmpty() ? null : wrong.toString();
        });
        check("all-runs", "no output of any run holds the text of an R call with a TF value that is no number: pcauchy(NaN or pcauchy(Infinity", () -> {
            List<String> wrong = new ArrayList<String>();
            for (Run one : RUNS) {
                String all = one.stdout + one.stderr;
                File report = new File(one.dir, REPORT);
                if (report.isFile()) all += read(report);
                if (all.contains("pcauchy(NaN") || all.contains("pcauchy(Infinity") || all.contains("pcauchy(-Infinity")) wrong.add(one.label);
            }
            return wrong.isEmpty() ? null : wrong.toString();
        });
    }
}
