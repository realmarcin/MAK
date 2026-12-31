// Date: 2026-12-25, extended 2026-12-26 (twice)
// Issue: realmarcin/MAK #11 (score validation and failure propagation), with part of #4, and
//        #48, #49, #50, #58, #59, #60, #62, #64, #82.
// Purpose: Child-process regression tests. Each test runs the real DataMining.RunMiner, or
//        DataMining.RunMinerSeries, as a separate process on a small synthetic fixture and
//        checks the exit status, the standard error line, and which files exist afterwards.
//        Failures are injected through an R methods file that sources the real Miner.R and
//        wraps Critp.final (some modes replace one more function); the wrapper prints a marker,
//        and every test with an injection first proves that it fired. The sparse-column run
//        and the feature and TF runs inject nothing and use the real Critp.final. A run that is
//        killed for running too long fails every check about its outcome; the set-up checks,
//        which only show that the injection fired, can still pass for it. A thread dump of
//        such a run cannot be taken from here: with R embedded, the Java attach mechanism is
//        refused.
// Inputs: system properties issue11.jar (MAK jar under test), issue11.jriDir (JRI.jar and
//        libjri), issue11.work (new directory for the runs), issue11.fixtures (directory with
//        the generated fixture files), issue11.testDir (this directory), issue11.minerR (the
//        real Miner.R). The environment must carry R_HOME, and R_LIBS if needed.
// Outputs: one directory per run under issue11.work with params.txt, stdout.log, stderr.log and
//        whatever the run wrote; issue11.work/valid-outputs and issue11.work/featnonull-outputs
//        with the three result files of the valid run and of the featnonull run without a null
//        table, minus their first header line; one PASS or FAIL line per check and a summary
//        line on standard output. Exit status 0 when every check passes, 1 when a check fails,
//        2 when the tests could not run.
// Run it through issue11_run_tests.sh in this directory.

import java.io.File;
import java.io.FileOutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.concurrent.TimeUnit;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

public class Issue11ChildRuns {
    static final int TIMEOUT_SECONDS = 60;
    /* a killed process must be gone within this time, or the tests stop */
    static final int KILL_SECONDS = 20;
    static final String STEM = "fx_20261225_-1";
    static final String REPORT = STEM + "_run_failed.txt";
    /* the four output files of a completed run of the main fixture */
    static final String[] NORMAL = {STEM + "_pre_top100.txt", STEM + "_S_1_full_top100.txt", STEM + "_S_1_toplist.txt", STEM + "_sesi_parameters.txt"};
    static final String[] KINDS = {"_pre_top100.txt", "_full_top100.txt", "_toplist.txt", "_parameters.txt"};
    /* The R calls MAK sends for the two criteria of the main fixture: the preliminary criterion
       of its first stage (MSECnonull) and the full criterion (FEMCnonull). */
    static final String NULLS = "nullMeanData,nullMSEData,nullRegData,nullBinaryData,nullKendData,nullCorData,nullEucData,nullSpearData,nullInteractData,";
    static final String CALL_PRE = "Critp.final(Ic,Jc," + NULLS + "useNull=c(TRUE,FALSE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE),ECindex=1,ERegindex=-1,"
            + "KendARCind=-1,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=3,RegARCind=-1,BinaryARCind=-1,"
            + "InterI=FALSE,Invert=1,meanOnly=0,useAbs=c(0,0,0),frxnsign=F)";
    static final String CALL_FULL = "Critp.final(Ic,Jc," + NULLS + "useNull=c(TRUE,TRUE,FALSE,TRUE,TRUE,TRUE,TRUE,TRUE),ECindex=-1,ERegindex=2,"
            + "KendARCind=-1,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=-1,RegARCind=3,BinaryARCind=-1,"
            + "InterI=FALSE,Invert=0,meanOnly=0,useAbs=c(0,0,0),frxnsign=F)";
    /* blocks in the trajectory of the main fixture when its second stage starts */
    static final int STAGE2_BLOCKS = 6;
    /* the trajectory rows of the valid run of the main fixture */
    static String[] validRows = null;
    static int pass = 0;
    static int fail = 0;
    static File work, fixtures, testDir;
    static String jar, jriDir, minerR;

    /* What one child run left behind. */
    static final class Run {
        String name;
        File dir;
        /* where the run writes its results: the run directory, or the regulon directory of a series */
        File out;
        int exit;
        boolean timedOut;
        String stdout, stderr;
        List<String> files;

        boolean marker(String text) {
            return stdout.contains("ISSUE11 INJECT FILE LOADED") && stdout.contains(text);
        }

        String[] errLines() {
            String s = stderr.trim();
            return s.length() == 0 ? new String[0] : s.split("\n");
        }

        boolean has(String file) {
            return files.contains(file);
        }

        /* one file of each of the four kinds a completed run writes */
        boolean fourOutputs() {
            for (int k = 0; k < KINDS.length; k++) {
                int n = 0;
                for (int i = 0; i < files.size(); i++)
                    if (files.get(i).endsWith(KINDS[k])) n++;
                if (n != 1) return false;
            }
            return true;
        }

        String normalWritten() {
            StringBuffer sb = new StringBuffer();
            for (int i = 0; i < files.size(); i++) {
                String f = files.get(i);
                if (f.contains("toplist.txt") || f.contains("top100.txt") || f.contains("_parameters.txt"))
                    sb.append(sb.length() == 0 ? "" : ", ").append(f);
            }
            return sb.length() == 0 ? "none" : sb.toString();
        }

        String report() throws Exception {
            File f = new File(out, REPORT);
            return f.isFile() ? read(f) : null;
        }

        String seen() {
            return "[exit " + exit + (timedOut ? " (timed out)" : "") + "; stderr lines " + errLines().length
                    + (errLines().length > 0 ? ": " + errLines()[0] : "") + "; normal outputs " + normalWritten()
                    + "; report " + (has(REPORT) ? "present" : "absent") + "]";
        }
    }

    static void check(boolean ok, String what) {
        if (ok) pass++;
        else fail++;
        System.out.println((ok ? "PASS " : "FAIL ") + what);
    }

    static void sanity(boolean ok, String what) {
        check(ok, "SANITY " + what);
    }

    static String read(File f) throws Exception {
        return new String(Files.readAllBytes(f.toPath()), StandardCharsets.UTF_8);
    }

    static void write(File f, String s) throws Exception {
        FileOutputStream o = new FileOutputStream(f);
        o.write(s.getBytes(StandardCharsets.UTF_8));
        o.close();
    }

    static String sha256(File f) throws Exception {
        byte[] d = MessageDigest.getInstance("SHA-256").digest(Files.readAllBytes(f.toPath()));
        StringBuffer sb = new StringBuffer();
        for (int i = 0; i < d.length; i++) sb.append(String.format("%02x", d[i] & 0xff));
        return sb.toString();
    }

    static String need(String property) {
        String v = System.getProperty(property);
        if (v == null || v.length() == 0) throw new IllegalStateException("missing -D" + property);
        return v;
    }

    /* What one run needs beyond the main fixture. template: params_main or params_sparse;
       inject and at: mode of the R methods file; earlier: file names to create before the run,
       with known content; heap: the Java heap limit of the run; edits: replacements in the
       parameter text, where __RUNDIR__ is the run directory and __TESTFIX__ the fixture
       directory of the tests; empty: empty files to create in the run directory; series: run
       RunMinerSeries on the regulon fixture instead of RunMiner. */
    static final class Spec {
        final String name;
        String template = "params_main", inject = "none", heap = "1G";
        int at = 0;
        String[] earlier = null;
        boolean series = false;
        List<String[]> edits = new ArrayList<String[]>();
        List<String> empty = new ArrayList<String>();

        Spec(String name) {
            this.name = name;
        }

        Spec inject(String mode, int at) {
            this.inject = mode;
            this.at = at;
            return this;
        }

        Spec edit(String from, String to) {
            edits.add(new String[]{from, to});
            return this;
        }

        Spec emptyFile(String file) {
            empty.add(file);
            return this;
        }

        Spec series() {
            series = true;
            return this;
        }

        /* feature data and the criterion; table: the two null-table files, or null for two
           empty files, which leave MAK without a feature null table */
        Spec features(int criterion, boolean table) {
            edit("FEAT_DATA_PATH =  #", "FEAT_DATA_PATH = __TESTFIX__/feat_main.txt #");
            edit("CRIT_TYPE_INDEX = 198 ", "CRIT_TYPE_INDEX = " + criterion + " ");
            edit("TFTARGETMAP_PATH =  #TF target map file", "TFTARGETMAP_PATH =  #TF target map file\nMEANFEAT_PATH = "
                    + (table ? "__TESTFIX__/null_table_mean.txt" : "__RUNDIR__/no_table_mean.txt") + " #\nSDFEAT_PATH = "
                    + (table ? "__TESTFIX__/null_table_halfIQR.txt" : "__RUNDIR__/no_table_halfIQR.txt") + " #");
            if (!table) emptyFile("no_table_mean.txt").emptyFile("no_table_halfIQR.txt");
            return this;
        }

        /* a TF map, with the two null-table files, and MAXTF, number 213, as both criteria: since
           issue 184 a map alone does not make a search score TF */
        Spec tfMap() {
            edit("PRECRIT_TYPE_INDEX = 38 ", "PRECRIT_TYPE_INDEX = 213 ");
            edit("CRIT_TYPE_INDEX = 198 ", "CRIT_TYPE_INDEX = 213 ");
            edit("TFTARGETMAP_PATH =  #TF target map file", "TFTARGETMAP_PATH = __TESTFIX__/tf_map.txt #TF target map file\nMEANTF_PATH = "
                    + "__TESTFIX__/null_table_mean.txt #\nSDTF_PATH = __TESTFIX__/null_table_halfIQR.txt #");
            return this;
        }
    }

    static Run run(String name, String template, String inject, int at, String[] earlier, String heap) throws Exception {
        Spec s = new Spec(name).inject(inject, at);
        s.template = template;
        s.earlier = earlier;
        s.heap = heap;
        return run(s);
    }

    /* Runs RunMiner, or RunMinerSeries, once. */
    static Run run(Spec s) throws Exception {
        final String name = s.name, inject = s.inject, heap = s.heap;
        final int at = s.at;
        final String[] earlier = s.earlier;
        Run r = new Run();
        r.name = name;
        r.dir = new File(work, name);
        // the series writes into a directory named after the regulon, relative to where it runs
        r.out = s.series ? new File(r.dir, "REGA") : r.dir;
        if (!r.dir.mkdirs()) throw new IllegalStateException("cannot create " + r.dir);
        String params = read(new File(testDir, "fixture/" + s.template + ".template.txt"))
                .replace("__OUTDIR__", r.dir.getPath())
                .replace("__FIXDIR__", fixtures.getPath())
                .replace("__RMETHODS__", new File(testDir, "fixture/inject_miner.R").getPath());
        for (int i = 0; i < s.edits.size(); i++) {
            String[] e = s.edits.get(i);
            if (!params.contains(e[0])) throw new IllegalStateException("parameter template has no '" + e[0] + "'");
            params = params.replace(e[0], e[1].replace("__RUNDIR__", r.dir.getPath()).replace("__TESTFIX__", new File(testDir, "fixture").getPath()));
        }
        File paramFile = new File(r.dir, "params.txt");
        write(paramFile, params);
        for (int i = 0; i < s.empty.size(); i++)
            write(new File(r.dir, s.empty.get(i)), "");
        if (earlier != null)
            for (int i = 0; i < earlier.length; i++)
                write(new File(r.dir, earlier[i]), "left by an earlier run: " + earlier[i] + "\n");

        List<String> cmd = new ArrayList<String>();
        cmd.add(new File(System.getProperty("java.home"), "bin/java").getPath());
        String spec = System.getProperty("java.specification.version");
        if (!spec.startsWith("1.") && Integer.parseInt(spec) >= 24)
            cmd.add("--enable-native-access=ALL-UNNAMED");
        cmd.add("-Djava.library.path=" + jriDir);
        cmd.add("-Xmx" + heap);
        cmd.add("-cp");
        cmd.add(jar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath());
        cmd.add(s.series ? "DataMining.RunMinerSeries" : "DataMining.RunMiner");
        cmd.add("-param");
        cmd.add(paramFile.getPath());
        if (s.series) {
            cmd.add("-regulons");
            cmd.add(new File(testDir, "fixture/regulons.txt").getPath());
            cmd.add("-dataset");
            cmd.add(new File(fixtures, "expr_main.txt").getPath());
        } else {
            cmd.add("-debug");
            cmd.add("0");
        }
        ProcessBuilder pb = new ProcessBuilder(cmd);
        pb.directory(r.dir);
        Map<String, String> env = pb.environment();
        env.remove("CLASSPATH");
        env.put("MAK_ISSUE11_MINER_R", minerR);
        env.put("MAK_ISSUE11_INJECT", inject);
        env.put("MAK_ISSUE11_AT", String.valueOf(at));
        File out = new File(r.dir, "stdout.log");
        File err = new File(r.dir, "stderr.log");
        pb.redirectInput(new File("/dev/null"));
        pb.redirectOutput(out);
        pb.redirectError(err);
        Process p = pb.start();
        if (p.waitFor(TIMEOUT_SECONDS, TimeUnit.SECONDS)) {
            r.exit = p.exitValue();
        } else {
            p.destroyForcibly();
            if (!p.waitFor(KILL_SECONDS, TimeUnit.SECONDS))
                throw new IllegalStateException("the process of run " + name + " was killed and is still there after " + KILL_SECONDS + " s");
            r.timedOut = true;
            r.exit = -1;
        }
        r.stdout = read(out);
        r.stderr = read(err);
        String[] names = r.out.isDirectory() ? r.out.list() : new String[0];
        Arrays.sort(names);
        r.files = new ArrayList<String>(Arrays.asList(names));
        System.out.println("RUN " + name + ": inject " + inject + " at " + at + ", exit " + r.exit + (r.timedOut ? " (timed out)" : "")
                + ", files " + r.files);
        return r;
    }

    /* The block named by the injection marker, for example 1,2,3,4/1,2,3. */
    static String markerBlock(Run r) {
        Matcher m = Pattern.compile("ISSUE11 INJECTION FIRED \\S+ .*block ([0-9,]+/[0-9,]+)").matcher(r.stdout);
        return m.find() ? m.group(1) : null;
    }

    /* The fields of a failure line, or null if the line is not in the fixed format: the seven
       fields up to the R error, then the start and the report, which the line has since issue
       54 and which are null for a line without them. The R error ends where those two begin. */
    static String[] fields(String line) {
        Matcher m = Pattern.compile("^MAK FAILED exit=(\\d+); sequence=(.*?); stage=(.*?); reason=(.*?); call=(.*?); block=(.*?); R error=(.*?)(?:; start=([^;]*); report=([^;]*))?$").matcher(line);
        if (!m.matches()) return null;
        return new String[]{m.group(1), m.group(2), m.group(3), m.group(4), m.group(5), m.group(6), m.group(7), m.group(8), m.group(9)};
    }

    /* The trajectory rows of a failure report: the lines after "trajectory so far" and its
       column header, up to the stack trace. */
    static String[] reportRows(String report) {
        List<String> rows = new ArrayList<String>();
        String[] lines = report.split("\n", -1);
        int i = 0;
        while (i < lines.length && !lines[i].startsWith("trajectory so far: ")) i++;
        for (i++; i < lines.length && !lines[i].equals("stack trace:"); i++)
            if (lines[i].length() > 0 && !lines[i].startsWith("number\t")) rows.add(lines[i]);
        return rows.toArray(new String[0]);
    }

    /* The checks every failed run must meet: exit 1 within the time limit, one line on standard
       error in the fixed format, a report carrying the same line and the trajectory so far, and
       no normal output. blocks is the exact number of blocks the trajectory held when the run
       failed. start is null for a run of the main fixture: the rows of its report must then be
       the first rows of the valid run's trajectory, byte for byte. For a run on other input
       start is its starting block, which the first row must show. earlier is true for the run
       that starts with output files left by an earlier run: those must be unchanged. A run
       that was killed for running too long fails every one of these checks. */
    static void failedRun(Run r, String what, String linePattern, int blocks, boolean earlier) throws Exception {
        failedRun(r, what, linePattern, blocks, earlier, null);
    }

    static void failedRun(Run r, String what, String linePattern, int blocks, boolean earlier, String start) throws Exception {
        boolean done = !r.timedOut;
        check(done && r.exit == 1, what + " exits 1 " + r.seen());
        String[] lines = r.errLines();
        // Since issue 54 the line of a failed miner run ends with the start and with the path of
        // its report, as the parameter file gives the output directory: the run directory, or
        // the regulon directory of a series, which is relative to where the series runs.
        String tail = "; start=1 of 1; report=" + Pattern.quote((r.out.equals(r.dir) ? r.dir.getPath() : r.out.getName()) + "/" + REPORT);
        boolean one = done && lines.length == 1 && Pattern.compile(linePattern + tail).matcher(lines[0]).matches();
        check(one, what + " writes one line to standard error in the fixed format [" + (lines.length == 0 ? "nothing" : lines[0]) + "]");
        String report = r.report();
        String[] f = lines.length == 1 ? fields(lines[0]) : null;
        String[] rows = report == null ? new String[0] : reportRows(report);
        boolean sameRows = rows.length == blocks;
        for (int i = 0; i < blocks && sameRows; i++)
            sameRows = start == null ? validRows != null && i < validRows.length && rows[i].equals(validRows[i])
                    : i > 0 || rows[i].contains("\t" + start + "\t");
        boolean reported = done && report != null && lines.length == 1 && report.startsWith(lines[0] + "\n")
                && report.contains("\ntrajectory so far: " + blocks + " blocks\n")
                && f != null && report.contains("\nrun sequence: " + f[1] + "\n")
                && report.contains("\nstage: " + f[2] + "\n") && report.contains("\nreason: ")
                && sameRows;
        check(reported, what + " writes the failure report " + REPORT + " with the same line, the run sequence, the stage, the reason and "
                + (start == null ? "the first " + blocks + " of the valid run's trajectory rows [" : blocks + " trajectory rows from block " + start + " [")
                + (report == null ? "no report" : report.split("\n").length + " lines, " + rows.length + " rows") + "]");
        if (earlier) {
            boolean same = done;
            for (int i = 0; i < NORMAL.length && same; i++) {
                File e = new File(r.dir, NORMAL[i]);
                same = e.isFile() && read(e).equals("left by an earlier run: " + NORMAL[i] + "\n");
            }
            check(same, what + " leaves the output files of the earlier run byte-identical " + r.seen());
        } else {
            check(done && r.exit == 1 && r.normalWritten().equals("none"), what + " writes none of the normal output files [" + r.normalWritten()
                    + (done ? "" : "; the run was killed") + "]");
        }
    }

    /* The failure line names the RUN_SEQUENCE stage and round, the step, the block and the R call
       exactly. */
    static void exactLine(Run r, String what, String sequence, String stage, String call, String block) {
        String[] lines = r.errLines();
        String[] f = lines.length == 1 ? fields(lines[0]) : null;
        boolean ok = !r.timedOut && f != null && f[1].equals(sequence) && f[2].equals(stage) && f[4].equals(call) && f[5].equals(block);
        check(ok, what + " names sequence '" + sequence + "', stage '" + stage + "', block " + block + " and the R call that was sent ["
                + (f == null ? (lines.length == 0 ? "nothing" : lines[0]) : "sequence=" + f[1] + "; stage=" + f[2] + "; block=" + f[5] + "; call=" + f[4]) + "]");
    }

    /* A run in which one candidate has an undefined score completes, counts the candidate, and
       keeps it out of both rankings and the trajectory. */
    static void skippedRun(Run r, String what) throws Exception {
        boolean done = !r.timedOut;
        check(done && r.exit == 0 && r.fourOutputs() && !r.has(REPORT) && r.errLines().length == 0,
                what + " completes with its four output files " + r.seen());
        check(done && r.stdout.contains("\nundefined candidate scores skipped: 1\n"), what + " reports one skipped candidate");
        String skipped = markerBlock(r);
        boolean absent = done && skipped != null && r.fourOutputs();
        for (int i = 0; i < r.files.size() && absent; i++) {
            String f = r.files.get(i);
            if (f.endsWith("top100.txt") || f.endsWith("toplist.txt"))
                absent = !read(new File(r.out, f)).contains("\t" + skipped + "\t");
        }
        check(absent, what + ": the skipped candidate " + skipped + " is in neither ranking nor the trajectory");
    }

    /* Keeps the three result files of a run, without their first line (it holds the parameter
       path and the run time), so that two builds can be compared byte for byte. */
    static void keepBodies(Run r, String dirName) throws Exception {
        File keep = new File(work, dirName);
        if (!keep.mkdirs()) throw new IllegalStateException("cannot create " + keep);
        for (int i = 0; i < r.files.size(); i++) {
            String n = r.files.get(i);
            if (n.endsWith("top100.txt") || n.endsWith("toplist.txt")) {
                String s = read(new File(r.out, n));
                write(new File(keep, n.replace(".txt", ".body.txt")), s.substring(s.indexOf('\n') + 1));
            }
        }
    }

    /* The data rows of the one result file of a run whose name ends with the given text. */
    static String[] rows(Run r, String ending) throws Exception {
        List<String> rows = new ArrayList<String>();
        for (int i = 0; i < r.files.size(); i++)
            if (r.files.get(i).endsWith(ending)) {
                String[] lines = read(new File(r.out, r.files.get(i))).split("\n");
                for (int k = 1; k < lines.length; k++)
                    if (lines[k].length() > 0) rows.add(lines[k]);
            }
        return rows.toArray(new String[0]);
    }

    /* The result files of two runs, without their first line, are the same. */
    static boolean sameBodies(Run a, Run b) throws Exception {
        String[] endings = {"_pre_top100.txt", "_full_top100.txt", "_toplist.txt"};
        for (int i = 0; i < endings.length; i++) {
            String[] x = rows(a, endings[i]);
            String[] y = rows(b, endings[i]);
            if (x.length == 0 || !Arrays.equals(x, y)) return false;
        }
        return true;
    }

    /* A run that is expected to complete: exit 0 within the time limit, its four output files,
       no failure report. Standard error is a separate check. */
    static void completedRun(Run r, String what) {
        check(!r.timedOut && r.exit == 0 && r.fourOutputs() && !r.has(REPORT), what + " completes with its four output files " + r.seen());
        check(!r.timedOut && r.exit == 0 && r.errLines().length == 0, what + " writes nothing to standard error [" + r.errLines().length + " lines"
                + (r.errLines().length > 0 ? ": " + r.errLines()[0] : "") + "]");
    }

    /* The feature rows of the fixture, by gene number. */
    static int[][] featureFixture() throws Exception {
        String[] lines = read(new File(testDir, "fixture/feat_main.txt")).split("\n");
        int[][] f = new int[lines.length - 1][];
        for (int i = 1; i < lines.length; i++) {
            String[] c = lines[i].split("\t");
            f[i - 1] = new int[c.length - 1];
            for (int k = 1; k < c.length; k++) f[i - 1][k - 1] = Integer.parseInt(c[k]);
        }
        return f;
    }

    /* The raw score of the feature criterion for the genes of a block id: the inverted mean
       pairwise Hamming distance of their feature rows. */
    static double rawFeatureScore(String blockId, int[][] features) {
        String[] g = blockId.substring(0, blockId.indexOf('/')).split(",");
        int pairs = 0;
        int sum = 0;
        for (int i = 0; i < g.length; i++)
            for (int j = i + 1; j < g.length; j++) {
                int[] a = features[Integer.parseInt(g[i]) - 1];
                int[] b = features[Integer.parseInt(g[j]) - 1];
                for (int k = 0; k < a.length; k++)
                    if (a[k] != b[k]) sum++;
                pairs++;
            }
        return 1.0 / ((double) sum / pairs + 1.0);
    }

    /* Every block in the trajectory and in the full ranking of a run has, as its full score, the
       raw feature score of its genes: a finite number within 1e-12 of it. Each of the two files
       must hold rows. Returns the number of blocks checked, -1 if a score differs or is not
       finite, -2 if one of the files has no rows. */
    static int rawFeatureScores(Run r) throws Exception {
        int[][] features = featureFixture();
        int n = 0;
        String[] endings = {"_toplist.txt", "_full_top100.txt"};
        for (int e = 0; e < endings.length; e++) {
            String[] rows = rows(r, endings[e]);
            if (rows.length == 0) return -2;
            for (int i = 0; i < rows.length; i++) {
                String[] c = rows[i].split("\t");
                if (c.length < 6) return -1;
                double saved = Double.parseDouble(c[5]);
                double want = rawFeatureScore(c[2], features);
                // written so that NaN on either side fails
                if (Double.isNaN(saved) || Double.isInfinite(saved) || Double.isNaN(want) || Double.isInfinite(want) || !(Math.abs(saved - want) <= 1e-12)) return -1;
                n++;
            }
        }
        return n;
    }

    public static void main(String[] args) {
        int status;
        try {
            tests();
            System.out.println("ISSUE11 CHILD RUNS SUMMARY pass=" + pass + " fail=" + fail);
            status = fail == 0 ? 0 : 1;
        } catch (Throwable t) {
            System.out.println("ISSUE11 CHILD RUNS ERROR " + t);
            t.printStackTrace(System.out);
            status = 2;
        }
        System.out.flush();
        System.exit(status);
    }

    static void tests() throws Exception {
        jar = new File(need("issue11.jar")).getCanonicalPath();
        jriDir = new File(need("issue11.jriDir")).getCanonicalPath();
        work = new File(need("issue11.work")).getCanonicalFile();
        fixtures = new File(need("issue11.fixtures")).getCanonicalFile();
        testDir = new File(need("issue11.testDir")).getCanonicalFile();
        minerR = new File(need("issue11.minerR")).getCanonicalPath();
        if (work.exists()) throw new IllegalStateException("work directory exists: " + work);
        if (!work.mkdirs()) throw new IllegalStateException("cannot create " + work);
        // Lines of jars built before the sequence field existed still match, so that only the
        // checks about that field fail on them.
        final String head = "MAK FAILED exit=1; (sequence=[^;]*; )?";
        final String call = "call=Critp\\.final\\(Ic,Jc,.*\\)";
        final String injected = "R error=Error in Critp\\.final\\(.* : +issue 11 injected scoring error";
        final String first = "sS stage 1 (s), round 0";
        final String second = "sS stage 2 (S), round 0";

        System.out.println("== A valid run ==");
        Run valid = run("valid", "params_main", "none", 0, null, "1G");
        boolean four = valid.fourOutputs();
        for (int i = 0; i < NORMAL.length; i++) four = four && valid.has(NORMAL[i]);
        sanity(valid.marker("mode none"), "valid run loaded the R methods file of the tests");
        sanity(valid.exit == 0 && four, "valid run exits 0 with its four output files " + valid.seen());
        check(valid.errLines().length == 0 && !valid.has(REPORT), "valid run writes nothing to standard error and no failure report " + valid.seen());
        check(valid.stdout.contains("\nundefined candidate scores skipped: 0\n"), "valid run reports that no candidate was skipped");
        keepBodies(valid, "valid-outputs");
        validRows = rows(valid, "_toplist.txt");
        sanity(validRows.length >= 3 && validRows[0].contains("\t1,2,3,4/1,2,3\t"), "the valid run's trajectory starts on the fixture's block and has at least three blocks ["
                + validRows.length + " rows]");

        System.out.println("== A scoring failure on a candidate ==");
        Run cand = run("score-error-candidate", "params_main", "score-error", 7, null, "1G");
        String block = markerBlock(cand);
        sanity(cand.marker("ISSUE11 INJECTION FIRED score-error evaluation 7 block") && block != null,
                "the injected R error fired on the 7th evaluation, block " + block);
        failedRun(cand, "run with a failed candidate score",
                head + "stage=candidate pre-criterion; reason=R returned no result; " + call + "; block=" + Pattern.quote(String.valueOf(block))
                        + "; " + injected, 1, false);
        exactLine(cand, "run with a failed candidate score", first, "candidate pre-criterion", CALL_PRE, String.valueOf(block));

        System.out.println("== A scoring failure on the full criterion of a shortlisted candidate ==");
        Run full = run("score-error-full", "params_main", "score-error-full", 0, null, "1G");
        String fullBlock = markerBlock(full);
        sanity(full.marker("ISSUE11 INJECTION FIRED score-error-full evaluation") && fullBlock != null,
                "the injected R error fired on the first full-criterion score of a candidate, block " + fullBlock);
        failedRun(full, "run with a failed full-criterion candidate score",
                head + "stage=candidate full criterion; reason=R returned no result; " + call + "; block=" + Pattern.quote(String.valueOf(fullBlock))
                        + "; " + injected, 1, false);
        exactLine(full, "run with a failed full-criterion candidate score", first, "candidate full criterion", CALL_FULL, String.valueOf(fullBlock));

        System.out.println("== A scoring failure on the starting block ==");
        Run start = run("score-error-start", "params_main", "score-error", 1, null, "1G");
        sanity(start.marker("ISSUE11 INJECTION FIRED score-error evaluation 1 block 1,2,3,4/1,2,3"), "the injected R error fired on the starting block");
        failedRun(start, "run with a failed starting-block score",
                head + "stage=starting block; reason=R returned no result; " + call + "; block=1,2,3,4/1,2,3; " + injected, 0, false);
        exactLine(start, "run with a failed starting-block score", first, "starting block", CALL_PRE, "1,2,3,4/1,2,3");

        System.out.println("== A scoring failure in the second stage ==");
        Run stage2 = run("score-error-stage2", "params_main", "score-error-stage2", 0, null, "1G");
        String block2 = markerBlock(stage2);
        sanity(stage2.marker("ISSUE11 INJECTION FIRED score-error-stage2 evaluation") && block2 != null,
                "the injected R error fired in the second stage, block " + block2);
        failedRun(stage2, "run with a failed score in the second stage",
                head + "stage=candidate pre-criterion; reason=R returned no result; " + call + "; block=" + Pattern.quote(String.valueOf(block2))
                        + "; " + injected, STAGE2_BLOCKS, false);
        exactLine(stage2, "run with a failed score in the second stage", second, "candidate pre-criterion", CALL_FULL, String.valueOf(block2));

        System.out.println("== An undefined score on the starting block ==");
        Run nanStart = run("score-nan-start", "params_main", "score-nan", 1, null, "1G");
        sanity(nanStart.marker("ISSUE11 INJECTION FIRED score-nan evaluation 1 block 1,2,3,4/1,2,3"), "the injected NaN score fired on the starting block");
        failedRun(nanStart, "run with an undefined starting-block score",
                head + "stage=starting block; reason=the pre-criterion of the starting block is undefined \\(NaN\\); " + call
                        + "; block=1,2,3,4/1,2,3; R error=none", 0, false);
        exactLine(nanStart, "run with an undefined starting-block score", first, "starting block", CALL_PRE, "1,2,3,4/1,2,3");

        System.out.println("== An infinite preliminary score on a candidate ==");
        Run infCand = run("score-inf-candidate", "params_main", "score-inf", 7, null, "1G");
        sanity(infCand.marker("ISSUE11 INJECTION FIRED score-inf evaluation 7 block"), "the injected infinite score fired on the 7th evaluation, block " + markerBlock(infCand));
        skippedRun(infCand, "run with one infinite candidate score");

        System.out.println("== An undefined full score on a shortlisted candidate ==");
        Run nanFull = run("score-nan-full", "params_main", "score-nan-full", 0, null, "1G");
        sanity(nanFull.marker("ISSUE11 INJECTION FIRED score-nan-full evaluation"),
                "the injected NaN score fired on the first full-criterion score of a candidate, block " + markerBlock(nanFull));
        skippedRun(nanFull, "run with one undefined full candidate score");

        System.out.println("== A rejected move-direction draw ==");
        Run draw = run("rejected-draw", "params_main", "draw-na", 1, null, "1G");
        sanity(draw.marker("ISSUE11 INJECTION FIRED draw-na draw 1"), "the injected NA draw fired");
        failedRun(draw, "run with a rejected draw",
                head + "stage=move selection; reason=java\\.lang\\.IllegalStateException: R returned NA instead of 0 or 1 for rbinom\\(1, 1, [0-9.]+\\); "
                        + "call=none; block=1,2,3,4/1,2,3; R error=none", 1, false);
        exactLine(draw, "run with a rejected draw", first, "move selection", "none", "1,2,3,4/1,2,3");

        System.out.println("== Output files left by an earlier run ==");
        Run earlier = run("earlier-outputs", "params_main", "score-error", 7, NORMAL, "1G");
        String blockE = markerBlock(earlier);
        sanity(earlier.marker("ISSUE11 INJECTION FIRED score-error evaluation 7 block") && blockE != null,
                "the injected R error fired in the run with earlier outputs");
        failedRun(earlier, "failed run in a directory with earlier output files",
                head + "stage=candidate pre-criterion; reason=R returned no result; " + call + "; block=" + Pattern.quote(String.valueOf(blockE))
                        + "; " + injected, 1, true);
        exactLine(earlier, "failed run in a directory with earlier output files", first, "candidate pre-criterion", CALL_PRE, String.valueOf(blockE));

        System.out.println("== An Error during the search ==");
        // The seventh score is a vector too large for the small Java heap of this run, so JRI
        // throws OutOfMemoryError while it reads the result. An Error is not an Exception.
        Run oom = run("error-in-search", "params_main", "score-huge", 7, null, "64m");
        String blockO = markerBlock(oom);
        sanity(oom.marker("ISSUE11 INJECTION FIRED score-huge evaluation 7 block") && blockO != null,
                "the oversized score fired on the 7th evaluation, block " + blockO);
        failedRun(oom, "run with an Error during the search",
                head + "stage=candidate pre-criterion; reason=java\\.lang\\.OutOfMemoryError: .*; " + call + "; block=" + Pattern.quote(String.valueOf(blockO))
                        + "; R error=none", 1, false);
        exactLine(oom, "run with an Error during the search", first, "candidate pre-criterion", CALL_PRE, String.valueOf(blockO));

        System.out.println("== An exception after R has started, outside the search ==");
        // load() does nothing in this run, so the data are missing when MAK reads their
        // dimensions during start-up. That is a NullPointerException before any Miner exists.
        Run startup = run("exception-after-R-started", "params_main", "startup-error", 0, null, "1G");
        sanity(startup.marker("ISSUE11 INJECTION FIRED startup-error load skipped"), "load was skipped after R had started");
        boolean doneS = !startup.timedOut;
        check(doneS && startup.exit == 1, "run with an exception after R has started exits 1 within the time limit " + startup.seen());
        String[] sl = startup.errLines();
        check(doneS && sl.length == 1 && Pattern.compile("MAK FAILED exit=1; sequence=none; stage=outside the search; "
                        + "reason=java\\.lang\\.NullPointerException.*; call=none; block=none; R error=none; start=none; report=none").matcher(sl[0]).matches(),
                "run with an exception after R has started writes one failure line [" + (sl.length == 0 ? "nothing" : sl[0]) + "]");
        check(doneS && startup.exit == 1 && startup.normalWritten().equals("none"),
                "run with an exception after R has started writes none of the normal output files [" + startup.normalWritten() + (doneS ? "" : "; the run was killed") + "]");

        System.out.println("== Sparse column at the end of the data, in the starting block (real Critp.final) ==");
        // Experiment 8 is the last data column and has one observed value in genes 1-5. The
        // missing-value limits of this fixture let the Java trim keep it. FEModel.block then
        // drops it and shifts the selected indices (issue 19, not changed here). What R does
        // with that is recorded, not assumed: the test branches on whether R raised any error.
        Run sparse = run("sparse-last-column", "params_sparse", "sparse", 0, null, "1G");
        boolean reached = sparse.marker("ISSUE11 INJECTION FIRED sparse FEModel.block block 1,2,3,4,5/1,2,8");
        sanity(reached, "the starting block reaches FEModel.block with experiment 8 still selected");
        // The R methods file of the tests puts every real evaluation between two marker lines
        // and says there whether R raised an error. The branch below is chosen by that marker,
        // not by the wording of R's own error output.
        Matcher ended = Pattern.compile("(?m)^ISSUE11 EVALUATION END 1 (NO R ERROR|R ERROR: (.*?))\\s*$").matcher(sparse.stdout);
        boolean evaluated = sparse.stdout.contains("\nISSUE11 EVALUATION BEGIN 1 block 1,2,3,4,5/1,2,8 \n") && ended.find();
        sanity(evaluated, "the first evaluation of the sparse run is the starting block and its outcome was recorded");
        String rText = evaluated && ended.group(2) != null ? ended.group(2).trim() : null;
        System.out.println("OBSERVED sparse last column in a child run: R " + (rText != null ? "raises: " + rText : "raises nothing")
                + "; exit " + sparse.exit + (sparse.timedOut ? " (killed after " + TIMEOUT_SECONDS + " s)" : "") + "; normal outputs " + sparse.normalWritten()
                + "; report " + (sparse.has(REPORT) ? "present" : "absent"));
        if (rText != null) {
            failedRun(sparse, "run whose starting block holds the sparse last column",
                    head + "stage=starting block; reason=R returned no result; " + call
                            + "; block=1,2,3,4,5/1,2,8; R error=.*" + Pattern.quote(rText) + ".*", 0, false, "1,2,3,4,5/1,2,8");
            exactLine(sparse, "run whose starting block holds the sparse last column", "S stage 1 (S), round 0", "starting block", CALL_FULL, "1,2,3,4,5/1,2,8");
        } else {
            // R scores a neighbouring column instead (issue 19): the run is expected to complete.
            check(!sparse.timedOut && sparse.exit == 0 && sparse.fourOutputs() && !sparse.has(REPORT), "run whose starting block holds the sparse last column completes " + sparse.seen());
        }

        System.out.println("== featnonull: the feature criterion without a null table (issue 58) ==");
        // A parameter file cannot name feature data without naming the two feature null tables.
        // Two empty files satisfy it and leave MAK without a table, so R holds
        // nullFeatData <- NULL. Nothing is injected: the real Critp.final and R's own pcauchy.
        Run fnNone = run(new Spec("featnonull-no-table").features(167, false));
        sanity(fnNone.stdout.contains("\nWARNING no meanFeatNull\n") && fnNone.stdout.contains("\nWARNING no sdFeatNull\n"),
                "the featnonull run has feature data and no feature null table");
        completedRun(fnNone, "featnonull run without a feature null table");
        int scored = fnNone.timedOut || fnNone.exit != 0 ? 0 : rawFeatureScores(fnNone);
        check(scored > 0, "featnonull run without a feature null table: the full score of every block in the trajectory and the full ranking is the raw feature score of its genes ["
                + (scored == -1 ? "a score differs or is not finite" : scored == -2 ? "a result file has no rows" : scored + " blocks") + "]");
        if (!fnNone.timedOut && fnNone.exit == 0) keepBodies(fnNone, "featnonull-outputs");
        Run fnTable = run(new Spec("featnonull-with-table").features(167, true));
        completedRun(fnTable, "featnonull run with a feature null table");
        check(!fnNone.timedOut && !fnTable.timedOut && fnNone.exit == 0 && fnTable.exit == 0 && sameBodies(fnNone, fnTable),
                "featnonull gives the same trajectory and rankings with and without a feature null table");

        // Since issue 178 a table without a number is refused at the start, so the p-value fails in R here.
        System.out.println("== feat: a p-value of the calibrated feature criterion that fails in R (issue 58) ==");
        Run featTable = run(new Spec("feat-with-table").features(166, true));
        completedRun(featTable, "feat run with a feature null table");
        Run featNone = run(new Spec("feat-p-value-fails").features(166, true).inject("pcauchy-error", 0));
        String featCall = "pcauchy(" + rawFeatureScore("1,2,3,4/1,2,3", featureFixture()) + ",nullFeatData[1],nullFeatData[2])";
        failedRun(featNone, "feat run whose p-value fails",
                head + "stage=starting block; reason=R returned no result for the feature criterion; call=pcauchy\\(.*\\); block=1,2,3,4/1,2,3; R error=.*pcauchy\\(.*", 0, false);
        exactLine(featNone, "feat run whose p-value fails", first, "starting block", featCall, "1,2,3,4/1,2,3");

        System.out.println("== A TF map: every criterion reads a TF p-value ==");
        // No criterion label says that a TF part is scored without a null table. This pins what
        // happens when R cannot give the p-value.
        Run tfTable = run(new Spec("tf-with-table").tfMap());
        completedRun(tfTable, "run with a TF map and a TF null table");
        Run tfNone = run(new Spec("tf-p-value-fails").tfMap().inject("pcauchy-error", 0));
        failedRun(tfNone, "run with a TF map whose p-value fails",
                head + "stage=starting block; reason=R returned no result for the TF criterion; call=pcauchy\\(.*,nullTFData\\[1\\],nullTFData\\[2\\]\\); block=1,2,3,4/1,2,3; R error=.*pcauchy\\(.*", 0, false);

        System.out.println("== The plateau step after every shortlisted candidate was skipped (issue 59) ==");
        Run plateau = run(new Spec("plateau-after-skipped-candidates").inject("score-nan-full-all", 0)
                .edit("RUN_SEQUENCE = sS ", "RUN_SEQUENCE = sp ").edit("PLATEAU_PERC = 0.2 ", "PLATEAU_PERC = 0.5 "));
        sanity(plateau.marker("ISSUE11 INJECTION FIRED score-nan-full-all evaluation"), "every full-criterion score of a candidate was NaN in the plateau run");
        check(!plateau.timedOut && plateau.exit == 0 && plateau.fourOutputs() && !plateau.has(REPORT) && plateau.errLines().length == 0,
                "run whose plateau step finds no ranked candidate completes with its four output files " + plateau.seen());
        String[] plateauRows = plateau.timedOut || plateau.exit != 0 ? new String[0] : rows(plateau, "_toplist.txt");
        check(plateauRows.length == 2 && plateauRows[0].contains("\t1,2,3,4/1,2,3\t") && plateauRows[1].contains("\t1,2,3,4/1,2,3\t") && plateauRows[1].contains("\tp_1\t"),
                "that run's plateau step adds no gene: the trajectory holds the starting block and the same block for the plateau stage [" + plateauRows.length + " rows]");
        Matcher skippedAll = Pattern.compile("(?m)^undefined candidate scores skipped: ([0-9]+)$").matcher(plateau.stdout);
        int skippedCount = skippedAll.find() ? Integer.parseInt(skippedAll.group(1)) : -1;
        check(!plateau.timedOut && skippedCount > 0, "that run counts its skipped candidates [" + (skippedCount == -1 ? "no count" : String.valueOf(skippedCount)) + "]");

        System.out.println("== A sequence that starts with a random-flood stage (issue 62) ==");
        // The stage needs a trajectory and there is none. The line must name the stage that failed.
        Run flood = run(new Spec("random-flood-first").edit("RUN_SEQUENCE = sS ", "RUN_SEQUENCE = r "));
        failedRun(flood, "run whose sequence starts with a random-flood stage",
                head + "stage=[^;]*; reason=java\\.lang\\.IndexOutOfBoundsException.*; call=none; block=1,2,3,4/1,2,3; R error=none", 0, false);
        exactLine(flood, "run whose sequence starts with a random-flood stage", "r stage 1 (r), round 0", "random flood step", "none", "1,2,3,4/1,2,3");

        System.out.println("== A series run (issue 60) ==");
        // RunMinerSeries runs the search twice for each regulon of six to 94 genes, on one miner.
        Run series = run(new Spec("series-valid").series());
        sanity(series.marker("mode none") && !series.timedOut && series.exit == 0 && series.fourOutputs() && !series.has(REPORT),
                "a valid series run exits 0 with the four output files of its regulon " + series.seen());
        Run seriesFail = run(new Spec("series-failed-score").series().inject("score-error", 7));
        String blockS = markerBlock(seriesFail);
        sanity(seriesFail.marker("ISSUE11 INJECTION FIRED score-error evaluation 7 block") && blockS != null,
                "the injected R error fired on the 7th evaluation of the series run, block " + blockS);
        failedRun(seriesFail, "series run with a failed candidate score",
                head + "stage=candidate pre-criterion; reason=R returned no result; " + call + "; block=" + Pattern.quote(String.valueOf(blockS))
                        + "; " + injected, 1, false, "1,2,3,4,5,6/1,2,3");
        exactLine(seriesFail, "series run with a failed candidate score", first, "candidate pre-criterion", CALL_PRE, String.valueOf(blockS));
    }
}
