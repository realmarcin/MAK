// Date: 2026-12-25
// Issue: realmarcin/MAK #11 (score validation and failure propagation), with part of #4.
// Purpose: Child-process regression tests. Each test runs the real DataMining.RunMiner as a
//        separate process on a small synthetic fixture and checks the exit status, the standard
//        error line, and which files exist afterwards. Failures are injected through an R
//        methods file that sources the real Miner.R and overrides one function; the override
//        prints a marker, and every test first proves that it fired. The sparse-column run
//        injects nothing and uses the real Critp.final.
// Inputs: system properties issue11.jar (MAK jar under test), issue11.jriDir (JRI.jar and
//        libjri), issue11.work (new directory for the runs), issue11.fixtures (directory with
//        the generated fixture files), issue11.testDir (this directory), issue11.minerR (the
//        real Miner.R). The environment must carry R_HOME, and R_LIBS if needed.
// Outputs: one directory per run under issue11.work with params.txt, stdout.log, stderr.log and
//        whatever the run wrote; issue11.work/valid-outputs with the three result files of the
//        valid run minus their first header line; one PASS or FAIL line per check and a summary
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
    static final int TIMEOUT_SECONDS = 120;
    static final String STEM = "fx_20261225_-1";
    static final String REPORT = STEM + "_run_failed.txt";
    /* the four output files of a completed run of the main fixture */
    static final String[] NORMAL = {STEM + "_pre_top100.txt", STEM + "_S_1_full_top100.txt", STEM + "_S_1_toplist.txt", STEM + "_sesi_parameters.txt"};
    static final String[] KINDS = {"_pre_top100.txt", "_full_top100.txt", "_toplist.txt", "_parameters.txt"};
    static int pass = 0;
    static int fail = 0;
    static File work, fixtures, testDir;
    static String jar, jriDir, minerR;

    /* What one child run left behind. */
    static final class Run {
        String name;
        File dir;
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
            File f = new File(dir, REPORT);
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

    /* Runs RunMiner once. template: params_main or params_sparse; inject: mode of the R methods
       file; earlier: file names to create before the run, with known content. */
    static Run run(String name, String template, String inject, int at, String[] earlier) throws Exception {
        Run r = new Run();
        r.name = name;
        r.dir = new File(work, name);
        if (!r.dir.mkdirs()) throw new IllegalStateException("cannot create " + r.dir);
        String params = read(new File(testDir, "fixture/" + template + ".template.txt"))
                .replace("__OUTDIR__", r.dir.getPath())
                .replace("__FIXDIR__", fixtures.getPath())
                .replace("__RMETHODS__", new File(testDir, "fixture/inject_miner.R").getPath());
        File paramFile = new File(r.dir, "params.txt");
        write(paramFile, params);
        if (earlier != null)
            for (int i = 0; i < earlier.length; i++)
                write(new File(r.dir, earlier[i]), "left by an earlier run: " + earlier[i] + "\n");

        List<String> cmd = new ArrayList<String>();
        cmd.add(new File(System.getProperty("java.home"), "bin/java").getPath());
        String spec = System.getProperty("java.specification.version");
        if (!spec.startsWith("1.") && Integer.parseInt(spec) >= 24)
            cmd.add("--enable-native-access=ALL-UNNAMED");
        cmd.add("-Djava.library.path=" + jriDir);
        cmd.add("-Xmx1G");
        cmd.add("-cp");
        cmd.add(jar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath());
        cmd.add("DataMining.RunMiner");
        cmd.add("-param");
        cmd.add(paramFile.getPath());
        cmd.add("-debug");
        cmd.add("0");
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
            p.waitFor();
            r.timedOut = true;
            r.exit = -1;
        }
        r.stdout = read(out);
        r.stderr = read(err);
        String[] names = r.dir.list();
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

    /* The checks every failed run must meet: exit 1, one line on standard error in the fixed
       format, a report carrying the same line and the trajectory so far, no normal output. */
    static void failedRun(Run r, String what, String linePattern) throws Exception {
        check(r.exit == 1, what + " exits 1 " + r.seen());
        String[] lines = r.errLines();
        boolean one = lines.length == 1 && Pattern.compile(linePattern).matcher(lines[0]).matches();
        check(one, what + " writes one line to standard error in the fixed format [" + (lines.length == 0 ? "nothing" : lines[0]) + "]");
        String report = r.report();
        boolean reported = report != null && lines.length == 1 && report.startsWith(lines[0] + "\n")
                && Pattern.compile("(?m)^trajectory so far: [0-9]+ blocks$").matcher(report).find()
                && report.contains("\nstage: ") && report.contains("\nreason: ");
        check(reported, what + " writes the failure report " + REPORT + " with the same line, the stage, the reason and the trajectory so far ["
                + (report == null ? "no report" : report.split("\n").length + " lines") + "]");
        check(r.normalWritten().equals("none"), what + " writes none of the normal output files [" + r.normalWritten() + "]");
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
        final String call = "call=Critp\\.final\\(Ic,Jc,.*\\)";

        System.out.println("== A valid run ==");
        Run valid = run("valid", "params_main", "none", 0, null);
        boolean four = valid.fourOutputs();
        for (int i = 0; i < NORMAL.length; i++) four = four && valid.has(NORMAL[i]);
        sanity(valid.marker("mode none"), "valid run loaded the R methods file of the tests");
        sanity(valid.exit == 0 && four, "valid run exits 0 with its four output files " + valid.seen());
        check(valid.errLines().length == 0 && !valid.has(REPORT), "valid run writes nothing to standard error and no failure report " + valid.seen());
        check(valid.stdout.contains("\nundefined candidate scores skipped: 0\n"), "valid run reports that no candidate was skipped");
        File keep = new File(work, "valid-outputs");
        if (!keep.mkdirs()) throw new IllegalStateException("cannot create " + keep);
        for (int i = 0; i < 3; i++) {
            File f = new File(valid.dir, NORMAL[i]);
            if (f.isFile()) {
                String s = read(f);
                // the first line holds the parameter path and the run time
                write(new File(keep, NORMAL[i].replace(".txt", ".body.txt")), s.substring(s.indexOf('\n') + 1));
            }
        }

        System.out.println("== A scoring failure on a candidate ==");
        Run cand = run("score-error-candidate", "params_main", "score-error", 7, null);
        String block = markerBlock(cand);
        sanity(cand.marker("ISSUE11 INJECTION FIRED score-error evaluation 7 block") && block != null,
                "the injected R error fired on the 7th evaluation, block " + block);
        failedRun(cand, "run with a failed candidate score",
                "MAK FAILED exit=1; stage=candidate pre-criterion; reason=R returned no result; " + call + "; block=" + Pattern.quote(String.valueOf(block))
                        + "; R error=Error in Critp\\.final\\(.* : +issue 11 injected scoring error");

        System.out.println("== A scoring failure on the full criterion of a shortlisted candidate ==");
        Run full = run("score-error-full", "params_main", "score-error-full", 0, null);
        String fullBlock = markerBlock(full);
        sanity(full.marker("ISSUE11 INJECTION FIRED score-error-full evaluation") && fullBlock != null,
                "the injected R error fired on the first full-criterion score of a candidate, block " + fullBlock);
        failedRun(full, "run with a failed full-criterion candidate score",
                "MAK FAILED exit=1; stage=candidate full criterion; reason=R returned no result; " + call + "; block=" + Pattern.quote(String.valueOf(fullBlock))
                        + "; R error=Error in Critp\\.final\\(.* : +issue 11 injected scoring error");

        System.out.println("== A scoring failure on the starting block ==");
        Run start = run("score-error-start", "params_main", "score-error", 1, null);
        sanity(start.marker("ISSUE11 INJECTION FIRED score-error evaluation 1 block 1,2,3,4/1,2,3"), "the injected R error fired on the starting block");
        failedRun(start, "run with a failed starting-block score",
                "MAK FAILED exit=1; stage=starting block; reason=R returned no result; " + call
                        + "; block=1,2,3,4/1,2,3; R error=Error in Critp\\.final\\(.* : +issue 11 injected scoring error");

        System.out.println("== An undefined score on the starting block ==");
        Run nanStart = run("score-nan-start", "params_main", "score-nan", 1, null);
        sanity(nanStart.marker("ISSUE11 INJECTION FIRED score-nan evaluation 1 block 1,2,3,4/1,2,3"), "the injected NaN score fired on the starting block");
        failedRun(nanStart, "run with an undefined starting-block score",
                "MAK FAILED exit=1; stage=starting block; reason=the pre-criterion of the current block is undefined \\(NaN\\); " + call + "; block=1,2,3,4/1,2,3; R error=none");

        System.out.println("== An undefined score on a candidate ==");
        Run nanCand = run("score-nan-candidate", "params_main", "score-nan", 7, null);
        sanity(nanCand.marker("ISSUE11 INJECTION FIRED score-nan evaluation 7 block"), "the injected NaN score fired on the 7th evaluation, block " + markerBlock(nanCand));
        check(nanCand.exit == 0 && nanCand.fourOutputs() && !nanCand.has(REPORT) && nanCand.errLines().length == 0,
                "run with one undefined candidate score completes with its four output files " + nanCand.seen());
        check(nanCand.stdout.contains("\nundefined candidate scores skipped: 1\n"), "run with one undefined candidate score reports one skipped candidate");
        String skipped = markerBlock(nanCand);
        boolean absent = skipped != null && nanCand.fourOutputs();
        for (int i = 0; i < nanCand.files.size() && absent; i++) {
            String f = nanCand.files.get(i);
            if (f.endsWith("top100.txt") || f.endsWith("toplist.txt"))
                absent = !read(new File(nanCand.dir, f)).contains("\t" + skipped + "\t");
        }
        check(absent, "the skipped candidate " + skipped + " is in neither ranking nor the trajectory");

        System.out.println("== A rejected move-direction draw ==");
        Run draw = run("rejected-draw", "params_main", "draw-na", 1, null);
        sanity(draw.marker("ISSUE11 INJECTION FIRED draw-na draw 1"), "the injected NA draw fired");
        failedRun(draw, "run with a rejected draw",
                "MAK FAILED exit=1; stage=move selection; reason=java\\.lang\\.IllegalStateException: R returned NA instead of 0 or 1 for rbinom\\(1, 1, [0-9.]+\\); "
                        + "call=none; block=1,2,3,4/1,2,3; R error=none");

        System.out.println("== Output files left by an earlier run ==");
        Run earlier = run("earlier-outputs", "params_main", "score-error", 7, NORMAL);
        sanity(earlier.marker("ISSUE11 INJECTION FIRED score-error evaluation 7 block"), "the injected R error fired in the run with earlier outputs");
        boolean same = earlier.exit == 1 && earlier.has(REPORT);
        for (int i = 0; i < NORMAL.length; i++) {
            File f = new File(earlier.dir, NORMAL[i]);
            same = same && f.isFile() && read(f).equals("left by an earlier run: " + NORMAL[i] + "\n");
        }
        check(same, "a failed run exits 1, writes its report and leaves the earlier output files byte-identical " + earlier.seen());

        System.out.println("== Sparse column at the end of the data, in the starting block (real Critp.final) ==");
        // Experiment 8 is the last data column and has one observed value in genes 1-5. The
        // missing-value limits of this fixture let the Java trim keep it. FEModel.block then
        // drops it and shifts the selected indices (issue 19, not changed here). What R does
        // with that is recorded, not assumed.
        Run sparse = run("sparse-last-column", "params_sparse", "sparse", 0, null);
        boolean reached = sparse.marker("ISSUE11 INJECTION FIRED sparse FEModel.block block 1,2,3,4,5/1,2,8");
        sanity(reached, "the starting block reaches FEModel.block with experiment 8 still selected");
        boolean rError = sparse.stdout.contains("subscript out of bounds");
        System.out.println("OBSERVED sparse last column in a child run: R " + (rError ? "raises: subscript out of bounds" : "raises nothing")
                + "; exit " + sparse.exit + "; normal outputs " + sparse.normalWritten() + "; report " + (sparse.has(REPORT) ? "present" : "absent"));
        if (rError) {
            failedRun(sparse, "run whose starting block holds the sparse last column",
                    "MAK FAILED exit=1; stage=starting block; reason=R returned no result; " + call
                            + "; block=1,2,3,4,5/1,2,8; R error=Error in .*subscript out of bounds");
        } else {
            // R scores a neighbouring column instead (issue 19): the run is expected to complete.
            check(sparse.exit == 0 && sparse.fourOutputs() && !sparse.has(REPORT), "run whose starting block holds the sparse last column completes " + sparse.seen());
        }
    }
}
