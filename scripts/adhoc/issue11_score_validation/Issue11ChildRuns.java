// Date: 2026-12-25, extended 2026-12-26
// Issue: realmarcin/MAK #11 (score validation and failure propagation), with part of #4, and
//        #48, #49, #50.
// Purpose: Child-process regression tests. Each test runs the real DataMining.RunMiner as a
//        separate process on a small synthetic fixture and checks the exit status, the standard
//        error line, and which files exist afterwards. Failures are injected through an R
//        methods file that sources the real Miner.R and overrides one function; the override
//        prints a marker, and every test first proves that it fired. The sparse-column run
//        injects nothing and uses the real Critp.final. A run that is killed for running too
//        long fails every check about it. A thread dump of such a run cannot be taken from
//        here: with R embedded, the Java attach mechanism is refused.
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
    static final int TIMEOUT_SECONDS = 60;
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
    static final int STAGE2_BLOCKS = 2;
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
       file; earlier: file names to create before the run, with known content; heap: the Java
       heap limit of the run. */
    static Run run(String name, String template, String inject, int at, String[] earlier, String heap) throws Exception {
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
        cmd.add("-Xmx" + heap);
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

    /* The fields of a failure line, or null if the line is not in the fixed format. */
    static String[] fields(String line) {
        Matcher m = Pattern.compile("^MAK FAILED exit=(\\d+); sequence=(.*?); stage=(.*?); reason=(.*?); call=(.*?); block=(.*?); R error=(.*)$").matcher(line);
        if (!m.matches()) return null;
        return new String[]{m.group(1), m.group(2), m.group(3), m.group(4), m.group(5), m.group(6), m.group(7)};
    }

    /* The checks every failed run must meet: exit 1 within the time limit, one line on standard
       error in the fixed format, a report carrying the same line and the trajectory so far, and
       no normal output. blocks is the exact number of blocks the trajectory held when the run
       failed; a run that fails after its starting block was accepted must show that block.
       earlier is true for the run that starts with output files left by an earlier run: those
       must be unchanged. A run that was killed for running too long fails every check. */
    static void failedRun(Run r, String what, String linePattern, int blocks, boolean earlier) throws Exception {
        boolean done = !r.timedOut;
        check(done && r.exit == 1, what + " exits 1 " + r.seen());
        String[] lines = r.errLines();
        boolean one = done && lines.length == 1 && Pattern.compile(linePattern).matcher(lines[0]).matches();
        check(one, what + " writes one line to standard error in the fixed format [" + (lines.length == 0 ? "nothing" : lines[0]) + "]");
        String report = r.report();
        boolean reported = done && report != null && lines.length == 1 && report.startsWith(lines[0] + "\n")
                && report.contains("\ntrajectory so far: " + blocks + " blocks\n")
                && report.contains("\nstage: ") && report.contains("\nreason: ")
                && (blocks == 0 || report.contains("\t1,2,3,4/1,2,3\t"));
        check(reported, what + " writes the failure report " + REPORT + " with the same line, the stage, the reason and a trajectory of "
                + blocks + (blocks == 1 ? " block [" : " blocks [") + (report == null ? "no report" : report.split("\n").length + " lines") + "]");
        if (earlier) {
            boolean same = done;
            for (int i = 0; i < NORMAL.length && same; i++) {
                File f = new File(r.dir, NORMAL[i]);
                same = f.isFile() && read(f).equals("left by an earlier run: " + NORMAL[i] + "\n");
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
                absent = !read(new File(r.dir, f)).contains("\t" + skipped + "\t");
        }
        check(absent, what + ": the skipped candidate " + skipped + " is in neither ranking nor the trajectory");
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

        System.out.println("== Output files left by an earlier run ==");
        Run earlier = run("earlier-outputs", "params_main", "score-error", 7, NORMAL, "1G");
        String blockE = markerBlock(earlier);
        sanity(earlier.marker("ISSUE11 INJECTION FIRED score-error evaluation 7 block") && blockE != null,
                "the injected R error fired in the run with earlier outputs");
        failedRun(earlier, "failed run in a directory with earlier output files",
                head + "stage=candidate pre-criterion; reason=R returned no result; " + call + "; block=" + Pattern.quote(String.valueOf(blockE))
                        + "; " + injected, 1, true);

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
                        + "reason=java\\.lang\\.NullPointerException.*; call=none; block=none; R error=none").matcher(sl[0]).matches(),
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
        Matcher rerr = Pattern.compile("(?m)^Error.*$").matcher(sparse.stdout);
        String rText = rerr.find() ? rerr.group() : null;
        System.out.println("OBSERVED sparse last column in a child run: R " + (rText != null ? "raises: " + rText : "raises nothing")
                + "; exit " + sparse.exit + (sparse.timedOut ? " (killed after " + TIMEOUT_SECONDS + " s)" : "") + "; normal outputs " + sparse.normalWritten()
                + "; report " + (sparse.has(REPORT) ? "present" : "absent"));
        if (rText != null) {
            failedRun(sparse, "run whose starting block holds the sparse last column",
                    head + "stage=starting block; reason=R returned no result; " + call
                            + "; block=1,2,3,4,5/1,2,8; R error=" + Pattern.quote(rText.replace('\t', ' ').trim()), 0, false);
        } else {
            // R scores a neighbouring column instead (issue 19): the run is expected to complete.
            check(!sparse.timedOut && sparse.exit == 0 && sparse.fourOutputs() && !sparse.has(REPORT), "run whose starting block holds the sparse last column completes " + sparse.seen());
        }
    }
}
