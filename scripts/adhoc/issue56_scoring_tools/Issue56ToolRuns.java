// Date: 2026-12-26, extended 2026-12-27
// Issue: realmarcin/MAK #56 (the scoring and merge tools must end when a score fails), and
//        the review findings #90 and #91.
// Purpose: Child-process tests of the seven tools that call ComputeCrit.compute outside the
//        miners: ScoreBlocks, BootBlocks, ScoreMergedPairs, ListMergeMembers,
//        ListMergeMembersPreComputed, TreeMergeMembers and EvaluateAllStarts. Each tool is run
//        as a separate process on the small synthetic fixture, once with nothing injected and
//        once with one score among several made to fail. The failure is injected through the
//        R methods file of the issue 11 tests, which sources the real Miner.R and makes one
//        chosen evaluation of Critp.final raise an R error; its marker line names the block,
//        and every failing run first proves that the injection fired.
//        A valid run must finish its work, write its results and print no failure line. A
//        failing run must end by itself with exit status 1, print exactly one failure line, on
//        standard error, that names the failed block, the reason, the exact R call of the
//        criterion that failed and R's error, print the stack trace once, on standard output,
//        leave R ended, make no evaluation after the failed one, and write no result. For two
//        tools a second kind of failure is run as well: a score too large for a small Java
//        heap, so that reading it throws OutOfMemoryError, which is neither a MinerFailure nor
//        an Exception.
//        "Makes no evaluation after the failed one" is read from R when the process ends: the
//        R methods file counts every evaluation of Critp.final, and Issue56Launch prints the
//        count at JVM shutdown. It must equal the index of the evaluation that was made to fail.
//        "Writes no result" means: the process ended by itself; the run directory, listed
//        recursively, holds only what the test put there and the files of steps that were
//        complete before the failed score; those files hold byte for byte what a complete run
//        of the same configuration writes; and the input files have the sha256 of the fixture.
//        Two more groups of runs test the method that ends a tool (scoreFailed, one copy in
//        each of the seven classes) directly, through Issue56HelperProbe: it must give one
//        failure line and the stack trace once on each of its three paths. And one run of the
//        EvaluateAllStarts probe makes its scoring method fail before the scoring call starts,
//        after an earlier failed evaluation: the line must not carry the earlier R call.
//        Three things to know when reading the results:
//        - Three of the tools (BootBlocks, ScoreMergedPairs, TreeMergeMembers) never call
//          System.exit, so on a valid run the process finishes its work and then stays alive,
//          because the R thread keeps the JVM running. That is how they behave on master
//          a67312d8 and it is left as it is. The valid-run check for them is that the work
//          is finished and the process is still there a few seconds later; the test then
//          stops it.
//        - EvaluateAllStarts cannot reach its scoring on any input (see
//          Issue56EvaluateProbe), so it has no run to test. Its scoring method is called by a
//          probe instead, in a child process of its own.
//        - The tools are started through Issue56Launch, which calls the tool's main method
//          and reports at JVM shutdown whether R had been ended.
// Inputs: system properties issue56.jar (MAK jar under test), issue56.jriDir (JRI.jar and
//        libjri), issue56.work (new directory for the runs), issue56.fixtures (directory with
//        the generated expression files), issue56.testDir (this directory), issue56.fixture11
//        (the fixture directory of the issue 11 tests), issue56.minerR (the real Miner.R),
//        issue56.classes (the compiled test classes). The environment must carry R_HOME, and
//        R_LIBS if needed.
// Outputs: one directory per run under issue56.work with params.txt, stdout.log, stderr.log
//        and whatever the run wrote; issue56.work/valid-outputs with the result files of each
//        valid run, one directory per tool, for comparing two jars byte for byte; one PASS or
//        FAIL line per check and a summary line on standard output. Exit status 0 when every
//        check passes, 1 when a check fails, 2 when the tests could not run.
// Run it through issue56_run_tests.sh in this directory.

import java.io.File;
import java.io.FileOutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.concurrent.TimeUnit;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

public class Issue56ToolRuns {
    /* a run that neither ends nor finishes its work is stopped after this */
    static final int WAIT_SECONDS = 60;
    /* a run that has finished its work is watched this long before it counts as not ending */
    static final int GRACE_SECONDS = 5;
    /* a killed process must be gone within this time, or the tests stop */
    static final int KILL_SECONDS = 20;
    static final String INJECTED = "issue 11 injected scoring error";
    /* The R calls MAK sends for the three criteria of these tests, exactly as a failure line
       must give them: FEMCnonull (the criterion of the parameter file), MSECnonull (the second
       criterion of one ScoreBlocks run) and MSEC_KendallC_FEMC (fixed in ScoreMergedPairs). */
    static final String NULLS = "nullMeanData,nullMSEData,nullRegData,nullBinaryData,nullKendData,nullCorData,nullEucData,nullSpearData,nullInteractData,";
    static final String CALL_FEMC = "Critp.final(Ic,Jc," + NULLS + "useNull=c(TRUE,TRUE,FALSE,TRUE,TRUE,TRUE,TRUE,TRUE),ECindex=-1,ERegindex=2,"
            + "KendARCind=-1,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=-1,RegARCind=3,BinaryARCind=-1,"
            + "InterI=FALSE,Invert=0,meanOnly=0,useAbs=c(0,0,0),frxnsign=F)";
    static final String CALL_MSEC = "Critp.final(Ic,Jc," + NULLS + "useNull=c(TRUE,FALSE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE),ECindex=1,ERegindex=-1,"
            + "KendARCind=-1,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=3,RegARCind=-1,BinaryARCind=-1,"
            + "InterI=FALSE,Invert=1,meanOnly=0,useAbs=c(0,0,0),frxnsign=F)";
    static final String CALL_PAIRS = "Critp.final(Ic,Jc," + NULLS + "useNull=c(TRUE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE),ECindex=1,ERegindex=2,"
            + "KendARCind=3,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=3,RegARCind=3,BinaryARCind=-1,"
            + "InterI=FALSE,Invert=1,meanOnly=0,useAbs=c(0,0,0),frxnsign=F)";
    static final String HOOK_ENDED = "ISSUE56 EXIT HOOK engine=present alive=false";

    static String jar, jriDir, minerR;
    static File work, fixtures, testDir, fixture11, classes;
    static int pass = 0, fail = 0;

    /* One tool, its arguments and what a valid run of it does. */
    static final class Tool {
        final String name, mainClass;
        final String[] args;
        /* fixture files copied into the run directory, and directories made there */
        String[] inputs = new String[0], dirs = new String[0];
        /* files a valid run writes, each with the number of result rows it must hold */
        String[] results = new String[0];
        int[] rows = new int[0];
        /* shows on standard output that the tool has finished its work */
        String done;
        /* whether the process ends by itself after a valid run, on master a67312d8 */
        boolean exits = true;
        /* files of steps that are complete before the score that is made to fail: they may stay */
        String[] stays = new String[0];
        /* the R call of the score that is made to fail, as the failure line must give it */
        String call = CALL_FEMC;
        /* a parameter file for MSEC_KendallC_FEMC with its null tables, in place of the one of the fixture */
        boolean pairTables = false;

        Tool(String name, String mainClass, String... args) {
            this.name = name;
            this.mainClass = mainClass;
            this.args = args;
        }

        Tool inputs(String... f) {
            inputs = f;
            return this;
        }

        Tool dirs(String... d) {
            dirs = d;
            return this;
        }

        Tool results(String[] f, int[] n) {
            results = f;
            rows = n;
            return this;
        }

        Tool done(String regex, boolean exits) {
            done = regex;
            this.exits = exits;
            return this;
        }

        Tool stays(String... f) {
            stays = f;
            return this;
        }

        Tool pairTables() {
            pairTables = true;
            return this;
        }

        Tool call(String c) {
            call = c;
            return this;
        }
    }

    static final class Run {
        String name;
        File dir;
        /* the process ended without being stopped by the test */
        boolean ended;
        int exit = -1;
        /* the tool's own sign that it finished its work was seen on standard output */
        boolean finished;
        String stdout, stderr;
        /* the parameter file as the test wrote it */
        String params;
        /* everything under the run directory after the run, directories with a final slash */
        List<String> files;

        /* The evaluations of Critp.final that R had made when the process ended, or -1 if the
           process printed no count: it was stopped by the test, or it never started R. */
        int evaluations() {
            Matcher m = Pattern.compile("ISSUE56 EXIT HOOK evaluations=([0-9]+)").matcher(stdout);
            return m.find() ? Integer.parseInt(m.group(1)) : -1;
        }

        boolean marker(String text) {
            return stdout.contains(text);
        }

        /* How often a text occurs. A tool may print it after other output on the same line. */
        int count(String text, String what) {
            int n = 0;
            for (int i = text.indexOf(what); i >= 0; i = text.indexOf(what, i + what.length())) n++;
            return n;
        }

        String[] lines(String text, String start) {
            List<String> l = new ArrayList<String>();
            String[] all = text.split("\n", -1);
            for (int i = 0; i < all.length; i++)
                if (all[i].startsWith(start)) l.add(all[i]);
            return l.toArray(new String[0]);
        }

        String seen() {
            return "[" + (ended ? "exit " + exit : finished ? "finished its work and did not end; stopped by the test" : "did not end; stopped by the test")
                    + ", files " + files + "]";
        }
    }

    public static void main(String[] args) {
        int status;
        try {
            jar = need("issue56.jar");
            jriDir = need("issue56.jriDir");
            minerR = need("issue56.minerR");
            work = new File(need("issue56.work"));
            fixtures = new File(need("issue56.fixtures"));
            testDir = new File(need("issue56.testDir"));
            fixture11 = new File(need("issue56.fixture11"));
            classes = new File(need("issue56.classes"));
            if (work.exists() || !work.mkdirs()) throw new IllegalStateException("issue56.work must be a new directory: " + work);
            tests();
            System.out.println("ISSUE56 TOOL RUNS SUMMARY pass=" + pass + " fail=" + fail);
            status = fail == 0 ? 0 : 1;
        } catch (Throwable t) {
            System.out.println("ISSUE56 TOOL RUNS ERROR " + t);
            t.printStackTrace(System.out);
            status = 2;
        }
        System.out.flush();
        System.exit(status);
    }

    static String need(String key) {
        String v = System.getProperty(key);
        if (v == null || v.length() == 0) throw new IllegalStateException("missing system property " + key);
        return v;
    }

    static void check(boolean ok, String what) {
        if (ok) pass++;
        else fail++;
        System.out.println((ok ? "PASS " : "FAIL ") + what);
    }

    /* A check that must hold on every jar: it shows that the test itself was set up correctly. */
    static void sanity(boolean ok, String what) {
        check(ok, "SANITY " + what);
    }

    static String read(File f) throws Exception {
        return new String(Files.readAllBytes(f.toPath()), StandardCharsets.UTF_8);
    }

    static void write(File f, String s) throws Exception {
        FileOutputStream o = new FileOutputStream(f);
        try {
            o.write(s.getBytes(StandardCharsets.UTF_8));
        } finally {
            o.close();
        }
    }

    /* Runs one tool once. inject and at choose what the R methods file does; heap is the Java
       heap limit of the run, or null for the default. */
    static Run run(Tool t, String name, String inject, int at, String heap) throws Exception {
        Run r = new Run();
        r.name = name;
        r.dir = new File(work, name);
        if (!r.dir.mkdirs()) throw new IllegalStateException("cannot create " + r.dir);
        String params = read(new File(fixture11, "params_main.template.txt"))
                .replace("__OUTDIR__", r.dir.getPath())
                .replace("__FIXDIR__", fixtures.getPath())
                .replace("__RMETHODS__", new File(fixture11, "inject_miner.R").getPath());
        if (t.pairTables) params = pairParams(params);
        write(new File(r.dir, "params.txt"), params);
        r.params = params;
        for (int i = 0; i < t.inputs.length; i++)
            Files.copy(new File(testDir, "fixture/" + t.inputs[i]).toPath(), new File(r.dir, t.inputs[i]).toPath());
        for (int i = 0; i < t.dirs.length; i++)
            if (!new File(r.dir, t.dirs[i]).mkdir()) throw new IllegalStateException("cannot create " + t.dirs[i]);

        List<String> cmd = new ArrayList<String>();
        cmd.add(new File(System.getProperty("java.home"), "bin/java").getPath());
        String spec = System.getProperty("java.specification.version");
        if (!spec.startsWith("1.") && Integer.parseInt(spec) >= 24)
            cmd.add("--enable-native-access=ALL-UNNAMED");
        cmd.add("-Djava.library.path=" + jriDir);
        if (heap != null)
            cmd.add("-Xmx" + heap);
        cmd.add("-cp");
        cmd.add(classes.getPath() + File.pathSeparator + jar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath());
        cmd.add("DataMining.Issue56Launch");
        cmd.add(t.mainClass);
        for (int i = 0; i < t.args.length; i++)
            cmd.add(t.args[i].replace("__EXPR__", new File(fixtures, "expr_main.txt").getPath()));
        ProcessBuilder pb = new ProcessBuilder(cmd);
        // the tools write next to their inputs or into the current directory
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
        Pattern done = Pattern.compile(t.done, Pattern.MULTILINE);
        long start = System.currentTimeMillis();
        long finishedAt = -1;
        while (true) {
            if (p.waitFor(250, TimeUnit.MILLISECONDS)) {
                r.ended = true;
                r.exit = p.exitValue();
                break;
            }
            long now = System.currentTimeMillis();
            if (finishedAt < 0 && done.matcher(read(out)).find() && resultsThere(t, r.dir))
                finishedAt = now;
            if ((finishedAt >= 0 && now - finishedAt >= GRACE_SECONDS * 1000L) || now - start >= WAIT_SECONDS * 1000L) {
                p.destroyForcibly();
                if (!p.waitFor(KILL_SECONDS, TimeUnit.SECONDS))
                    throw new IllegalStateException("the process of run " + name + " was killed and is still there after " + KILL_SECONDS + " s");
                break;
            }
        }
        r.stdout = read(out);
        r.stderr = read(err);
        r.finished = done.matcher(r.stdout).find() && resultsThere(t, r.dir);
        r.files = inventory(r.dir);
        System.out.println("RUN " + name + ": inject " + inject + " at " + at + (heap != null ? ", heap " + heap : "") + ", " + (r.ended ? "exit " + r.exit : "stopped by the test")
                + ", files " + r.files);
        return r;
    }

    /* The parameter file for MSEC_KendallC_FEMC (criterion 160), with a table of its own for the
       median and the scale of each component. The tables cover the block sizes of the file, a line for
       each number of experiments (JMIN to JMAX, 2 to 8) and a column for each number of genes (IMIN
       to IMAX, 2 to 10), and are made up. */
    static String pairParams(String params) throws Exception {
        String[][] tables = {{"MEANMSEC_PATH", "0.40"}, {"SDMSEC_PATH", "0.20"}, {"MEANKENDC_PATH", "0.30"}, {"SDKENDALLC_PATH", "0.15"},
                {"MEANFEMC_PATH", "0.50"}, {"SDFEMC_PATH", "0.25"}};
        StringBuilder p = new StringBuilder(params.replaceFirst("(?m)^CRIT_TYPE_INDEX = [0-9]+ ", "CRIT_TYPE_INDEX = 160 "));
        for (String[] t : tables) {
            File f = new File(fixtures, "pairs_" + t[0] + (t[0].startsWith("SD") ? "_halfIQR" : "") + ".txt");
            StringBuilder s = new StringBuilder();
            for (int j = 0; j < 7; j++)
                for (int i = 0; i < 9; i++) s.append((Math.round(Double.parseDouble(t[1]) * 1000) + 3 * i + 2 * j) / 1000.0).append(i == 8 ? "\n" : "\t");
            write(f, s.toString());
            p.append("\n").append(t[0]).append(" = ").append(f.getPath()).append(" #\n");
        }
        return p.toString();
    }

    /* Everything under a directory, recursively, relative to it and sorted. */
    static List<String> inventory(File dir) throws Exception {
        List<String> l = new ArrayList<String>();
        list(dir, "", l);
        String[] a = l.toArray(new String[0]);
        Arrays.sort(a);
        return new ArrayList<String>(Arrays.asList(a));
    }

    static void list(File dir, String prefix, List<String> into) {
        File[] entries = dir.listFiles();
        for (int i = 0; entries != null && i < entries.length; i++) {
            if (entries[i].isDirectory()) {
                into.add(prefix + entries[i].getName() + "/");
                list(entries[i], prefix + entries[i].getName() + "/", into);
            } else {
                into.add(prefix + entries[i].getName());
            }
        }
    }

    static String sha256(File f) throws Exception {
        byte[] h = java.security.MessageDigest.getInstance("SHA-256").digest(Files.readAllBytes(f.toPath()));
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < h.length; i++)
            sb.append(String.format("%02x", h[i] & 0xff));
        return sb.toString();
    }

    static boolean resultsThere(Tool t, File dir) {
        for (int i = 0; i < t.results.length; i++)
            if (!new File(dir, t.results[i]).isFile()) return false;
        return true;
    }

    /* Result rows of a file: its lines that are not empty, not a comment and not a column header. */
    static int rows(File f) throws Exception {
        if (!f.isFile()) return -1;
        String[] all = read(f).split("\n", -1);
        int n = 0;
        for (int i = 0; i < all.length; i++)
            if (all[i].length() > 0 && !all[i].startsWith("#") && !all[i].startsWith("index\t") && !all[i].startsWith("number\t")
                    && !all[i].startsWith("block exps") && !all[i].startsWith("move_type"))
                n++;
        return n;
    }

    /* What a run directory may hold after a failed score, listed recursively: what the test
       itself put there, and the files of steps that were complete before the failed score. */
    static List<String> own(Tool t) {
        List<String> l = new ArrayList<String>(Arrays.asList(t.inputs));
        for (int i = 0; i < t.dirs.length; i++)
            l.add(t.dirs[i] + "/");
        l.addAll(Arrays.asList(t.stays));
        l.addAll(Arrays.asList("params.txt", "stdout.log", "stderr.log"));
        String[] a = l.toArray(new String[0]);
        Arrays.sort(a);
        return new ArrayList<String>(Arrays.asList(a));
    }

    /* The block named by the injection marker, for example 1,2,3,4/1,2,3. */
    static String markerBlock(Run r) {
        Matcher m = Pattern.compile("ISSUE11 INJECTION FIRED \\S+ .*block ([0-9,]+/[0-9,]+)").matcher(r.stdout);
        return m.find() ? m.group(1) : null;
    }

    static String dirName(String label) {
        return label.replace(' ', '-').replace("(", "").replace(")", "").replace(",", "");
    }

    /* A valid run: nothing injected. Its result files are kept for the comparison of two jars. */
    static Run valid(Tool t) throws Exception {
        return valid(t, t.name);
    }

    static Run valid(Tool t, String label) throws Exception {
        String what = label + " valid run";
        Run r = run(t, dirName(label) + "-valid", "none", 0, null);
        sanity(r.marker("ISSUE11 INJECT FILE LOADED mode none") && !r.marker("ISSUE11 INJECTION FIRED"),
                what + ": the R methods file of the tests was loaded and injected nothing");
        if (t.exits)
            check(r.finished && r.ended && r.exit == 0, what + " finishes its work and ends with exit status 0 " + r.seen());
        else
            check(r.finished && !r.ended, what + " finishes its work and then does not end, as on master a67312d8; the test stops it " + r.seen());
        StringBuilder counts = new StringBuilder();
        boolean all = true;
        File kept = new File(work, "valid-outputs/" + dirName(label));
        if (!kept.mkdirs()) throw new IllegalStateException("cannot create " + kept);
        for (int i = 0; i < t.results.length; i++) {
            File f = new File(r.dir, t.results[i]);
            int n = rows(f);
            counts.append(i > 0 ? ", " : "").append(t.results[i]).append(": ").append(n == -1 ? "missing" : n + " rows");
            all = all && n == t.rows[i];
            if (f.isFile()) Files.copy(f.toPath(), new File(kept, t.results[i]).toPath());
        }
        if (t.results.length == 0) {
            // The probe has no result file: what its three calls gave is the result. On master
            // a67312d8 the scoring method cannot return a value even for a valid score: the
            // score is read, and combining it then throws (it takes one column of the two score
            // vectors where it needs one vector). That is pinned here as it is, not changed.
            String[] scores = r.lines(r.stdout, "ISSUE56 PROBE SCORE ");
            int threw = 0;
            for (int i = 0; i < scores.length; i++)
                if (scores[i].contains(" value threw java.lang.ArrayIndexOutOfBoundsException")) threw++;
            write(new File(kept, "probe-scores.txt"), String.join("\n", scores) + "\n");
            check(r.finished && scores.length == 3 && threw == 3,
                    what + ": each of the three scoring calls gets its score and then throws when it combines it, as on master a67312d8 ["
                            + scores.length + " calls, " + threw + " threw ArrayIndexOutOfBoundsException]");
        } else {
            check(r.finished && all, what + " writes its results [" + counts + "]");
        }
        check(r.count(r.stderr, "MAK FAILED") == 0 && r.count(r.stdout, "MAK FAILED") == 0, what + " prints no failure line");
        return r;
    }

    /* A failing run: evaluation number at of Critp.final raises an R error. */
    static void failing(Tool t, String label, int at, Run validRun) throws Exception {
        failed(t, label, "score-error", at, null, "R returned no result", ".*" + Pattern.quote(INJECTED) + ".*", validRun);
    }

    /* A failing run of another kind: evaluation number at returns a vector too large for the
       small Java heap of the run, so reading the result throws OutOfMemoryError. That is an
       Error, not an Exception, and not a MinerFailure: R raised no error. */
    static void failingUnreadable(Tool t, String label, int at, Run validRun) throws Exception {
        failed(t, label + " (score too large to read)", "score-huge", at, "64m", "java\\.lang\\.OutOfMemoryError: .*", "none", validRun);
    }

    static void failed(Tool t, String label, String inject, int at, String heap, String reason, String rerror, Run validRun) throws Exception {
        String what = label + " with a failed score";
        Run r = run(t, dirName(label) + "-failed-score", inject, at, heap);
        String block = markerBlock(r);
        sanity(r.count(r.stdout, "ISSUE11 INJECTION FIRED " + inject + " evaluation " + at + " block ") == 1
                        && r.count(r.stdout, "ISSUE11 INJECTION FIRED") == 1 && block != null,
                what + ": the injection (" + inject + ") fired once, on evaluation " + at + ", block " + block);
        String[] errLines = r.lines(r.stderr, "MAK FAILED");
        String line = errLines.length > 0 ? errLines[0] : "no failure line";
        check(r.ended, what + " ends by itself " + r.seen());
        check(r.ended && r.exit == 1, what + " ends with exit status 1 " + r.seen());
        check(errLines.length == 1 && r.count(r.stderr, "MAK FAILED") == 1 && r.count(r.stdout, "MAK FAILED") == 0,
                what + " prints exactly one failure line, on standard error [" + r.count(r.stderr, "MAK FAILED") + " on standard error, "
                        + r.count(r.stdout, "MAK FAILED") + " on standard output]");
        // the call is compared exactly: the call of another criterion does not match
        String format = "^MAK FAILED exit=1; sequence=none; stage=scoring in " + Pattern.quote(t.name) + "; reason=" + reason + "; "
                + "call=" + Pattern.quote(t.call) + "; block=" + Pattern.quote(String.valueOf(block)) + "; R error=" + rerror + "; start=none; report=none$";
        check(errLines.length == 1 && Pattern.compile(format).matcher(line).matches(),
                what + ": the line names the tool, the failed block, the reason, the exact R call of its criterion and R's error [" + line + "]");
        // every other line on standard error is one a valid run prints too
        List<String> validErr = Arrays.asList(validRun.stderr.split("\n", -1));
        String[] err = r.stderr.split("\n", -1);
        int other = 0;
        for (int i = 0; i < err.length; i++)
            if (err[i].length() > 0 && !err[i].startsWith("MAK FAILED") && !validErr.contains(err[i])) other++;
        check(other == 0, what + " prints nothing else on standard error that a valid run does not print [" + other + " other lines]");
        // The stack trace of whatever the scoring call threw passes through ComputeCrit.compute.
        // Standard error is covered by the check before this one.
        String frame = "\tat DataMining.ComputeCrit.compute(";
        check(r.count(r.stdout, frame) == 1, what + " prints the stack trace once on standard output [" + r.count(r.stdout, frame) + " on standard output]");
        Matcher hook = Pattern.compile("ISSUE56 EXIT HOOK engine=.*").matcher(r.stdout);
        check(r.ended && r.count(r.stdout, HOOK_ENDED) == 1 && r.count(r.stdout, "ISSUE56 EXIT HOOK engine=") == 1,
                what + " leaves R ended when the process exits [" + (hook.find() ? hook.group() : "no report at exit") + "]");
        int made = r.evaluations();
        check(r.ended && made == at, what + " makes no evaluation after the failed one: R made as many as the index of the failed one ["
                + (made < 0 ? "no count at exit" : made + " evaluations made, number " + at + " failed") + "]");
        List<String> wrong = new ArrayList<String>();
        if (!r.ended)
            wrong.add("the process did not end by itself");
        if (!r.files.equals(own(t)))
            wrong.add("the run directory holds " + r.files);
        for (int i = 0; i < t.inputs.length; i++)
            if (!new File(r.dir, t.inputs[i]).isFile() || !sha256(new File(r.dir, t.inputs[i])).equals(sha256(new File(testDir, "fixture/" + t.inputs[i]))))
                wrong.add("the input " + t.inputs[i] + " was changed");
        if (!new File(r.dir, "params.txt").isFile() || !read(new File(r.dir, "params.txt")).equals(r.params))
            wrong.add("the parameter file was changed");
        for (int i = 0; i < t.stays.length; i++) {
            File left = new File(r.dir, t.stays[i]), complete = new File(validRun.dir, t.stays[i]);
            if (!left.isFile() || !complete.isFile() || !Arrays.equals(Files.readAllBytes(left.toPath()), Files.readAllBytes(complete.toPath())))
                wrong.add(t.stays[i] + " is not what a complete run writes");
        }
        check(wrong.isEmpty(), what + " writes no result: it ends by itself, the run directory holds only what the test put there"
                + (t.stays.length > 0 ? " and what an earlier, complete step wrote as a complete run writes it," : ",") + " and the inputs are unchanged ["
                + (wrong.isEmpty() ? r.files.size() + " entries, " + t.inputs.length + " input files with the sha256 of the fixture"
                + (t.stays.length > 0 ? ", " + t.stays.length + " earlier files identical to those of a complete run" : "") : String.join("; ", wrong)) + "]");
        if (t.results.length == 0) {
            String[] scores = r.lines(r.stdout, "ISSUE56 PROBE SCORE ");
            check(r.ended && scores.length == at - 1 && !r.marker("ISSUE56 PROBE DONE"),
                    what + " returns no value for the failed block or any block after it [" + scores.length + " scores"
                            + (scores.length >= at ? ", the failed one: " + scores[at - 1].replaceAll("^.* value ", "") : "") + "]");
        }
    }

    static void tests() throws Exception {
        System.out.println("== ScoreBlocks: seven blocks, the third score fails ==");
        Tool scoreBlocks = new Tool("ScoreBlocks", "DataMining.util.ScoreBlocks", "-bic", "blocks_trajectory.txt", "-param", "params.txt", "-crits", "FEMCnonull")
                .inputs("blocks_trajectory.txt")
                .results(new String[]{"blocks_trajectory_FEMCnonull.txt", "blocks_trajectory__FEMCnonull_summary.txt"}, new int[]{7, 7})
                .done("^wrote \\.//blocks_trajectory__FEMCnonull_summary\\.txt$", true);
        Run scoreValid = valid(scoreBlocks);
        failing(scoreBlocks, "ScoreBlocks", 3, scoreValid);
        failingUnreadable(scoreBlocks, "ScoreBlocks", 3, scoreValid);
        // Two criteria: the seven scores of the first are complete and its list is written;
        // evaluation 10 is the third score of the second. The list of the first may stay.
        Tool scoreTwo = new Tool("ScoreBlocks", "DataMining.util.ScoreBlocks", "-bic", "blocks_trajectory.txt", "-param", "params.txt", "-crits",
                "FEMCnonull,MSECnonull")
                .inputs("blocks_trajectory.txt")
                .results(new String[]{"blocks_trajectory_FEMCnonull.txt", "blocks_trajectory_MSECnonull.txt", "blocks_trajectory__MSECnonull_summary.txt"},
                        new int[]{7, 7, 14})
                .done("^wrote \\.//blocks_trajectory__MSECnonull_summary\\.txt$", true)
                .stays("blocks_trajectory_FEMCnonull.txt");
        scoreTwo.call(CALL_MSEC);
        sanity(!CALL_MSEC.equals(CALL_FEMC), "the R calls of the two criteria of this run differ");
        Run scoreTwoValid = valid(scoreTwo, "ScoreBlocks (two criteria)");
        failing(scoreTwo, "ScoreBlocks (second criterion)", 10, scoreTwoValid);

        System.out.println("== BootBlocks: two blocks, each scored once and compared with 10000 random blocks ==");
        // Evaluation 10002 is the score of the second input block itself; evaluation 5 is the
        // score of a random block drawn for the first.
        Tool bootBlocks = new Tool("BootBlocks", "DataMining.BootBlocks", "blocks_two.txt", "params.txt")
                .inputs("blocks_two.txt")
                .results(new String[]{"blocks_two.txt_bootblocks.txt"}, new int[]{2})
                .done("^done 1\\t[0-9]+ s$", false);
        Run bootValid = valid(bootBlocks);
        failing(bootBlocks, "BootBlocks", 10002, bootValid);
        failing(bootBlocks, "BootBlocks (random block)", 5, bootValid);

        System.out.println("== ScoreMergedPairs: three pairs, the second score fails ==");
        // The criterion of this tool is fixed in its source (MSEC_KendallC_FEMC). Its null tables
        // come from the parameter file, so these runs have one that names them (issue 172).
        Tool pairs = new Tool("ScoreMergedPairs", "DataMining.util.ScoreMergedPairs", "overlap_pairs.txt", "blocks_pairs.txt", "__EXPR__", "params.txt")
                .inputs("overlap_pairs.txt", "blocks_pairs.txt")
                .results(new String[]{"overlap_pairs.txt_toplist_mergedeffect_min.txt", "overlap_pairs.txt_toplist_intersect_min.txt",
                        "overlap_pairs.txt_data_mergedeffect_min.txt"}, new int[]{2, 2, 3})
                .done("^wrote data_mergedeffect overlap_pairs\\.txt_data_mergedeffect_min\\.txt$", false)
                .call(CALL_PAIRS).pairTables();
        failing(pairs, "ScoreMergedPairs", 2, valid(pairs));

        // the parameter file of the fixture is for FEMCnonull and names no table of the fixed criterion
        pairs.pairTables = false;
        Run other = run(pairs, "ScoreMergedPairs-other-criterion", "none", 0, null);
        String[] otherLines = other.lines(other.stderr, "MAK FAILED");
        check(other.ended && other.exit == 1 && otherLines.length == 1 && otherLines[0].contains("stage=loading the null tables; ")
                        && otherLines[0].contains("MSEC for the criterion MSEC_KENDALLC_FEMC cannot be loaded: MEANMSEC_PATH = (not given)"),
                "ScoreMergedPairs with a parameter file made for another criterion is refused with exit status 1 and one failure line that names the table ["
                        + (other.ended ? "exit " + other.exit : "stopped by the test") + "; " + (otherLines.length == 1 ? otherLines[0] : otherLines.length + " failure lines") + "]");
        check(other.evaluations() == 0 && other.files.equals(own(pairs)),
                "ScoreMergedPairs with a parameter file made for another criterion scores nothing and leaves no result file " + other.seen());

        System.out.println("== ListMergeMembers: five blocks merge to three, five scores, the fourth fails ==");
        Tool listMerge = new Tool("ListMergeMembers", "DataMining.ListMergeMembers", "-dir", "blocks_groups.txt", "-crit", "FEMCnonull", "-param", "params.txt",
                "-out", "merged.txt")
                .inputs("blocks_groups.txt").results(new String[]{"merged.txt"}, new int[]{3}).done("^Done!$", true);
        Run listValid = valid(listMerge);
        failing(listMerge, "ListMergeMembers", 4, listValid);
        failingUnreadable(listMerge, "ListMergeMembers", 4, listValid);
        // With -debug y the tool writes the block list before and after each merge round. The
        // rounds score nothing and are complete before the first score, so these lists may stay.
        Tool listDebug = new Tool("ListMergeMembers", "DataMining.ListMergeMembers", "-dir", "blocks_groups.txt", "-crit", "FEMCnonull", "-param", "params.txt",
                "-out", "merged.txt", "-debug", "y")
                .inputs("blocks_groups.txt")
                .results(new String[]{"merged.txt", "blocks_groups_0.25_0.5_c_liven_reconstructed.txt", "blocks_groups_0.25_0.5_c_liven_mergelist.txt",
                        "blocks_groups_0.25_0.5_c_liven_round_0_bf.vbl", "blocks_groups_0.25_0.5_c_liven_round_0_af.vbl",
                        "blocks_groups_0.25_0.5_c_liven_round_1_bf.vbl", "blocks_groups_0.25_0.5_c_liven_round_1_af.vbl"}, new int[]{3, 3, 3, 5, 3, 3, 3})
                .done("^Done!$", true)
                .stays("blocks_groups_0.25_0.5_c_liven_round_0_bf.vbl", "blocks_groups_0.25_0.5_c_liven_round_0_af.vbl",
                        "blocks_groups_0.25_0.5_c_liven_round_1_bf.vbl", "blocks_groups_0.25_0.5_c_liven_round_1_af.vbl");
        Run listDebugValid = valid(listDebug, "ListMergeMembers (round lists)");
        failing(listDebug, "ListMergeMembers (round lists)", 4, listDebugValid);

        System.out.println("== ListMergeMembersPreComputed: the same input, the fourth score fails ==");
        Tool listMergePre = new Tool("ListMergeMembersPreComputed", "DataMining.ListMergeMembersPreComputed", "-dir", "blocks_groups.txt", "-crit", "FEMCnonull",
                "-param", "params.txt", "-out", "merged.txt")
                .inputs("blocks_groups.txt").results(new String[]{"merged.txt"}, new int[]{3}).done("^Done!$", true);
        failing(listMergePre, "ListMergeMembersPreComputed", 4, valid(listMergePre));

        System.out.println("== TreeMergeMembers: three merged blocks, the second score fails ==");
        Tool treeMerge = new Tool("TreeMergeMembers", "DataMining.TreeMergeMembers", "tree_levels.txt", "blocks_groups.txt", "treeout", "FEMCnonull", "params.txt",
                "0.001")
                .inputs("tree_levels.txt", "blocks_groups.txt")
                .results(new String[]{"blocks_groups_merged.txt", "blocks_groups_trim.txt", "treeout_toolarge.bic"}, new int[]{TREE_MERGED, 1, 0})
                .done("^Done!$", false);
        failing(treeMerge, "TreeMergeMembers", 2, valid(treeMerge));

        System.out.println("== EvaluateAllStarts: its scoring method through a probe, three blocks, the second score fails ==");
        // The tool cannot reach its scoring on any input, so there is no run of it to test.
        Tool evaluate = new Tool("EvaluateAllStarts", "DataMining.Issue56EvaluateProbe", "in", "work", "params.txt")
                .dirs("in", "work").done("^ISSUE56 PROBE DONE$", true);
        failing(evaluate, "EvaluateAllStarts", 2, valid(evaluate));

        System.out.println("== A failure before the scoring call starts, after an earlier failed evaluation (issue 91) ==");
        // The probe first makes one evaluation fail and catches it, which leaves that R call on
        // record, then takes away what the scoring method of EvaluateAllStarts needs, so that it
        // throws before its scoring call starts. The line must name no R call. This is the one
        // tool whose scoring method can be called twice in one JVM; in the others a tool object
        // cannot be built without running the whole tool.
        Tool evaluateEarlier = new Tool("EvaluateAllStarts", "DataMining.Issue56EvaluateProbe", "in", "work", "params.txt", "earlier-call")
                .dirs("in", "work").done("^ISSUE56 PROBE DONE$", true);
        Run earlier = run(evaluateEarlier, "EvaluateAllStarts-earlier-call", "none", 0, null);
        Matcher caught = Pattern.compile("ISSUE56 PROBE EARLIER FAILURE CAUGHT .*").matcher(earlier.stdout);
        String caughtLine = caught.find() ? caught.group() : "no such step";
        check(caughtLine.startsWith("ISSUE56 PROBE EARLIER FAILURE CAUGHT DataMining.MinerFailure scoring=true call=" + CALL_FEMC),
                "EvaluateAllStarts after an earlier failed evaluation: that evaluation failed, was caught, and left its R call on record ["
                        + caughtLine.replace("ISSUE56 PROBE EARLIER FAILURE CAUGHT ", "") + "]");
        String[] earlierLines = earlier.lines(earlier.stderr, "MAK FAILED");
        check(earlier.ended && earlier.exit == 1 && earlierLines.length == 1 && Pattern.compile("^MAK FAILED exit=1; sequence=none; stage=scoring in EvaluateAllStarts; "
                        + "reason=java\\.lang\\.NullPointerException.*; call=none; block=1,2,3,4,9/1,2,3; R error=none; start=none; report=none$").matcher(earlierLines[0]).matches(),
                "EvaluateAllStarts after an earlier failed evaluation: a failure before the scoring call starts is reported for its own block and with no R call ["
                        + (earlier.ended ? "exit " + earlier.exit : "stopped by the test") + "; " + (earlierLines.length == 1 ? earlierLines[0] : earlierLines.length + " failure lines") + "]");

        System.out.println("== The method that ends a tool, called directly on its three paths (issue 91) ==");
        // other throwable: the failure is built around it. MinerFailure: it is handed on as it
        // is. A failure that cannot be built: the block is too large to format in the small heap
        // of that run, so the throwable itself is handed on, with no block and no stage.
        String[][] helpers = {{"BootBlocks", "DataMining.BootBlocks"}, {"ScoreBlocks", "DataMining.util.ScoreBlocks"},
                {"ScoreMergedPairs", "DataMining.util.ScoreMergedPairs"}, {"ListMergeMembers", "DataMining.ListMergeMembers"},
                {"ListMergeMembersPreComputed", "DataMining.ListMergeMembersPreComputed"}, {"TreeMergeMembers", "DataMining.TreeMergeMembers"},
                {"EvaluateAllStarts", "DataMining.EvaluateAllStarts"}};
        String[][] paths = {{"another throwable", "plain"}, {"a MinerFailure", "failure"}, {"a failure that cannot be built", "unformattable"}};
        String thrown = "java\\.lang\\.IllegalStateException: issue 56 helper probe";
        for (int i = 0; i < helpers.length; i++)
            for (int j = 0; j < paths.length; j++) {
                String mode = paths[j][1];
                Tool helper = new Tool(helpers[i][0], "DataMining.Issue56HelperProbe", helpers[i][1], mode).done("^ISSUE56 HELPER PROBE RETURNED$", true);
                Run h = run(helper, helpers[i][0] + "-helper-" + mode, "none", 0, mode.equals("unformattable") ? "64m" : null);
                String expect = "^MAK FAILED exit=1; sequence=none; " + (mode.equals("plain") ? "stage=scoring in " + helpers[i][0] + "; reason=" + thrown + "; call=none; block=1,2,3/4,5"
                        : mode.equals("failure") ? "stage=scoring in " + helpers[i][0] + "; reason=issue 56 helper probe; call=probe\\.call\\(\\); block=1,2,3/4,5"
                        : "stage=outside the search; reason=" + thrown + "; call=none; block=none") + "; R error=none; start=none; report=none$";
                String[] lines = h.lines(h.stderr, "MAK FAILED");
                int traces = h.count(h.stdout, "\tat DataMining.Issue56HelperProbe.main(");
                boolean reached = h.marker("ISSUE56 HELPER PROBE CALLING " + mode) && !h.marker("ISSUE56 HELPER PROBE RETURNED");
                check(reached && h.ended && h.exit == 1 && lines.length == 1 && Pattern.compile(expect).matcher(lines[0]).matches() && traces == 1
                                && h.count(h.stderr, "\tat ") == 0,
                        helpers[i][0] + " helper given " + paths[j][0] + ": exit status 1, one failure line, and the stack trace once, on standard output ["
                                + (!reached ? (h.marker("ISSUE56 HELPER PROBE NO HELPER") ? "not run: this jar has no scoreFailed in the class" : "the helper was not reached or returned")
                                : (h.ended ? "exit " + h.exit : "stopped by the test") + ", " + traces + " on standard output, "
                                + (lines.length == 1 ? lines[0] : lines.length + " failure lines")) + "]");
            }
    }

    /* merged blocks of the tree fixture that score above the cutoff given to the tool */
    static final int TREE_MERGED = 3;
}
