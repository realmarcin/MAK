// Date: 2026-12-26
// Issue: realmarcin/MAK #56 (the scoring and merge tools must end when a score fails).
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
//        standard error, that names the failed block, the reason, the R call and R's error,
//        leave R ended, and write no result. For two tools a second kind of failure is run as
//        well: a score too large for a small Java heap, so that reading it throws
//        OutOfMemoryError, which is neither a MinerFailure nor an Exception.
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
        List<String> files;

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
        write(new File(r.dir, "params.txt"), params);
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
        String[] names = r.dir.list();
        Arrays.sort(names);
        r.files = new ArrayList<String>(Arrays.asList(names));
        System.out.println("RUN " + name + ": inject " + inject + " at " + at + (heap != null ? ", heap " + heap : "") + ", " + (r.ended ? "exit " + r.exit : "stopped by the test")
                + ", files " + r.files);
        return r;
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

    /* The files of a run directory that the test itself put there, and those that a step
       wrote which was complete before the failed score. */
    static List<String> own(Tool t) {
        List<String> l = new ArrayList<String>(Arrays.asList(t.inputs));
        l.addAll(Arrays.asList(t.dirs));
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

    /* A valid run: nothing injected. Its result files are kept for the comparison of two jars. */
    static Run valid(Tool t) throws Exception {
        String what = t.name + " valid run";
        Run r = run(t, t.name + "-valid", "none", 0, null);
        sanity(r.marker("ISSUE11 INJECT FILE LOADED mode none") && !r.marker("ISSUE11 INJECTION FIRED"),
                what + ": the R methods file of the tests was loaded and injected nothing");
        if (t.exits)
            check(r.finished && r.ended && r.exit == 0, what + " finishes its work and ends with exit status 0 " + r.seen());
        else
            check(r.finished && !r.ended, what + " finishes its work and then does not end, as on master a67312d8; the test stops it " + r.seen());
        StringBuilder counts = new StringBuilder();
        boolean all = true;
        File kept = new File(work, "valid-outputs/" + t.name);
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
        Run r = run(t, label.replace(' ', '-').replace("(", "").replace(")", "") + "-failed-score", inject, at, heap);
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
        String format = "^MAK FAILED exit=1; sequence=none; stage=scoring in " + Pattern.quote(t.name) + "; reason=" + reason + "; "
                + "call=Critp\\.final\\(Ic,Jc,.*\\); block=" + Pattern.quote(String.valueOf(block)) + "; R error=" + rerror + "$";
        check(errLines.length == 1 && Pattern.compile(format).matcher(line).matches(),
                what + ": the line names the tool, the failed block, the reason, the R call and R's error [" + line + "]");
        // every other line on standard error is one a valid run prints too
        List<String> validErr = Arrays.asList(validRun.stderr.split("\n", -1));
        String[] err = r.stderr.split("\n", -1);
        int other = 0;
        for (int i = 0; i < err.length; i++)
            if (err[i].length() > 0 && !err[i].startsWith("MAK FAILED") && !validErr.contains(err[i])) other++;
        check(other == 0, what + " prints nothing else on standard error that a valid run does not print [" + other + " other lines]");
        Matcher hook = Pattern.compile("ISSUE56 EXIT HOOK .*").matcher(r.stdout);
        check(r.ended && r.count(r.stdout, HOOK_ENDED) == 1 && r.count(r.stdout, "ISSUE56 EXIT HOOK") == 1,
                what + " leaves R ended when the process exits [" + (hook.find() ? hook.group() : "no report at exit") + "]");
        check(r.files.equals(own(t)), what + " writes no result: the run directory holds only what the test put there"
                + (t.stays.length > 0 ? " and what an earlier, complete step wrote " : " ") + r.seen());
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
                .results(new String[]{"blocks_trajectory_MSECnonull.txt", "blocks_trajectory__MSECnonull_summary.txt"}, new int[]{7, 14})
                .done("^wrote \\.//blocks_trajectory__MSECnonull_summary\\.txt$", true)
                .stays("blocks_trajectory_FEMCnonull.txt");
        failing(scoreTwo, "ScoreBlocks (second criterion)", 10, scoreValid);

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
        // The criterion of this tool is fixed in its source (MSEC_KendallC_FEMC) and the fixture
        // names no null tables for it, so the null-value object prints stack traces of its own
        // on standard error in every run, valid or not.
        Tool pairs = new Tool("ScoreMergedPairs", "DataMining.util.ScoreMergedPairs", "overlap_pairs.txt", "blocks_pairs.txt", "__EXPR__", "params.txt")
                .inputs("overlap_pairs.txt", "blocks_pairs.txt")
                .results(new String[]{"overlap_pairs.txt_toplist_mergedeffect_min.txt", "overlap_pairs.txt_toplist_intersect_min.txt",
                        "overlap_pairs.txt_data_mergedeffect_min.txt"}, new int[]{2, 2, 3})
                .done("^wrote data_mergedeffect overlap_pairs\\.txt_data_mergedeffect_min\\.txt$", false);
        failing(pairs, "ScoreMergedPairs", 2, valid(pairs));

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
                .inputs("blocks_groups.txt").results(new String[]{"merged.txt"}, new int[]{3}).done("^Done!$", true)
                .stays("blocks_groups_0.25_0.5_c_liven_round_0_bf.vbl", "blocks_groups_0.25_0.5_c_liven_round_0_af.vbl",
                        "blocks_groups_0.25_0.5_c_liven_round_1_bf.vbl", "blocks_groups_0.25_0.5_c_liven_round_1_af.vbl");
        failing(listDebug, "ListMergeMembers (round lists)", 4, listValid);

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
    }

    /* merged blocks of the tree fixture that score above the cutoff given to the tool */
    static final int TREE_MERGED = 3;
}
