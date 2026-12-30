// Date: 2026-12-28
// Issue: realmarcin/MAK #54 (checked output files and the failure report of the miners), with
//        #120 (the writer syncs a file before the rename), and part of #4; #127 and #128.
// Purpose: Child-process tests. Each test runs the real DataMining.RunMiner (some run
//        RunMinerSeries, and some run MinerFast itself through Issue54FastRun, because the
//        command RunMinerFast runs Miner) as a separate process with real JRI on the small
//        synthetic fixture of the issue 11 tests, read in place, and checks the exit status,
//        the one failure line on standard error, the failure report, and which files exist
//        afterwards. What goes wrong is set up in the directory of the run (a directory at
//        the name of a file the run owes, an older report, a leftover temporary file) or
//        happens at a chosen evaluation through the R methods file fixture/inject_outputs.R.
//        Three groups of checks run in this JVM: MinerFailure alone, the names of the
//        temporary files, both asked through reflection so that the tests compile against a
//        jar that lacks them, and one run of Issue54BuildCall in its own JVM.
//        The same checks run against any MAK jar; an older jar is expected to fail many. For
//        each run an OBSERVED line says what the jar under test did, with the directories of
//        the test run written as words so that the lines of two jars can be compared.
// Inputs: system properties issue54.jar (MAK jar under test), issue54.jriDir (JRI.jar and
//        libjri), issue54.work (new directory for the runs), issue54.fixtures (directory with
//        the generated fixture files), issue54.testDir (this directory), issue54.fixture11
//        (the fixture directory of the issue 11 tests), issue54.minerR (the real Miner.R),
//        issue54.classes (the compiled tests, for Issue54BuildCall and Issue54FastRun). The environment must
//        carry R_HOME, and R_LIBS if needed.
// Outputs: one directory per run under issue54.work; issue54.work/valid-outputs with the four
//        result files of the valid run of Miner, and valid-outputs-fast with those of the
//        valid run of MinerFast, in a form two jars can be compared in; one RUN line
//        per run, one PASS or FAIL line per check, OBSERVED lines and a summary line on
//        standard output. Exit status 0 when every check passes, 1 when a check fails, 2
//        when the tests could not run.
// Run it through issue54_run_tests.sh in this directory.

import java.io.File;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.concurrent.TimeUnit;

public class Issue54OutputRuns {
    static final int TIMEOUT_SECONDS = 60;
    /* a killed process must be gone within this time, or the tests stop */
    static final int KILL_SECONDS = 20;
    static final String STEM = "fx_20261225_-1";
    static final String REPORT = STEM + "_run_failed.txt";
    static final String FULL = STEM + "_S_1_full_top100.txt", PRE = STEM + "_pre_top100.txt", PRM = STEM + "_sesi_parameters.txt", TOP = STEM + "_S_1_toplist.txt";
    /* the four output files of a completed run of the main fixture, in the order they are renamed in */
    static final String[] NORMAL = {FULL, PRE, PRM, TOP};
    static final String[] WHAT = {"the full ranking", "the pre-criterion ranking", "the parameters", "the trajectory"};
    static final String IS_DIR = ": it exists and is not a regular file: it is a directory";
    static final String TWO_BLOCKS = "INIT_BLOCKS = { #two starting blocks\n1,2,3,4/1,2,3\n5,6,7,8/4,5,6\n}\n#a line the reader of the parameters passes over";
    /* the class that runs MinerFast itself, and what it prints when it did */
    static final String FAST = "Issue54FastRun", FAST_RAN = "ISSUE54 MINER DataMining.MinerFast";
    static final String ONE_BLOCK = "INIT_BLOCKS = {1,2,3,4/1,2,3} #Sets (currently 1) of initialization blocks for algorithm";

    static int pass = 0, fail = 0;
    /* every run, in the order the runs were made */
    static final List<Run> RUNS = new ArrayList<Run>();
    static File work, fixtures, testDir, fixture11;
    static String jar, jriDir, minerR, classes;
    /* the trajectory rows of the valid run */
    static String[] validRows = new String[0];

    interface Setup {
        void run(File dir, File out) throws Exception;
    }

    interface Test {
        /* null when the check holds, otherwise what was found */
        String run() throws Exception;
    }

    /* What a run is started with. */
    static final class Spec {
        final String name;
        String main = "DataMining.RunMiner", inject = "none";
        int at = 0;
        boolean outSub = false;
        Run into = null;
        List<String[]> edits = new ArrayList<String[]>();
        List<Setup> setups = new ArrayList<Setup>();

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

        Spec setup(Setup s) {
            setups.add(s);
            return this;
        }

        /* the output directory is a directory of its own under the run directory, so that it
           can be made read-only or removed while the logs of the run stay */
        Spec outSub() {
            outSub = true;
            return this;
        }

        /* run in the directory of an earlier run, on what that run left */
        Spec into(Run earlier) {
            into = earlier;
            return this;
        }

        Spec main(String cls) {
            main = cls;
            return this;
        }

        /* a directory at the name of a file in the output directory, with a file in it or empty */
        Spec directoryAt(final String name, final boolean withFile) {
            return setup(new Setup() {
                public void run(File dir, File out) throws Exception {
                    File d = new File(out, name);
                    if (!d.mkdirs()) throw new IllegalStateException("cannot create " + d);
                    if (withFile) write(new File(d, "kept.txt"), "kept\n");
                }
            });
        }

        /* a symbolic link at the name of a file in the output directory, to a file beside it
           that holds the content given, or to nothing when the content is null */
        Spec linkAt(final String name, final String target, final String content) {
            return setup(new Setup() {
                public void run(File dir, File out) throws Exception {
                    if (!out.isDirectory() && !out.mkdirs()) throw new IllegalStateException("cannot create " + out);
                    if (content != null) write(new File(out, target), content);
                    Files.createSymbolicLink(new File(out, name).toPath(), Paths.get(target));
                }
            });
        }

        Spec fileAt(final String name, final String content) {
            return setup(new Setup() {
                public void run(File dir, File out) throws Exception {
                    if (!out.isDirectory() && !out.mkdirs()) throw new IllegalStateException("cannot create " + out);
                    write(new File(out, name), content);
                }
            });
        }
    }

    /* What one child run left behind. */
    static final class Run {
        String name, paramPath;
        File dir, out;
        int exit;
        boolean timedOut;
        String stdout = "", stderr = "";
        /* the names in the output directory when the run had ended; empty when it is gone */
        List<String> files = new ArrayList<String>();

        String[] errLines() {
            List<String> l = new ArrayList<String>();
            for (String s : stderr.split("\n")) if (s.trim().length() > 0) l.add(s);
            return l.toArray(new String[0]);
        }

        /* the one line of the failure, or null */
        String line() {
            String[] l = errLines();
            return l.length == 1 && l[0].startsWith("MAK FAILED") ? l[0] : null;
        }

        boolean has(String file) {
            return files.contains(file);
        }

        boolean isFile(String name) {
            return Files.isRegularFile(new File(out, name).toPath(), LinkOption.NOFOLLOW_LINKS);
        }

        String report() throws Exception {
            return isFile(REPORT) ? read(new File(out, REPORT)) : null;
        }

        String ending() {
            return timedOut ? "stopped by the test" : "exit " + exit;
        }

        /* every file under the run directory whose name ends in .part */
        List<String> parts() {
            List<String> l = new ArrayList<String>();
            collect(dir, "", l);
            return l;
        }

        private void collect(File d, String prefix, List<String> into) {
            File[] fs = d.listFiles();
            for (int i = 0; fs != null && i < fs.length; i++) {
                if (fs[i].isDirectory() && !Files.isSymbolicLink(fs[i].toPath())) collect(fs[i], prefix + fs[i].getName() + "/", into);
                else if (fs[i].getName().endsWith(".part")) into.add(prefix + fs[i].getName());
            }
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
        if (v == null || v.length() == 0) throw new IllegalStateException("missing -D" + property);
        return v;
    }

    /* A text with the directories of this test run written as words, and with the name of a
       temporary file, which depends on the path of the parameter file and so on where the tests
       run, written as TEMPORARY.part. */
    static String portable(String s) {
        return s.replace(work.getPath(), "WORK").replace(fixtures.getPath(), "FIXTURES").replace(fixture11.getPath(), "FIXTURE11").replace(testDir.getPath(), "TESTS")
                .replaceAll("[0-9a-f]{32}\\.part", "TEMPORARY.part");
    }

    static void check(String name, String what, Test t) {
        String found;
        try {
            found = t.run();
        } catch (Throwable e) {
            found = "the check could not be made: " + e;
        }
        if (found == null) {
            pass++;
            System.out.println("PASS " + name + ": " + portable(what));
        } else {
            fail++;
            System.out.println("FAIL " + name + ": " + portable(what) + " [" + portable(found).replace('\n', ' ').replace('\t', ' ') + "]");
        }
    }

    /* The fields of a failure line by position: exit, sequence, stage, reason, call, block,
       R error, start, report. A line of the nine fields splits at "; " into exactly nine
       parts, because no value holds a semicolon. A line of an older jar has seven fields and
       values that may hold one; its start and report are null. null when the line is not a
       failure line. */
    static String[] fields(String line) {
        if (line == null || !line.startsWith("MAK FAILED exit=")) return null;
        String[] keys = {"MAK FAILED exit=", "sequence=", "stage=", "reason=", "call=", "block=", "R error=", "start=", "report="};
        String[] parts = line.split("; ", -1);
        if (parts.length == 9) {
            String[] f = new String[9];
            for (int i = 0; i < 9; i++) {
                if (!parts[i].startsWith(keys[i])) return older(line);
                f[i] = parts[i].substring(keys[i].length());
            }
            return f;
        }
        return older(line);
    }

    static String[] older(String line) {
        java.util.regex.Matcher m = java.util.regex.Pattern.compile("^MAK FAILED exit=(\\d+); sequence=(.*?); stage=(.*?); reason=(.*?); call=(.*?); block=(.*?); R error=(.*)$").matcher(line);
        if (!m.matches()) return null;
        return new String[]{m.group(1), m.group(2), m.group(3), m.group(4), m.group(5), m.group(6), m.group(7), null, null};
    }

    /* Runs one command of MAK once. */
    static Run run(Spec s) throws Exception {
        Run r = new Run();
        r.name = s.name;
        r.dir = s.into != null ? s.into.dir : new File(work, s.name);
        if (s.into == null && !r.dir.mkdirs()) throw new IllegalStateException("cannot create " + r.dir);
        boolean series = s.main.equals("DataMining.RunMinerSeries");
        File outdir = s.into != null ? s.into.out : s.outSub ? new File(r.dir, "out") : r.dir;
        // the series writes into a directory named after the regulon, relative to where it runs
        r.out = series ? new File(r.dir, "REGA") : outdir;
        if (s.outSub && s.into == null && !outdir.mkdirs()) throw new IllegalStateException("cannot create " + outdir);
        String params = read(new File(fixture11, "params_main.template.txt"))
                .replace("__OUTDIR__", outdir.getPath())
                .replace("__FIXDIR__", fixtures.getPath())
                .replace("__RMETHODS__", new File(testDir, "fixture/inject_outputs.R").getPath());
        for (String[] e : s.edits) {
            if (!params.contains(e[0])) throw new IllegalStateException("parameter template has no '" + e[0] + "'");
            params = params.replace(e[0], e[1]);
        }
        File paramFile = new File(r.dir, "params.txt");
        r.paramPath = paramFile.getPath();
        write(paramFile, params);
        for (Setup setup : s.setups) setup.run(r.dir, r.out);

        List<String> cmd = new ArrayList<String>();
        cmd.add(new File(System.getProperty("java.home"), "bin/java").getPath());
        String spec = System.getProperty("java.specification.version");
        if (!spec.startsWith("1.") && Integer.parseInt(spec) >= 24)
            cmd.add("--enable-native-access=ALL-UNNAMED");
        cmd.add("-Djava.library.path=" + jriDir);
        cmd.add("-Xmx1G");
        cmd.add("-cp");
        // a main of these tests is in the compiled tests, before the jar
        cmd.add((s.main.startsWith("Issue54") ? classes + File.pathSeparator : "") + jar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath());
        cmd.add(s.main);
        cmd.add("-param");
        cmd.add(paramFile.getPath());
        if (series) {
            cmd.add("-regulons");
            cmd.add(new File(fixture11, "regulons.txt").getPath());
            cmd.add("-dataset");
            cmd.add(new File(fixtures, "expr_main.txt").getPath());
        } else {
            cmd.add("-debug");
            cmd.add("0");
        }
        Map<String, String> env = new java.util.TreeMap<String, String>();
        env.put("MAK_ISSUE54_MINER_R", minerR);
        env.put("MAK_ISSUE54_INJECT", s.inject);
        env.put("MAK_ISSUE54_AT", String.valueOf(s.at));
        env.put("MAK_ISSUE54_OUTDIR", outdir.getPath());
        child(r, cmd, env, s.name);
        String[] names = r.out.isDirectory() ? r.out.list() : new String[0];
        Arrays.sort(names);
        for (String n : names) if (!n.startsWith("stdout-") && !n.startsWith("stderr-") && !n.equals("params.txt")) r.files.add(n);
        System.out.println(portable("RUN " + s.name + ": " + s.main + ", inject " + s.inject + " at " + s.at + ", " + r.ending() + ", files " + r.files));
        return r;
    }

    /* Starts a process in the directory of a run, with a time limit, and reads its two streams. */
    static void child(Run r, List<String> cmd, Map<String, String> env, String label) throws Exception {
        ProcessBuilder pb = new ProcessBuilder(cmd);
        pb.directory(r.dir);
        pb.environment().remove("CLASSPATH");
        pb.environment().putAll(env);
        File out = new File(r.dir, "stdout-" + label + ".log"), err = new File(r.dir, "stderr-" + label + ".log");
        pb.redirectInput(new File("/dev/null"));
        pb.redirectOutput(out);
        pb.redirectError(err);
        Process p = pb.start();
        if (p.waitFor(TIMEOUT_SECONDS, TimeUnit.SECONDS)) {
            r.exit = p.exitValue();
        } else {
            p.destroyForcibly();
            if (!p.waitFor(KILL_SECONDS, TimeUnit.SECONDS))
                throw new IllegalStateException("the process of run " + label + " was killed and is still there after " + KILL_SECONDS + " s");
            r.timedOut = true;
            r.exit = -1;
        }
        r.stdout = read(out);
        r.stderr = read(err);
        RUNS.add(r);
    }

    /* What the jar under test did in a run, in one line. */
    static void observe(Run r) {
        String[] lines = r.errLines();
        System.out.println(portable("OBSERVED " + r.name + ": " + r.ending() + "; lines on standard error " + lines.length + "; the first: " + (lines.length == 0 ? "none" : lines[0])
                + "; files in the output directory " + r.files + "; temporary files " + r.parts()));
    }

    /* A failed run: it ends by itself with the exit status, prints exactly one line on standard
       error, and that line has the nine fields with the given values. A reason that ends in *
       is the start of the reason. A null value is not checked. The same line is on standard
       output after EX: for a failure a miner reported. */
    static void failure(final Run r, final int code, final String sequence, final String stage, final String reason, final String start, final String report, final boolean ex) {
        check(r.name, "the run ends by itself with exit " + code, new Test() {
            public String run() {
                return !r.timedOut && r.exit == code ? null : r.ending();
            }
        });
        check(r.name, "standard error holds exactly one line, the failure line", new Test() {
            public String run() {
                String[] l = r.errLines();
                return r.line() != null ? null : l.length + " lines" + (l.length > 0 ? ": " + l[0] : "");
            }
        });
        check(r.name, "the line splits at semicolon and space into exactly nine fields: exit=" + code + (sequence == null ? "" : ", sequence=" + sequence) + ", stage=" + stage + ", reason=" + reason
                + ", call=none, block=none" + (start == null ? "" : ", start=" + start) + (report == null ? "" : ", report=" + report), new Test() {
            public String run() {
                String line = r.line();
                if (line == null) return "no failure line";
                String[] f = fields(line);
                if (f == null || line.split("; ", -1).length != 9 || f[7] == null) return line;
                boolean ok = f[0].equals("" + code) && (sequence == null || f[1].equals(sequence)) && f[2].equals(stage)
                        && (reason.endsWith("*") ? f[3].startsWith(reason.substring(0, reason.length() - 1)) : f[3].equals(reason))
                        && f[4].equals("none") && f[5].equals("none") && (start == null || f[7].equals(start)) && (report == null || f[8].equals(report));
                return ok ? null : line;
            }
        });
        if (ex)
            check(r.name, "standard output holds the same line once, after EX:", new Test() {
                public String run() {
                    String line = r.line();
                    if (line == null) return "no failure line";
                    int n = 0;
                    for (String s : r.stdout.split("\n")) if (s.equals("EX:" + line)) n++;
                    return n == 1 ? null : n + " copies";
                }
            });
    }

    /* The failure report of a run: it is there, starts with the line of standard error, which
       names the report itself, holds the start and the stage in rows of their own, and the
       given number of trajectory rows, which are the first rows of the valid run's. */
    static void reported(final Run r, final String start, final String stage, final int blocks) {
        reported(r, start, stage, blocks, validRows);
    }

    /* The same, against the trajectory rows of the valid run of the miner that ran. */
    static void reported(final Run r, final String start, final String stage, final int blocks, final String[] validRows) {
        check(r.name, "the failure report is written, starts with the failure line, which names the report, and holds the rows start: " + start + " and stage: " + stage + " and "
                + (blocks < 0 ? "the trajectory" : blocks + " trajectory rows"), new Test() {
            public String run() throws Exception {
                String report = r.report(), line = r.line();
                if (report == null) return "no report";
                if (line == null) return "no failure line";
                String[] f = fields(line);
                if (f == null || f[8] == null || !f[8].equals(new File(r.out, REPORT).getPath())) return line;
                if (!report.startsWith(line + "\n")) return "the report starts with: " + report.split("\n")[0];
                if (!report.contains("\nstart: " + start + "\n") || !report.contains("\nstage: " + stage + "\n") || !report.contains("\nreason: ") || !report.contains("\nR error: ")) return "a row is missing";
                int n = blocks < 0 ? validRows.length : blocks;
                if (!report.contains("\ntrajectory so far: " + n + " blocks\n")) return "not " + n + " blocks";
                for (int i = 0; blocks < 0 && i < validRows.length; i++) if (!report.contains("\n" + validRows[i] + "\n")) return "row " + (i + 1) + " of the valid trajectory is missing";
                return null;
            }
        });
    }

    static void noReport(final Run r, final String because) {
        check(r.name, "no report is written, and standard output says once why: " + because, new Test() {
            public String run() {
                if (r.isFile(REPORT)) return "a report is there";
                int n = 0;
                for (String s : r.stdout.split("\n")) if (s.startsWith("MAK could not write the failure report ")) n++;
                return n == 1 ? null : n + " lines on standard output about the report";
            }
        });
    }

    /* None of the four output files of this run is under its final name, apart from the names
       given, which were there before, and no temporary file is left. */
    static void nothingFinal(final Run r, final String... before) {
        check(r.name, "no file of this run is under a final name, and no temporary file is left", new Test() {
            public String run() {
                List<String> there = new ArrayList<String>();
                for (String n : NORMAL) if (r.isFile(n) && !Arrays.asList(before).contains(n)) there.add(n);
                return there.isEmpty() && r.parts().isEmpty() ? null : "files " + there + ", temporary files " + r.parts();
            }
        });
    }

    /* A completed run: exit 0, the four files, no report, no failure line on either stream, no temporary file. */
    static void completed(final Run r) {
        check(r.name, "the run ends by itself with exit 0 and leaves its four output files, no failure report and no temporary file", new Test() {
            public String run() {
                if (r.timedOut || r.exit != 0) return r.ending();
                for (String n : NORMAL) if (!r.isFile(n)) return n + " is missing among " + r.files;
                return !r.isFile(REPORT) && !Files.exists(new File(r.out, REPORT).toPath(), LinkOption.NOFOLLOW_LINKS) && r.parts().isEmpty() ? null : "files " + r.files + ", temporary files " + r.parts();
            }
        });
        check(r.name, "no failure line on either stream, and nothing on standard error", new Test() {
            public String run() {
                if (r.errLines().length != 0) return r.errLines().length + " lines on standard error: " + r.errLines()[0];
                return r.stdout.contains("MAK FAILED") ? "a failure line on standard output" : null;
            }
        });
    }

    /* The data rows of a result file: every line after the first, which holds the parameter path and the run time. */
    static String body(File f) throws Exception {
        String s = read(f);
        return s.substring(s.indexOf('\n') + 1);
    }

    /* The four files of a run hold what those of the valid run hold: the rankings and the
       trajectory apart from their first line, the parameters apart from the run directory. */
    static void sameAsValid(final Run r, final Run valid, final String what) {
        check(r.name, what, new Test() {
            public String run() throws Exception {
                for (String n : new String[]{FULL, PRE, TOP})
                    if (!r.isFile(n) || !body(new File(r.out, n)).equals(body(new File(valid.out, n)))) return n + " differs";
                return r.isFile(PRM) && read(new File(r.out, PRM)).replace(r.out.getPath(), "OUT").equals(read(new File(valid.out, PRM)).replace(valid.out.getPath(), "OUT")) ? null : PRM + " differs";
            }
        });
    }

    /* The run was a run of MinerFast: the class that starts it names the class of the miner
       that ran, once, and, where the run left a report, the trace in it has frames of
       MinerFast and none of Miner. */
    static void ranFast(final Run r, final boolean report) {
        check(r.name, "MinerFast ran: the class of the miner is named once as DataMining.MinerFast" + (report ? ", and the trace in the report has frames of MinerFast and none of Miner" : ""), new Test() {
            public String run() throws Exception {
                int n = 0;
                for (String s : r.stdout.split("\n")) if (s.equals(FAST_RAN)) n++;
                if (n != 1) return n + " lines that name MinerFast";
                if (!report) return null;
                String text = r.report();
                if (text == null) return "no report";
                return text.contains("\tat DataMining.MinerFast.") && !text.contains("\tat DataMining.Miner.") ? null : "the trace has no frame of MinerFast, or one of Miner";
            }
        });
    }

    /* The symbolic link at the name of the report is as the test made it: a link to the same
       target; the file it points to holds what it held, or is still absent. */
    static String linkAsItWas(Run r, String target, String content) throws Exception {
        Path link = new File(r.out, REPORT).toPath(), to = new File(r.out, target).toPath();
        if (!Files.isSymbolicLink(link)) return "the name of the report does not hold a symbolic link";
        if (!Files.readSymbolicLink(link).toString().equals(target)) return "the link points to " + Files.readSymbolicLink(link);
        if (content == null) return Files.exists(to, LinkOption.NOFOLLOW_LINKS) ? "the file the link points to was created" : null;
        return Files.isRegularFile(to, LinkOption.NOFOLLOW_LINKS) && read(to.toFile()).equals(content) ? null : "the file the link points to changed";
    }

    static String sha(String text, int n) throws Exception {
        StringBuilder sb = new StringBuilder();
        for (byte b : MessageDigest.getInstance("SHA-256").digest(text.getBytes(StandardCharsets.UTF_8))) sb.append(String.format("%02x", b));
        return sb.substring(0, n);
    }

    /* The temporary name of a file a miner writes, by its documented rule, worked out here
       apart from the miner: 32 hexadecimal digits of the SHA-256 digest of the final file
       name, a slash, the start, a slash and the path of the parameter file, and .part. */
    static String tempName(String finalName, String start, String paramPath) throws Exception {
        return sha(finalName + "/" + start + "/" + paramPath, 32) + ".part";
    }

    /* Asks a miner of the jar under test for the temporary file of a path. */
    static String tempAsked(String cls, String path, String start, String param) throws Exception {
        Method m;
        try {
            m = Class.forName(cls).getDeclaredMethod("tempPath", String.class, String.class, String.class);
        } catch (NoSuchMethodException e) {
            return "this jar has no " + cls.substring(cls.lastIndexOf('.') + 1) + ".tempPath(path, start, parameter file)";
        }
        m.setAccessible(true);
        return (String) m.invoke(null, path, start, param);
    }

    public static void main(String[] args) {
        int status;
        try {
            tests();
            System.out.println("ISSUE54 OUTPUT RUNS SUMMARY pass=" + pass + " fail=" + fail);
            status = fail == 0 ? 0 : 1;
        } catch (Throwable t) {
            System.out.println("ISSUE54 OUTPUT RUNS ERROR " + t);
            t.printStackTrace(System.out);
            status = 2;
        }
        System.out.flush();
        System.exit(status);
    }

    static void tests() throws Exception {
        jar = new File(need("issue54.jar")).getCanonicalPath();
        jriDir = new File(need("issue54.jriDir")).getCanonicalPath();
        work = new File(need("issue54.work")).getCanonicalFile();
        fixtures = new File(need("issue54.fixtures")).getCanonicalFile();
        testDir = new File(need("issue54.testDir")).getCanonicalFile();
        fixture11 = new File(need("issue54.fixture11")).getCanonicalFile();
        minerR = new File(need("issue54.minerR")).getCanonicalPath();
        classes = new File(need("issue54.classes")).getCanonicalPath();
        if (work.exists()) throw new IllegalStateException("work directory exists: " + work);
        if (!work.mkdirs()) throw new IllegalStateException("cannot create " + work);

        System.out.println("== 1. A valid run ==");
        final Run valid = run(new Spec("valid"));
        observe(valid);
        check(valid.name, "the R methods file of these tests was loaded, and the run made evaluations", new Test() {
            public String run() {
                return valid.stdout.contains("ISSUE54 INJECT FILE LOADED mode none") && valid.stdout.contains("ISSUE54 EVALUATION 10 ") ? null : "no marker";
            }
        });
        completed(valid);
        if (valid.isFile(TOP)) {
            List<String> rows = new ArrayList<String>();
            String[] lines = read(new File(valid.out, TOP)).split("\n");
            for (int k = 1; k < lines.length; k++) if (lines[k].length() > 0 && !lines[k].startsWith("number\t")) rows.add(lines[k]);
            validRows = rows.toArray(new String[0]);
        }
        check(valid.name, "the trajectory of the valid run starts on the block of the fixture and has at least three blocks", new Test() {
            public String run() {
                return validRows.length >= 3 && validRows[0].contains("\t1,2,3,4/1,2,3\t") ? null : validRows.length + " rows";
            }
        });
        // the four files in a form two jars can be compared in
        File keep = new File(work, "valid-outputs");
        if (!keep.mkdirs()) throw new IllegalStateException("cannot create " + keep);
        for (String n : new String[]{FULL, PRE, TOP})
            if (valid.isFile(n)) write(new File(keep, n.replace(".txt", ".body.txt")), body(new File(valid.out, n)));
        if (valid.isFile(PRM)) write(new File(keep, PRM), portable(read(new File(valid.out, PRM)).replace(valid.out.getPath(), "OUT")));
        final String oneOfOne = "1 of 1";

        System.out.println("== 2. A directory at the name of each output file ==");
        for (int k = 0; k < NORMAL.length; k++) {
            final String name = NORMAL[k];
            final Run r = run(new Spec("directory-at-" + new String[]{"the-full-ranking", "the-pre-criterion-ranking", "the-parameters", "the-trajectory"}[k]).directoryAt(name, false));
            observe(r);
            String path = new File(r.out, name).getPath();
            failure(r, 3, "none", "output", "could not write " + WHAT[k] + " " + path + ": java.io.IOException: check " + path + IS_DIR, oneOfOne, new File(r.out, REPORT).getPath(), true);
            reported(r, oneOfOne, "output", -1);
            nothingFinal(r);
            check(r.name, "the directory in the way is still there and empty", new Test() {
                public String run() {
                    File d = new File(r.out, name);
                    return d.isDirectory() && d.list().length == 0 ? null : "the directory is gone or not empty";
                }
            });
        }

        System.out.println("== 3. The same with the complete files of an earlier run present ==");
        Spec s3 = new Spec("directory-at-the-trajectory-with-earlier-files").directoryAt(TOP, false);
        for (String n : new String[]{FULL, PRE, PRM}) s3.fileAt(n, "left by an earlier run: " + n + "\n");
        final Run earlier = run(s3);
        observe(earlier);
        failure(earlier, 3, "none", "output", "could not write the trajectory *", oneOfOne, new File(earlier.out, REPORT).getPath(), true);
        check(earlier.name, "the three files of the earlier run are byte-identical afterwards, and no temporary file is left", new Test() {
            public String run() throws Exception {
                for (String n : new String[]{FULL, PRE, PRM})
                    if (!earlier.isFile(n) || !read(new File(earlier.out, n)).equals("left by an earlier run: " + n + "\n")) return n + " changed";
                return earlier.parts().isEmpty() ? null : earlier.parts().toString();
            }
        });

        System.out.println("== 4 and 5. The output directory is made read-only, or removed, during the search ==");
        for (final String mode : new String[]{"outdir-readonly", "outdir-removed"}) {
            final Run r = run(new Spec("output-directory-" + (mode.endsWith("readonly") ? "made-read-only" : "removed") + "-during-the-search").outSub().inject(mode, 5));
            // writable again, so that the files of the tests can be listed and hashed
            if (r.out.isDirectory()) r.out.setWritable(true, true);
            observe(r);
            check(r.name, "the injection fired at the fifth evaluation", new Test() {
                public String run() {
                    return r.stdout.contains("ISSUE54 INJECTION FIRED " + mode + " evaluation 5 ") ? null : "no marker";
                }
            });
            failure(r, 3, "none", "output", "could not write the full ranking " + new File(r.out, FULL).getPath() + ": java.io.IOException: open *", oneOfOne, "unwritable", true);
            noReport(r, "the directory cannot be written");
            check(r.name, "nothing new is in the output directory", new Test() {
                public String run() {
                    return r.files.isEmpty() && r.parts().isEmpty() ? null : r.files + " " + r.parts();
                }
            });
        }

        System.out.println("== 6. A score fails and the name of the report is a directory ==");
        for (final boolean withFile : new boolean[]{false, true}) {
            final Run r = run(new Spec("score-fails-and-the-report-name-is-" + (withFile ? "a-directory-with-a-file" : "an-empty-directory")).inject("score-error", 7).directoryAt(REPORT, withFile));
            observe(r);
            check(r.name, "standard error holds exactly one line, the failure line, with exit=1 and report=unwritable, and the run ends by itself with exit 1", new Test() {
                public String run() {
                    String[] f = fields(r.line());
                    return !r.timedOut && r.exit == 1 && f != null && f[0].equals("1") && "unwritable".equals(f[8]) && oneOfOne.equals(f[7]) ? null : r.ending() + ", " + r.errLines().length + " lines" + (r.errLines().length > 0 ? ": " + r.errLines()[0] : "");
                }
            });
            check(r.name, "the directory at the name of the report is as it was, standard output says once why there is no report, and no output file is written", new Test() {
                public String run() throws Exception {
                    File d = new File(r.out, REPORT);
                    if (!d.isDirectory() || d.list().length != (withFile ? 1 : 0) || (withFile && !read(new File(d, "kept.txt")).equals("kept\n"))) return "the directory changed";
                    int n = 0;
                    for (String s : r.stdout.split("\n")) if (s.startsWith("MAK could not write the failure report ")) n++;
                    for (String name : NORMAL) if (r.isFile(name)) return name + " was written";
                    return n == 1 && r.parts().isEmpty() ? null : n + " lines about the report, temporary files " + r.parts();
                }
            });
        }

        //The report of an earlier failure must not stand in for this one: when the new report
        //cannot be written, here because a directory sits at its temporary name, the older
        //report, a regular file, is deleted.
        final Run older = run(new Spec("score-fails-with-an-older-report-and-the-new-one-cannot-be-written").inject("score-error", 7)
                .fileAt(REPORT, "the report of an earlier failure\n").setup(new Setup() {
                    public void run(File dir, File out) throws Exception {
                        if (!new File(out, tempName(REPORT, "1 of 1", new File(dir, "params.txt").getPath())).mkdir()) throw new IllegalStateException("cannot create the directory");
                    }
                }));
        observe(older);
        check(older.name, "the run ends with exit 1 and one failure line with report=unwritable; the older report is deleted, the directory at the temporary name is untouched, and standard output says once why", new Test() {
            public String run() throws Exception {
                String[] f = fields(older.line());
                File d = new File(older.out, tempName(REPORT, "1 of 1", older.paramPath));
                int n = 0;
                for (String s : older.stdout.split("\n")) if (s.startsWith("MAK could not write the failure report ")) n++;
                if (older.timedOut || older.exit != 1 || f == null) return older.ending() + ", " + older.errLines().length + " lines";
                return "unwritable".equals(f[8]) && !Files.exists(new File(older.out, REPORT).toPath(), LinkOption.NOFOLLOW_LINKS) && d.isDirectory() && d.list().length == 0 && n == 1 ? null
                        : older.line() + "; files " + older.files + "; " + n + " lines about the report";
            }
        });

        System.out.println("== 7. A score fails twice in one directory ==");
        final Run first = run(new Spec("score-fails-first").inject("score-error", 7));
        observe(first);
        final String firstLine = first.line();
        final Run second = run(new Spec("score-fails-again-in-the-same-directory").inject("score-error-semicolon", 9).into(first));
        observe(second);
        check(second.name, "both runs end with exit 1 and one failure line, and the lines differ", new Test() {
            public String run() {
                return !first.timedOut && first.exit == 1 && !second.timedOut && second.exit == 1 && firstLine != null && second.line() != null && !firstLine.equals(second.line()) ? null
                        : first.ending() + " and " + second.ending();
            }
        });
        check(second.name, "the report holds the second failure only: it starts with the line of the second run and does not hold the line of the first", new Test() {
            public String run() throws Exception {
                String report = second.report();
                if (report == null || second.line() == null || firstLine == null) return "no report or no line";
                return report.startsWith(second.line() + "\n") && !report.contains(firstLine) && second.parts().isEmpty() ? null : report.split("\n")[0];
            }
        });

        System.out.println("== 8. Success after a failure ==");
        final Run failedFirst = run(new Spec("score-fails-before-a-success").inject("score-error", 7));
        observe(failedFirst);
        final Run then = run(new Spec("success-after-a-failure").into(failedFirst));
        observe(then);
        check(then.name, "the failed run left a report", new Test() {
            public String run() {
                return failedFirst.has(REPORT) && failedFirst.exit == 1 ? null : failedFirst.ending() + " " + failedFirst.files;
            }
        });
        completed(then);
        sameAsValid(then, valid, "the four files are those of the valid run, and the report of the earlier failure is gone");

        System.out.println("== 9. A clean run, and the name of the report is a directory ==");
        for (final boolean withFile : new boolean[]{false, true}) {
            final Run r = run(new Spec("clean-run-and-the-report-name-is-" + (withFile ? "a-directory-with-a-file" : "an-empty-directory")).directoryAt(REPORT, withFile));
            observe(r);
            String path = new File(r.out, REPORT).getPath();
            failure(r, 3, "none", "output", "the failure report of an earlier run is in the way and is not a regular file, so it is left: " + path + ", the output files of this run are in place", oneOfOne, "unwritable", true);
            check(r.name, "the directory is as it was, and the four output files are in place and are those of the valid run", new Test() {
                public String run() throws Exception {
                    File d = new File(r.out, REPORT);
                    if (!d.isDirectory() || d.list().length != (withFile ? 1 : 0)) return "the directory changed";
                    for (String n : new String[]{FULL, PRE, TOP})
                        if (!r.isFile(n) || !body(new File(r.out, n)).equals(body(new File(valid.out, n)))) return n + " differs";
                    return r.isFile(PRM) && r.parts().isEmpty() ? null : "no parameters file, or temporary files " + r.parts();
                }
            });
        }

        System.out.println("== 10. Two starts, and the second fails ==");
        final Run two = run(new Spec("two-starts").edit(ONE_BLOCK, TWO_BLOCKS));
        observe(two);
        // the evaluations of the first start: those before the second start is announced
        int announced = two.stdout.indexOf("init_block_list != null run mi.run 1");
        int evaluations = 0, firstStart = 0;
        for (String s : two.stdout.split("\n")) if (s.startsWith("ISSUE54 EVALUATION ")) evaluations++;
        if (announced != -1) for (String s : two.stdout.substring(0, announced).split("\n")) if (s.startsWith("ISSUE54 EVALUATION ")) firstStart++;
        final int starts = two.stdout.split("init_block_list != null run mi.run ", -1).length - 1, inFirst = firstStart, inAll = evaluations;
        String startBlock = "none";
        if (two.isFile(TOP)) {
            String[] lines = read(new File(two.out, TOP)).split("\n");
            for (int k = 1; k < lines.length; k++) if (lines[k].startsWith("1\t")) startBlock = lines[k].split("\t")[2];
        }
        System.out.println("OBSERVED two blocks in INIT_BLOCKS, each on a line of its own: " + two.ending() + "; starts " + starts + "; evaluations " + inAll + ", of them in the first start " + inFirst
                + "; the trajectory that is left starts on the block " + startBlock + "; trajectory files written, by the lines that say so: " + (two.stdout.split("writing [^\n]*_toplist.txt", -1).length - 1));
        check(two.name, "two blocks in the parameter file give two starts, one after the other, and the run ends with exit 0", new Test() {
            public String run() {
                return !two.timedOut && two.exit == 0 && starts == 2 && inFirst > 0 && inAll > inFirst ? null : two.ending() + ", " + starts + " starts, " + inFirst + " of " + inAll + " evaluations in the first";
            }
        });
        final Run twoFail = run(new Spec("two-starts-and-the-second-fails").edit(ONE_BLOCK, TWO_BLOCKS).inject("score-error", inFirst + 2));
        observe(twoFail);
        check(twoFail.name, "the injected error fired in the second start", new Test() {
            public String run() {
                int at = twoFail.stdout.indexOf("ISSUE54 INJECTION FIRED score-error"), second = twoFail.stdout.indexOf("init_block_list != null run mi.run 1");
                return at != -1 && second != -1 && at > second ? null : "the marker is at " + at + ", the second start at " + second;
            }
        });
        check(twoFail.name, "the run ends with exit 1 and one failure line with start=2 of 2 and the path of the report, and the report has the row start: 2 of 2 and starts with that line", new Test() {
            public String run() throws Exception {
                String[] f = fields(twoFail.line());
                String report = twoFail.report();
                if (twoFail.timedOut || twoFail.exit != 1 || f == null || report == null) return twoFail.ending() + ", " + twoFail.errLines().length + " lines, report " + (report == null ? "absent" : "present");
                return "2 of 2".equals(f[7]) && new File(twoFail.out, REPORT).getPath().equals(f[8]) && report.startsWith(twoFail.line() + "\n") && report.contains("\nstart: 2 of 2\n") ? null : twoFail.line();
            }
        });
        System.out.println(portable("OBSERVED after the second of two starts failed, the output directory holds " + twoFail.files + " (the two starts share their file names, issue 5)"));

        System.out.println("== 11. An R error with semicolons ==");
        final Run semi = run(new Spec("r-error-with-semicolons").inject("score-error-semicolon", 7));
        observe(semi);
        check(semi.name, "the run ends with exit 1, and its line splits at semicolon and space into exactly nine fields; the R error has a comma where R's text has a semicolon", new Test() {
            public String run() {
                String line = semi.line();
                if (semi.timedOut || semi.exit != 1 || line == null) return semi.ending() + ", " + semi.errLines().length + " lines";
                String[] f = fields(line);
                return line.split("; ", -1).length == 9 && f != null && f[6].contains("issue 54 injected error, with a semicolon, and a second one") && !f[6].contains(";") ? null : line;
            }
        });
        check(semi.name, "the report has R's text unchanged, with its semicolons, in the row R error:", new Test() {
            public String run() throws Exception {
                String report = semi.report();
                if (report == null) return "no report";
                //R's text has more than one line: the row runs up to the next row
                int from = report.indexOf("\nR error: "), to = report.indexOf("\nundefined candidate scores skipped: ");
                if (from == -1 || to < from) return "no row R error:";
                String row = report.substring(from + 1, to);
                return row.contains("issue 54 injected error; with a semicolon; and a second one") ? null : row;
            }
        });

        System.out.println("== 12. An empty trajectory ==");
        final Run empty = run(new Spec("empty-trajectory").edit("RUN_SEQUENCE = sS ", "RUN_SEQUENCE = Q "));
        observe(empty);
        failure(empty, 1, "none", "end of run", "the trajectory is empty", oneOfOne, new File(empty.out, REPORT).getPath(), true);
        reported(empty, oneOfOne, "end of run", 0);
        nothingFinal(empty);

        System.out.println("== 13. The R call of a criterion that cannot be built ==");
        final Run build = new Run();
        build.name = "r-call-cannot-be-built";
        build.dir = new File(work, build.name);
        build.out = build.dir;
        if (!build.dir.mkdirs()) throw new IllegalStateException("cannot create " + build.dir);
        List<String> cmd = new ArrayList<String>(Arrays.asList(new File(System.getProperty("java.home"), "bin/java").getPath()));
        String javaSpec = System.getProperty("java.specification.version");
        if (!javaSpec.startsWith("1.") && Integer.parseInt(javaSpec) >= 24)
            cmd.add("--enable-native-access=ALL-UNNAMED");
        cmd.addAll(Arrays.asList("-Djava.library.path=" + jriDir, "-cp", classes + File.pathSeparator + jar + File.pathSeparator + new File(jriDir, "JRI.jar").getPath(), "Issue54BuildCall"));
        child(build, cmd, new java.util.TreeMap<String, String>(), build.name);
        System.out.println(portable("RUN " + build.name + ": Issue54BuildCall, " + build.ending()));
        observe(build);
        check(build.name, "R was started, and the method did not return", new Test() {
            public String run() {
                return build.stdout.contains("ISSUE54 BUILD CALL R STARTED") && !build.stdout.contains("ISSUE54 BUILD CALL RETURNED") ? null : "the markers are not as expected";
            }
        });
        check(build.name, "the process ends by itself with exit 1 and exactly one line on standard error: the stage is building the R call, the reason says the call could not be built, and the line ends in start=none and report=none", new Test() {
            public String run() {
                String[] f = fields(build.line());
                if (build.timedOut || build.exit != 1 || f == null) return build.ending() + ", " + build.errLines().length + " lines on standard error" + (build.errLines().length > 0 ? ": " + build.errLines()[0] : "");
                return f[0].equals("1") && f[2].equals("building the R call") && f[3].startsWith("the R call of the criterion could not be built: ") && "none".equals(f[7]) && "none".equals(f[8]) ? null : build.line();
            }
        });

        System.out.println("== 14. A series run with a directory at the name of the trajectory ==");
        final Run series = run(new Spec("series-valid").main("DataMining.RunMinerSeries"));
        observe(series);
        String seriesTop = null;
        for (String n : series.files) if (n.endsWith("_toplist.txt")) seriesTop = n;
        final String topName = seriesTop;
        check(series.name, "a series run on the regulon fixture ends with exit 0 and writes a trajectory file", new Test() {
            public String run() {
                return !series.timedOut && series.exit == 0 && topName != null ? null : series.ending() + " " + series.files;
            }
        });
        final Run seriesDir = run(new Spec("series-with-a-directory-at-the-trajectory").main("DataMining.RunMinerSeries").directoryAt(topName == null ? "no-trajectory-name" : topName, false));
        observe(seriesDir);
        check(seriesDir.name, "the series run ends by itself with exit 3 and one failure line with the stage output that names the trajectory", new Test() {
            public String run() {
                String[] f = fields(seriesDir.line());
                if (seriesDir.timedOut || seriesDir.exit != 3 || f == null) return seriesDir.ending() + ", " + seriesDir.errLines().length + " lines on standard error";
                return f[0].equals("3") && f[2].equals("output") && f[3].startsWith("could not write the trajectory ") && f[3].contains(topName) ? null : seriesDir.line();
            }
        });

        System.out.println("== 15. MinerFailure alone ==");
        unit();

        System.out.println("== 16. MinerFast itself, through RunMinerBackFast ==");
        //The command RunMinerFast builds RunMinerBack and so runs Miner (issue 45). These runs
        //start Issue54FastRun, which builds RunMinerBackFast, the one class that runs MinerFast.
        final Run fastValid = run(new Spec("fast-valid").main(FAST));
        observe(fastValid);
        completed(fastValid);
        ranFast(fastValid, false);
        List<String> fastRowList = new ArrayList<String>();
        if (fastValid.isFile(TOP)) {
            String[] lines = read(new File(fastValid.out, TOP)).split("\n");
            for (int k = 1; k < lines.length; k++) if (lines[k].length() > 0 && !lines[k].startsWith("number\t")) fastRowList.add(lines[k]);
        }
        final String[] fastRows = fastRowList.toArray(new String[0]);
        System.out.println("OBSERVED the valid run of MinerFast: a trajectory of " + fastRows.length + " blocks, that of Miner has " + validRows.length + "; the two trajectories are "
                + (Arrays.equals(fastRows, validRows) ? "the same" : "not the same"));
        // its four files in a form two jars can be compared in
        File keepFast = new File(work, "valid-outputs-fast");
        if (!keepFast.mkdirs()) throw new IllegalStateException("cannot create " + keepFast);
        for (String n : new String[]{FULL, PRE, TOP})
            if (fastValid.isFile(n)) write(new File(keepFast, n.replace(".txt", ".body.txt")), body(new File(fastValid.out, n)));
        if (fastValid.isFile(PRM)) write(new File(keepFast, PRM), portable(read(new File(fastValid.out, PRM)).replace(fastValid.out.getPath(), "OUT")));

        // a file that cannot be written
        final Run fastDir = run(new Spec("fast-directory-at-the-trajectory").main(FAST).directoryAt(TOP, false));
        observe(fastDir);
        String fastPath = new File(fastDir.out, TOP).getPath();
        failure(fastDir, 3, "none", "output", "could not write the trajectory " + fastPath + ": java.io.IOException: check " + fastPath + IS_DIR, oneOfOne, new File(fastDir.out, REPORT).getPath(), true);
        reported(fastDir, oneOfOne, "output", -1, fastRows);
        nothingFinal(fastDir);
        ranFast(fastDir, true);

        // the empty trajectory
        final Run fastEmpty = run(new Spec("fast-empty-trajectory").main(FAST).edit("RUN_SEQUENCE = sS ", "RUN_SEQUENCE = Q "));
        observe(fastEmpty);
        failure(fastEmpty, 1, "none", "end of run", "the trajectory is empty", oneOfOne, new File(fastEmpty.out, REPORT).getPath(), true);
        reported(fastEmpty, oneOfOne, "end of run", 0, fastRows);
        nothingFinal(fastEmpty);
        ranFast(fastEmpty, true);

        // a failed score, with a report
        final Run fastScore = run(new Spec("fast-score-fails").main(FAST).inject("score-error", 7));
        observe(fastScore);
        check(fastScore.name, "the run ends by itself with exit 1 and one failure line with start=1 of 1 and the path of the report, the report starts with that line and has the row start: 1 of 1, and no output file is written", new Test() {
            public String run() throws Exception {
                String[] f = fields(fastScore.line());
                String report = fastScore.report();
                if (fastScore.timedOut || fastScore.exit != 1 || f == null || report == null) return fastScore.ending() + ", " + fastScore.errLines().length + " lines, report " + (report == null ? "absent" : "present");
                for (String name : NORMAL) if (fastScore.isFile(name)) return name + " was written";
                return f[0].equals("1") && oneOfOne.equals(f[7]) && new File(fastScore.out, REPORT).getPath().equals(f[8]) && report.startsWith(fastScore.line() + "\n") && report.contains("\nstart: 1 of 1\n")
                        && fastScore.parts().isEmpty() ? null : fastScore.line();
            }
        });
        ranFast(fastScore, true);

        // a failed score, and the name of the report is a directory
        final Run fastScoreDir = run(new Spec("fast-score-fails-and-the-report-name-is-a-directory").main(FAST).inject("score-error", 7).directoryAt(REPORT, true));
        observe(fastScoreDir);
        check(fastScoreDir.name, "the run ends with exit 1 and one failure line with start=1 of 1 and report=unwritable, and the directory is as it was", new Test() {
            public String run() {
                String[] f = fields(fastScoreDir.line());
                File d = new File(fastScoreDir.out, REPORT);
                return !fastScoreDir.timedOut && fastScoreDir.exit == 1 && f != null && "1 of 1".equals(f[7]) && "unwritable".equals(f[8]) && d.isDirectory() && d.list().length == 1 ? null
                        : fastScoreDir.ending() + ", " + fastScoreDir.errLines().length + " lines" + (fastScoreDir.errLines().length > 0 ? ": " + fastScoreDir.errLines()[0] : "");
            }
        });
        noReport(fastScoreDir, "a directory is at its name");
        ranFast(fastScoreDir, false);

        // an earlier report is deleted after a clean run
        final Run fastThen = run(new Spec("fast-success-after-a-failure").main(FAST).into(fastScore));
        observe(fastThen);
        check(fastThen.name, "the failed run left a report", new Test() {
            public String run() {
                return fastScore.has(REPORT) && fastScore.exit == 1 ? null : fastScore.ending() + " " + fastScore.files;
            }
        });
        completed(fastThen);
        sameAsValid(fastThen, fastValid, "the four files are those of the valid run of MinerFast, and the report of the earlier failure is gone");
        ranFast(fastThen, false);

        // two starts, with the start number in the line
        final Run fastTwo = run(new Spec("fast-two-starts").main(FAST).edit(ONE_BLOCK, TWO_BLOCKS));
        observe(fastTwo);
        int fastAnnounced = fastTwo.stdout.indexOf("init_block_list != null run mi.run 1");
        int fastEvaluations = 0, fastFirstStart = 0;
        for (String s : fastTwo.stdout.split("\n")) if (s.startsWith("ISSUE54 EVALUATION ")) fastEvaluations++;
        if (fastAnnounced != -1) for (String s : fastTwo.stdout.substring(0, fastAnnounced).split("\n")) if (s.startsWith("ISSUE54 EVALUATION ")) fastFirstStart++;
        final int fastStarts = fastTwo.stdout.split("init_block_list != null run mi.run ", -1).length - 1, fastInFirst = fastFirstStart, fastInAll = fastEvaluations;
        System.out.println("OBSERVED MinerFast with two blocks in INIT_BLOCKS, each on a line of its own: " + fastTwo.ending() + "; starts " + fastStarts + "; evaluations " + fastInAll + ", of them in the first start " + fastInFirst);
        check(fastTwo.name, "two blocks in the parameter file give two starts of MinerFast, one after the other, and the run ends with exit 0", new Test() {
            public String run() {
                return !fastTwo.timedOut && fastTwo.exit == 0 && fastStarts == 2 && fastInFirst > 0 && fastInAll > fastInFirst ? null : fastTwo.ending() + ", " + fastStarts + " starts, " + fastInFirst + " of " + fastInAll + " evaluations in the first";
            }
        });
        ranFast(fastTwo, false);
        final Run fastTwoFail = run(new Spec("fast-two-starts-and-the-second-fails").main(FAST).edit(ONE_BLOCK, TWO_BLOCKS).inject("score-error", fastInFirst + 2));
        observe(fastTwoFail);
        check(fastTwoFail.name, "the injected error fired in the second start", new Test() {
            public String run() {
                int at = fastTwoFail.stdout.indexOf("ISSUE54 INJECTION FIRED score-error"), second = fastTwoFail.stdout.indexOf("init_block_list != null run mi.run 1");
                return at != -1 && second != -1 && at > second ? null : "the marker is at " + at + ", the second start at " + second;
            }
        });
        check(fastTwoFail.name, "the run ends with exit 1 and one failure line with start=2 of 2 and the path of the report, and the report has the row start: 2 of 2 and starts with that line", new Test() {
            public String run() throws Exception {
                String[] f = fields(fastTwoFail.line());
                String report = fastTwoFail.report();
                if (fastTwoFail.timedOut || fastTwoFail.exit != 1 || f == null || report == null) return fastTwoFail.ending() + ", " + fastTwoFail.errLines().length + " lines, report " + (report == null ? "absent" : "present");
                return "2 of 2".equals(f[7]) && new File(fastTwoFail.out, REPORT).getPath().equals(f[8]) && report.startsWith(fastTwoFail.line() + "\n") && report.contains("\nstart: 2 of 2\n") ? null : fastTwoFail.line();
            }
        });
        ranFast(fastTwoFail, true);

        System.out.println("== 17. The names of the temporary files ==");
        for (final String cls : new String[]{"DataMining.Miner", "DataMining.MinerFast"}) {
            final String label = "temporary-names-" + cls.substring(cls.lastIndexOf('.') + 1);
            check(label, "for the four output files and the report the name is 32 hexadecimal digits and .part, in the directory of the file, and the one the rule gives; all five differ", new Test() {
                public String run() throws Exception {
                    List<String> seen = new ArrayList<String>();
                    for (String n : new String[]{FULL, PRE, PRM, TOP, REPORT}) {
                        String got = tempAsked(cls, "/some/directory/" + n, "1 of 1", "/a/params.txt");
                        if (got.startsWith("this jar")) return got;
                        File f = new File(got);
                        if (!f.getName().matches("[0-9a-f]{32}\\.part") || !"/some/directory".equals(f.getParent()) || !f.getName().equals(tempName(n, "1 of 1", "/a/params.txt")) || seen.contains(got)) return got;
                        String upper = f.getName().toUpperCase();
                        if (upper.contains("TOPLIST") || upper.contains("TOP100")) return got;
                        seen.add(got);
                    }
                    return null;
                }
            });
            check(label, "the name differs between the first and the second of two starts and between two parameter files, and is the same on a second call", new Test() {
                public String run() throws Exception {
                    String a = tempAsked(cls, "/d/" + TOP, "1 of 2", "/a/params.txt"), again = tempAsked(cls, "/d/" + TOP, "1 of 2", "/a/params.txt");
                    String otherStart = tempAsked(cls, "/d/" + TOP, "2 of 2", "/a/params.txt"), otherParam = tempAsked(cls, "/d/" + TOP, "1 of 2", "/b/params.txt");
                    if (a.startsWith("this jar")) return a;
                    return a.equals(again) && !a.equals(otherStart) && !a.equals(otherParam) && !otherStart.equals(otherParam) ? null : a + " " + again + " " + otherStart + " " + otherParam;
                }
            });
        }

        System.out.println("== 18. A directory at the temporary name of an output file ==");
        // the parameter path of a run is known only when the run exists, so the directory is made by a set-up step that knows it
        final Run tempDir = run(new Spec("directory-at-the-temporary-name-of-the-trajectory").setup(new Setup() {
            public void run(File dir, File out) throws Exception {
                if (!new File(out, tempName(TOP, "1 of 1", new File(dir, "params.txt").getPath())).mkdir()) throw new IllegalStateException("cannot create the directory");
            }
        }));
        observe(tempDir);
        final String tempOfTop = tempName(TOP, "1 of 1", tempDir.paramPath);
        failure(tempDir, 3, "none", "output", "could not write the trajectory " + new File(tempDir.out, TOP).getPath() + ": java.io.IOException: open " + new File(tempDir.out, tempOfTop).getPath()
                + ": a directory is in the way of the temporary file", oneOfOne, new File(tempDir.out, REPORT).getPath(), true);
        check(tempDir.name, "no file of this run is under a final name, the directory at the temporary name is untouched, and the temporary files of the other three are removed", new Test() {
            public String run() {
                for (String n : NORMAL) if (tempDir.isFile(n)) return n + " is there";
                File d = new File(tempDir.out, tempOfTop);
                return d.isDirectory() && d.list().length == 0 && tempDir.parts().isEmpty() ? null : "the directory changed, or temporary files " + tempDir.parts();
            }
        });

        System.out.println("== 19. A leftover temporary file at each temporary name ==");
        final Run leftovers = run(new Spec("leftover-temporary-files-of-a-killed-run").setup(new Setup() {
            public void run(File dir, File out) throws Exception {
                for (String n : NORMAL) write(new File(out, tempName(n, "1 of 1", new File(dir, "params.txt").getPath())), "half a file, left by a run that was killed\n");
            }
        }));
        observe(leftovers);
        completed(leftovers);
        sameAsValid(leftovers, valid, "the four files are those of the valid run: what a killed run left at the temporary names is replaced, and no temporary file stays");

        System.out.println("== 20. A symbolic link at the name of the report ==");
        //The writer replaces a link at a final name. The miners test the name of the report
        //first, without following a link, so that a link there is left like a directory.
        for (final boolean fast : new boolean[]{false, true})
            for (final boolean dangling : new boolean[]{false, true})
                for (final boolean fails : new boolean[]{false, true}) {
                    final String target = dangling ? "no-such-file.txt" : "linked-file.txt", content = dangling ? null : "the file the link points to\n";
                    Spec spec = new Spec((fast ? "fast-" : "") + (fails ? "score-fails" : "clean-run") + "-and-the-report-name-is-a-" + (dangling ? "dangling-link" : "link-to-a-file")).linkAt(REPORT, target, content);
                    if (fast) spec.main(FAST);
                    if (fails) spec.inject("score-error", 7);
                    final Run r = run(spec);
                    observe(r);
                    final Run sameMiner = fast ? fastValid : valid;
                    if (fails)
                        check(r.name, "standard error holds exactly one line, the failure line, with exit=1 and report=unwritable, and the run ends by itself with exit 1", new Test() {
                            public String run() {
                                String[] f = fields(r.line());
                                return !r.timedOut && r.exit == 1 && f != null && f[0].equals("1") && "unwritable".equals(f[8]) && oneOfOne.equals(f[7]) ? null
                                        : r.ending() + ", " + r.errLines().length + " lines" + (r.errLines().length > 0 ? ": " + r.errLines()[0] : "");
                            }
                        });
                    else
                        failure(r, 3, "none", "output", "the failure report of an earlier run is in the way and is not a regular file, so it is left: " + new File(r.out, REPORT).getPath() + ", the output files of this run are in place", oneOfOne, "unwritable", true);
                    check(r.name, "the link is as it was and " + (dangling ? "still points to nothing" : "the file it points to holds what it held") + ", standard output says once why there is no report, and no temporary file is left", new Test() {
                        public String run() throws Exception {
                            String link = linkAsItWas(r, target, content);
                            if (link != null) return link;
                            int n = 0;
                            for (String s : r.stdout.split("\n")) if (s.startsWith("MAK could not write the failure report ") && s.contains("it is a symbolic link")) n++;
                            return n == 1 && r.parts().isEmpty() ? null : n + " lines about the report, temporary files " + r.parts();
                        }
                    });
                    if (fails)
                        check(r.name, "no output file is written", new Test() {
                            public String run() {
                                for (String name : NORMAL) if (r.isFile(name)) return name + " was written";
                                return null;
                            }
                        });
                    else
                        sameAsValid(r, sameMiner, "the four output files are in place and are those of the valid run of the same miner");
                    if (fast) ranFast(r, false);
                }

        System.out.println("== 21. The command RunMinerFast runs Miner (issue 45) ==");
        final Run commandFast = run(new Spec("command-RunMinerFast-runs-Miner").main("DataMining.RunMinerFast"));
        observe(commandFast);
        completed(commandFast);
        sameAsValid(commandFast, valid, "the four files of the command RunMinerFast are those of the valid run of RunMiner, the files of Miner");
        // The trajectory of MinerFast is no longer another one: it differed by the raw mean that MinerFast
        // scored although USE_MEAN is false (issue 171). The trace of a failed score names the class.
        final Run commandFails = run(new Spec("command-RunMinerFast-score-fails").main("DataMining.RunMinerFast").inject("score-error", 7));
        observe(commandFails);
        check(commandFails.name, "the trace of a failed score has frames of Miner and none of MinerFast, so the command says nothing about MinerFast", new Test() {
            public String run() throws Exception {
                String text = commandFails.report();
                if (text == null) return "no report";
                return text.contains("\tat DataMining.Miner.") && !text.contains("\tat DataMining.MinerFast.") ? null : "the trace has no frame of Miner, or one of MinerFast";
            }
        });

        System.out.println("== every run ==");
        check("all-runs", "every run ended by itself, inside the time allowed", new Test() {
            public String run() {
                List<String> stopped = new ArrayList<String>();
                for (Run one : RUNS) if (one.timedOut) stopped.add(one.name);
                return stopped.isEmpty() ? null : stopped.toString();
            }
        });
        check("all-runs", "no run left a temporary file, whatever its end", new Test() {
            public String run() {
                List<String> found = new ArrayList<String>();
                for (Run one : RUNS) for (String f : one.parts()) found.add(one.name + "/" + f);
                return found.isEmpty() ? null : found.toString();
            }
        });
        check("all-runs", "no run with exit 0 printed a failure line, and every run with another exit printed exactly one, with that exit in it", new Test() {
            public String run() {
                List<String> wrong = new ArrayList<String>();
                for (Run one : RUNS) {
                    if (one.timedOut) continue;
                    String[] f = fields(one.line());
                    if (one.exit == 0 ? one.stderr.contains("MAK FAILED") : f == null || !f[0].equals("" + one.exit)) wrong.add(one.name);
                }
                return wrong.isEmpty() ? null : wrong.toString();
            }
        });
    }

    /* A MinerFailure of the jar under test, made through reflection: the shipped jar has no such class. */
    static Object failureOf(int code, String stage, String reason, String call, String block, String rerror) throws Exception {
        Class<?> c;
        try {
            c = Class.forName("DataMining.MinerFailure");
        } catch (ClassNotFoundException e) {
            throw new IllegalStateException("this jar has no MinerFailure");
        }
        return c.getConstructor(int.class, String.class, String.class, String.class, String.class, String.class, Throwable.class)
                .newInstance(code, stage, reason, call, block, rerror, null);
    }

    static String lineOf(Object failure) throws Exception {
        return (String) failure.getClass().getMethod("line").invoke(failure);
    }

    /* Calls a method of a failure that an older jar may not have; null when it has none. */
    static Method later(Object failure, String method, Class<?>... types) {
        try {
            return failure.getClass().getMethod(method, types);
        } catch (NoSuchMethodException e) {
            return null;
        }
    }

    /* MinerFailure alone, asked through reflection for what an older jar does not have. */
    static void unit() {
        final String name = "miner-failure";
        check(name, "the line of a failure with no start and no report ends in start=none and report=none, and has nine fields", new Test() {
            public String run() throws Exception {
                String line = lineOf(failureOf(1, "a stage", "a reason", "a call", "1,2/3", "an R error"));
                return line.equals("MAK FAILED exit=1; sequence=none; stage=a stage; reason=a reason; call=a call; block=1,2/3; R error=an R error; start=none; report=none") ? null : line;
            }
        });
        check(name, "a start and a report are in the line; the start is set once, the report can be set again", new Test() {
            public String run() throws Exception {
                Object f = failureOf(3, "output", "a reason", null, null, null);
                Method setStart = later(f, "setStart", String.class), setReport = later(f, "setReport", String.class);
                if (setStart == null || setReport == null) return "this jar has no MinerFailure.setStart or setReport";
                setStart.invoke(f, "2 of 3");
                setStart.invoke(f, "3 of 3");
                setReport.invoke(f, "/a/report.txt");
                String one = lineOf(f);
                setReport.invoke(f, "unwritable");
                String two = lineOf(f);
                return one.equals("MAK FAILED exit=3; sequence=none; stage=output; reason=a reason; call=none; block=none; R error=none; start=2 of 3; report=/a/report.txt")
                        && two.endsWith("; start=2 of 3; report=unwritable") ? null : one + " | " + two;
            }
        });
        check(name, "a semicolon in the stage, the reason, the call, the R error, the start and the report reads as a comma, so the line splits into exactly nine fields", new Test() {
            public String run() throws Exception {
                Object f = failureOf(1, "st;age", "rea;son", "ca;ll", null, "R;error");
                Method setStart = later(f, "setStart", String.class), setReport = later(f, "setReport", String.class);
                if (setStart == null || setReport == null) return "this jar has no MinerFailure.setStart or setReport";
                setStart.invoke(f, "1;of 1");
                setReport.invoke(f, "/a;b/report.txt");
                String line = lineOf(f);
                return line.equals("MAK FAILED exit=1; sequence=none; stage=st,age; reason=rea,son; call=ca,ll; block=none; R error=R,error; start=1,of 1; report=/a,b/report.txt")
                        && line.split("; ", -1).length == 9 ? null : line;
            }
        });
        check(name, "the line that is used when a failure cannot be described has the nine fields, every one none", new Test() {
            public String run() throws Exception {
                Object f = failureOf(1, "a stage", "a reason", null, null, null);
                Method m = f.getClass().getDeclaredMethod("minimalLine", int.class);
                m.setAccessible(true);
                String line = (String) m.invoke(null, 2);
                return line.equals("MAK FAILED exit=2; sequence=none; stage=none; reason=none; call=none; block=none; R error=none; start=none; report=none") ? null : line;
            }
        });
        check(name, "a failure for an output that cannot be written has exit code 3, the given stage, and no block and no call", new Test() {
            public String run() throws Exception {
                Object any = failureOf(1, "a stage", "a reason", null, null, null);
                Method m;
                try {
                    m = any.getClass().getMethod("output", String.class, String.class, Throwable.class);
                } catch (NoSuchMethodException e) {
                    return "this jar has no MinerFailure.output(stage, reason, cause)";
                }
                Object f = m.invoke(null, "output", "could not write a file", null);
                String line = lineOf(f);
                return line.startsWith("MAK FAILED exit=3; sequence=none; stage=output; reason=could not write a file; call=none; block=none; R error=none;") ? null : line;
            }
        });
    }
}
