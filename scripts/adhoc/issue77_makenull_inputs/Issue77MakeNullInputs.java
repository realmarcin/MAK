/*
 * Date: 2026-12-28
 * Issue: realmarcin/MAK #77 (a bad input or a file that cannot be written ends a MakeNull run
 *        with a failing status), with #107 (unknown criterion label), #108 (fewer than two
 *        samples for a cell), #109 (the abs setting), point 1 of #101 (a size range narrower
 *        than 3), the MakeNull half of #85 (a criterion without its input), and the decisions
 *        on #113 (samples and share of dropped draws in the report) and #114 (criteria with
 *        nonull in their label are passed by and named in the report).
 * Purpose: Child-process tests of DataMining.MakeNull with real JRI on the synthetic fixture,
 *          for what a run does with a bad input and with a file it cannot write. Every run is
 *          started and recorded by the harness of the issue 41 and 65 tests
 *          (../issue41_65_makenull/Issue4165MakeNullRuns.java), which this class extends for
 *          its helpers; the R methods file and the launcher are those tests' too.
 *          Three groups:
 *          A. inputs that are refused at start-up: exit 2, one failure line that names the
 *             option or the file, and nothing written, not even a directory;
 *          B. files that cannot be written, because a directory sits at their name: exit 3,
 *             one failure line that names the file, the report with the outcome failed, the
 *             complete files of earlier steps kept, and no temporary file left;
 *          C. the new fields of the report;
 *          D. the temporary files: MakeNull gives each a name that InterPolateNulls does not
 *             take (InterPolateNulls is run on a directory with such leftovers and without;
 *             until issue 118 it took every file of the tables directory whose name holds a
 *             table label, and since then only names that end in .txt), and what
 *             util.StrictFile does step by step, asked through reflection because the older
 *             jars have no such class.
 *          The same checks run against any MAK jar; an older jar is expected to fail many.
 *          For each run an OBSERVED line says what the jar under test did, with the work
 *          directory written as WORK so that the lines of two jars can be compared.
 * Inputs:  the system properties of Issue4165MakeNullRuns (mn.jar, mn.jriDir, mn.work,
 *          mn.fixtures, mn.testDir, mn.fixture11, mn.minerR, mn.rscript, mn.classes).
 * Outputs: one directory per run under mn.work, and on standard output one RUN line per run,
 *          one PASS or FAIL line per check, OBSERVED lines, and a summary line. Exit status 0
 *          if every check passed, 1 if a check failed, 2 if the tests could not run to the end.
 * Usage:   run by issue77_run_tests.sh.
 */

import java.io.File;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.concurrent.TimeUnit;

public class Issue77MakeNullInputs extends Issue4165MakeNullRuns {

    /*the fixture: 14 genes and 12 experiments*/
    static final int GENES = 14, EXPS = 12;
    static final String NO_CELL = ", genes none, experiments none, sample none, redraws in the cell none";

    public static void main(String[] args) {
        try {
            if (!WORK.mkdirs() && !WORK.isDirectory())
                throw new IllegalStateException("cannot create " + WORK);
            tests();
            OUT.println("ISSUE77 MAKENULL INPUTS SUMMARY pass=" + pass + " fail=" + fail);
            System.exit(fail == 0 ? 0 : 1);
        } catch (Throwable e) {
            OUT.println("ISSUE77 MAKENULL INPUTS ERROR " + e);
            e.printStackTrace(OUT);
            System.exit(2);
        }
    }

    /*the directory of a run, which a reason can name before the run is made*/
    static String dirOf(String name) {
        return new File(WORK, name).getPath();
    }

    /*What the jar under test did in a run, in one line that does not depend on where the
    tests were run.*/
    static void observe(Run r) throws Exception {
        String line = r.failureLines().isEmpty() ? "none" : r.failureLines().get(0);
        String first = r.wrote() != null ? read(r.wrote()).split("\n")[0].replace('\t', ' ') : "no report";
        //why a run was stopped (its time or the size of its output) depends on the load of the machine
        String s = "OBSERVED " + r.name + ": " + (r.endedByItself ? ending(r) : "stopped by the test") + "; evaluations " + r.calls.size() + "; added to its directory " + r.added() +
                "; first line of its report: " + first + "; failure lines " + r.failureLines().size() + "; the first: " + line;
        OUT.println(portable(s));
    }

    static Run refusedRun(Spec spec, String reason, String engine) throws Exception {
        Run r = run(spec);
        observe(r);
        refused(r, reason, engine);
        return r;
    }

    /*A clean run: exit 0, no failure line, the report with the outcome ok.*/
    static void clean(Run r, String passedBy) {
        endsWith(r, 0);
        noFailureLine(r);
        reportIs(r, "ok", new String[0], passedBy);
    }

    /*The result files of a run are those of another, name for name with one part of the name
    replaced, and byte for byte.*/
    static void sameFilesAs(final Run r, final Run other, final String from, final String to, final String what) {
        check(r, what, new Test() {
            public String run() throws Exception {
                List<String> here = r.filesBesideReport(), there = new ArrayList<String>();
                for (String f : other.filesBesideReport()) there.add(f.replace(from, to));
                Collections.sort(there);
                if (!here.equals(there)) return here + " against " + there;
                for (String f : other.filesBesideReport())
                    if (!read(new File(r.dir, f.replace(from, to))).equals(read(new File(other.dir, f)))) return f + " differs";
                return null;
            }
        });
    }

    /*A run that could not write a file it owes, because a directory sits at its name: exit 3
    after the given number of evaluations, one failure line that names the file, the report
    with the outcome failed, the given files left and each equal to that of the clean run,
    the directory still in the way, and no temporary file.*/
    static void writeFailed(final Run r, int evaluations, String stage, String reason, final String inTheWay, final String[] files, final Run clean) throws Exception {
        observe(r);
        failed(3, r, evaluations, stage, reason, null, null, null, null);
        reportIs(r, "failed", new String[0]);
        check(r, "the files of the steps that were complete stay and equal those of the clean run, and nothing else is written: " + Arrays.asList(files), new Test() {
            public String run() throws Exception {
                List<String> here = r.filesBesideReport(), expected = new ArrayList<String>(Arrays.asList(files));
                Collections.sort(expected);
                if (!here.equals(expected)) return here.toString();
                for (String f : files)
                    if (!read(new File(r.dir, f)).equals(read(new File(clean.dir, f)))) return f + " differs from the clean run's";
                Map<String, String> now = inputs();
                return now.equals(INPUTS) ? null : "an input file changed";
            }
        });
        check(r, "the directory in the way is still there and empty, and no temporary file stays", new Test() {
            public String run() {
                File d = new File(r.dir, inTheWay);
                if (!d.isDirectory() || d.list().length != 0) return "the directory is gone or not empty";
                return r.parts().isEmpty() ? null : r.parts().toString();
            }
        });
    }

    /*The temporary file MakeNull gives a file it writes, by its documented rule, worked out
    here apart from MakeNull: in the same directory, 32 hexadecimal digits of the SHA-256
    digest of the final file name, a slash, the seed, a slash and the abs setting, and .part.
    path is a path under a run directory.*/
    static String tempOf(String path, long seed, String abs) throws Exception {
        int slash = path.lastIndexOf('/');
        return path.substring(0, slash + 1) + sha(path.substring(slash + 1) + "/" + seed + "/" + abs, 32) + ".part";
    }

    /*the same for the seed and the abs setting of the standard run*/
    static String tempOf(String path) throws Exception {
        return tempOf(path, SEED, "000");
    }

    /*Asks MakeNull of the jar under test for the temporary file of a path.*/
    static String tempAsked(String path, long seed, String abs) throws Exception {
        Method m;
        try {
            m = Class.forName("DataMining.MakeNull").getDeclaredMethod("tempPath", String.class, long.class, String.class);
        } catch (NoSuchMethodException e) {
            return "this jar has no MakeNull.tempPath(path, seed, abs)";
        }
        m.setAccessible(true);
        return (String) m.invoke(null, path, seed, abs);
    }

    /*A call of util.StrictFile that must come back at once: one that waits, as an open of a
    named pipe does, is given up after ten seconds.*/
    static String strictCallInTime(final String name, final Class[] types, final Object... args) throws Exception {
        final String[] got = {"it did not come back within 10 seconds"};
        Thread t = new Thread() {
            public void run() {
                try {
                    got[0] = strictCall(name, types, args);
                } catch (Throwable e) {
                    got[0] = "the call could not be made: " + e;
                }
            }
        };
        t.setDaemon(true);
        t.start();
        t.join(10000);
        return got[0];
    }

    /*Runs InterPolateNulls of the jar under test on a directory of tables. Returns its exit
    status and the lines that say, for each table label, how many files it took.*/
    static String interpolate(File tables, File out) throws Exception {
        if (!out.mkdirs()) throw new IllegalStateException("cannot create " + out);
        File log = new File(out, "stdout.log");
        Process p = new ProcessBuilder(System.getProperty("java.home") + "/bin/java", "-cp", JAR + File.pathSeparator + JRI_DIR + "/JRI.jar",
                "DataMining.InterPolateNulls", tables.getPath(), out.getPath() + "/raw_").redirectErrorStream(true).redirectOutput(log).start();
        if (!p.waitFor(WAIT_SECONDS, TimeUnit.SECONDS)) {
            p.destroyForcibly();
            throw new IllegalStateException("InterPolateNulls did not end");
        }
        StringBuilder counts = new StringBuilder("exit " + p.exitValue());
        for (String line : Files.readAllLines(log.toPath(), StandardCharsets.ISO_8859_1))
            if (line.startsWith("doDir label af ")) {
                String[] f = line.split("\t");
                //the label and the two counts; the fields after them do not depend on the files
                if (!f[2].endsWith(" 0") || !f[3].endsWith(" 0")) counts.append("\n").append(f[0]).append(" ").append(f[2]).append(" ").append(f[3]);
            }
        return counts.toString();
    }

    /*the files InterPolateNulls wrote, name and content*/
    static String written(File out) throws Exception {
        List<String> names = new ArrayList<String>();
        for (File f : out.listFiles()) if (!f.getName().equals("stdout.log")) names.add(f.getName());
        Collections.sort(names);
        StringBuilder sb = new StringBuilder();
        for (String n : names) sb.append(n).append("\n").append(read(new File(out, n))).append("\n");
        return sb.toString();
    }

    static Method strict(String name, Class... types) throws Exception {
        try {
            return Class.forName("util.StrictFile").getMethod(name, types);
        } catch (ClassNotFoundException e) {
            return null;
        }
    }

    /*Calls a method of util.StrictFile. Returns what it returned as text, or the message of
    the IOException it threw after the word "threw".*/
    static String strictCall(String name, Class[] types, Object... args) throws Exception {
        Method m = strict(name, types);
        if (m == null) return "this jar has no util.StrictFile";
        try {
            return "" + m.invoke(null, args);
        } catch (InvocationTargetException e) {
            if (e.getCause() instanceof java.io.IOException) return "threw " + e.getCause().getMessage();
            throw e;
        }
    }

    static Spec tf(String name) {
        return new Spec(name, "MAXTF").arg("-inTF", FIXTURE11 + "/tf_map.txt").arg("-genes", FIXTURES + "/expr_main_geneids.txt");
    }

    /*runs Rscript with one expression*/
    static void rscript(String code) throws Exception {
        Process p = new ProcessBuilder(RSCRIPT, "--vanilla", "-e", code).redirectErrorStream(true).redirectOutput(ProcessBuilder.Redirect.DISCARD).start();
        if (!p.waitFor(60, TimeUnit.SECONDS) || p.exitValue() != 0) throw new IllegalStateException("Rscript failed: " + code);
    }

    static Setup text(final String path, final String content) {
        return new Setup() {
            public void run(File dir) throws Exception {
                Files.write(new File(dir, path).toPath(), content.getBytes(StandardCharsets.UTF_8));
            }
        };
    }

    /*the first n lines of a file, written under the run directory*/
    static Setup head(final String from, final int n, final String path) {
        return new Setup() {
            public void run(File dir) throws Exception {
                List<String> lines = Files.readAllLines(new File(from).toPath(), StandardCharsets.UTF_8);
                StringBuilder sb = new StringBuilder();
                for (int a = 0; a < n; a++) sb.append(lines.get(a)).append("\n");
                Files.write(new File(dir, path).toPath(), sb.toString().getBytes(StandardCharsets.UTF_8));
            }
        };
    }

    static void tests() throws Exception {
        INPUTS = inputs();

        OUT.println("== the clean runs the others are compared with ==");
        final Run cleanU = run(new Spec("clean-unchunked", "MSER"));
        observe(cleanU);
        clean(cleanU, "none");
        evaluations(cleanU, SAMPLES);
        final Run cleanC = run(new Spec("clean-chunked", "MSER").chunked());
        observe(cleanC);
        clean(cleanC, "none");
        final Run cleanTwo = run(new Spec("clean-unchunked-two-criteria", "MSER_FEMR"));
        observe(cleanTwo);
        clean(cleanTwo, "none");
        final Run cleanFeat = run(new Spec("clean-unchunked-feat", "feat").arg("-infeat", FIXTURE11 + "/feat_main.txt"));
        observe(cleanFeat);
        clean(cleanFeat, "none");
        check(cleanU, "a clean unchunked run of one criterion leaves six result files, and a clean run of two leaves twelve", new Test() {
            public String run() {
                return cleanU.filesBesideReport().size() == 6 && cleanTwo.filesBesideReport().size() == 12 ? null
                        : cleanU.filesBesideReport().size() + " and " + cleanTwo.filesBesideReport().size();
            }
        });

        // ------------------------------------------------------------ A. refused at start-up
        OUT.println("== A. the arguments ==");
        refusedRun(new Spec("usage-two-arguments", "MSER").raw("-source", TEST_DIR + "/fixture/inject_makenull.R"),
                "MakeNull takes 22 to 36 arguments and was given 2", "absent");
        Spec dangling = new Spec("last-option-without-a-value", "MSER");
        dangling.args.add("-debug");
        //the reason has a semicolon in the source; since issue 54 the line shows a comma for it
        refusedRun(dangling, "the arguments cannot be read, the last option may have no value: *", "absent");
        refusedRun(new Spec("no-source", "MSER").replace("-source", null).arg("-debug", "n"), "-source is missing: the R methods file", "absent");
        refusedRun(new Spec("no-intxt", "MSER").replace("-intxt", null).arg("-debug", "n"), "-intxt is missing: the expression matrix as text", "absent");
        refusedRun(new Spec("no-inR", "MSER").replace("-inR", null).arg("-debug", "n"), "-inR is missing: the expression matrix as an R data file", "absent");
        refusedRun(new Spec("no-out", "MSER").replace("-out", null).arg("-debug", "n"), "-out is missing: the output directory and prefix", "absent");
        refusedRun(new Spec("no-crits", "MSER").replace("-crits", null).arg("-debug", "n"), "-crits is missing: there is no criterion to build a null table for", "absent");
        refusedRun(new Spec("gmin-is-not-a-number", "MSER").replace("-gmin", "three"), "-gmin three: it takes a whole number", "absent");
        refusedRun(new Spec("nsamp-is-not-a-number", "MSER").replace("-nsamp", "4.5"), "-nsamp 4.5: it takes a whole number", "absent");
        refusedRun(new Spec("seed-is-not-a-number", "MSER").replace("-seed", "x1"), "-seed x1: it takes a whole number", "absent");

        OUT.println("== A. the samples for a cell (issue 108) ==");
        //0 and 1 are refused on both paths in the issue 41 and 65 tests; 2 is the least that is taken
        final Run twoSamples = run(new Spec("two-samples-are-taken", "MSER").samples(2));
        observe(twoSamples);
        clean(twoSamples, "none");
        evaluations(twoSamples, CELLS * 2);
        for (boolean chunked : new boolean[]{false, true}) {
            Spec s = new Spec("minus-one-samples-" + (chunked ? "chunked" : "unchunked"), "MSER").samples(-1);
            if (chunked) s.chunked();
            refusedRun(s, "-nsamp -1: a cell needs at least 2 samples", "absent");
        }

        OUT.println("== A. the abs setting (issue 109) ==");
        String zeros = repeat("0,", 209) + "0";
        for (String[] bad : new String[][]{{"two-values", "0,1"}, {"four-values", "0,0,0,0"}, {"a-value-of-2", "2,0,0"}, {"a-value-of-10", "0,1,10"},
                {"one-value", "1"}, {"a-word", "maybe"}, {"an-empty-value", "0,,1"}, {"210-values", zeros}})
            refusedRun(new Spec("abs-" + bad[0], "MSER").arg("-abs", bad[1]),
                    "-abs " + bad[1] + ": it takes T, F or three values of 0 or 1 separated by commas, such as 0,1,0", "absent");
        for (String[] good : new String[][]{{"three-values", "0,1,0", "010"}, {"F", "F", "000"}, {"yes", "yes", "111"}}) {
            Spec s = new Spec("abs-" + good[0] + "-is-taken", "MSER").arg("-abs", good[1]);
            s.abs = good[2];
            final Run r = run(s);
            observe(r);
            clean(r, "none");
            final String part = "_abs" + good[2] + "_";
            check(r, "the tables, the ranking file and the report carry abs" + good[2] + " in their names, and the run leaves its six result files", new Test() {
                public String run() {
                    int n = 0;
                    for (String f : r.files()) if (f.contains(part)) n++;
                    return n == 6 && r.filesBesideReport().size() == 6 ? null : r.files().toString();
                }
            });
        }

        OUT.println("== A. the criterion labels (issue 107) ==");
        refusedRun(new Spec("unknown-label", "BOGUS"), "-crits BOGUS: the criterion label BOGUS is not known", "absent");
        refusedRun(new Spec("unknown-label-after-a-known-one", "MSER_BOGUS"), "-crits MSER_BOGUS: the criterion label BOGUS is not known", "absent");
        refusedRun(new Spec("unknown-label-chunked", "MSER_BOGUS").chunked(), "-crits MSER_BOGUS: the criterion label BOGUS is not known", "absent");
        refusedRun(new Spec("empty-label", "MSER__FEMR"), "-crits MSER__FEMR: an empty criterion label", "absent");

        OUT.println("== A. the size ranges (issue 101, point 1) ==");
        //on a jar without the check these runs never leave the set-up and are stopped by the test
        refusedRun(new Spec("gene-range-of-two", "MSER").genes(3, 5), "-gmin 3 -gmax 5: the gene sizes must span at least 3", "absent");
        refusedRun(new Spec("gene-range-of-one", "MSER").genes(3, 4), "-gmin 3 -gmax 4: the gene sizes must span at least 3", "absent");
        refusedRun(new Spec("experiment-range-of-two", "MSER").exps(3, 5), "-emin 3 -emax 5: the experiment sizes must span at least 3", "absent");
        refusedRun(new Spec("experiment-range-of-two-chunked", "MSER").chunked().exps(4, 6), "-emin 4 -emax 6: the experiment sizes must span at least 3", "absent");
        refusedRun(new Spec("gene-sizes-reversed", "MSER").genes(6, 3), "-gmin 6 -gmax 3: the gene sizes must span at least 3", "absent");
        refusedRun(new Spec("gene-size-below-one", "MSER").genes(0, 4), "-gmin 0 -emin 3: the smallest size is 1", "absent");

        OUT.println("== A. a criterion without its input (issue 77; issue 85 for MakeNull) ==");
        for (boolean chunked : new boolean[]{false, true}) {
            String path = chunked ? "chunked" : "unchunked";
            Spec noMap = new Spec("tf-criterion-without-a-tf-map-" + path, "MAXTF").arg("-genes", FIXTURES + "/expr_main_geneids.txt");
            Spec noLabels = new Spec("tf-criterion-without-gene-labels-" + path, "MAXTF").arg("-inTF", FIXTURE11 + "/tf_map.txt");
            Spec noFeat = new Spec("feature-criterion-without-a-feature-matrix-" + path, "feat").arg("-debug", "n");
            if (chunked) {
                noMap.chunked();
                noLabels.chunked();
                noFeat.chunked();
            }
            refusedRun(noMap, "the criterion MAXTF needs a TF map, and there is no -inTF", "absent");
            refusedRun(noLabels, "the criterion MAXTF needs the gene labels, and there is no -genes", "absent");
            refusedRun(noFeat, "the criterion feat needs a feature matrix, and there is no -infeat", "absent");
        }
        String few = dirOf("tf-criterion-with-too-few-gene-labels") + "/ten_geneids.txt";
        refusedRun(new Spec("tf-criterion-with-too-few-gene-labels", "MAXTF").arg("-inTF", FIXTURE11 + "/tf_map.txt").arg("-genes", few)
                        .setup(head(FIXTURES + "/expr_main_geneids.txt", 10, "ten_geneids.txt")),
                "-genes " + few + ": it has 10 gene labels and the expression matrix of -intxt has " + GENES + " genes", "absent");
        //a criterion that is passed by needs no input: nothing is scored for it, on either path
        final Run featPassed = run(new Spec("feature-criterion-that-is-passed-by-needs-no-matrix", "featnonull").arg("-debug", "n"));
        observe(featPassed);
        clean(featPassed, "featnonull");

        OUT.println("== A. the input files ==");
        for (String[] f : new String[][]{{"intxt", "-intxt", "MSER"}, {"inR", "-inR", "MSER"}, {"source", "-source", "MSER"}}) {
            String missing = dirOf(f[0] + "-is-missing") + "/no-such-file";
            refusedRun(new Spec(f[0] + "-is-missing", f[2]).replace(f[1], missing), f[1] + " " + missing + ": there is no such file", "absent");
        }
        String noFeatFile = dirOf("infeat-is-missing") + "/no-such-file";
        refusedRun(new Spec("infeat-is-missing", "feat").arg("-infeat", noFeatFile), "-infeat " + noFeatFile + ": there is no such file", "absent");
        String noTF = dirOf("inTF-is-missing") + "/no-such-file";
        refusedRun(new Spec("inTF-is-missing", "MAXTF").arg("-inTF", noTF).arg("-genes", FIXTURES + "/expr_main_geneids.txt"), "-inTF " + noTF + ": there is no such file", "absent");
        String noGenes = dirOf("genes-is-missing") + "/no-such-file";
        refusedRun(new Spec("genes-is-missing", "MAXTF").arg("-inTF", FIXTURE11 + "/tf_map.txt").arg("-genes", noGenes), "-genes " + noGenes + ": there is no such file", "absent");
        String aDir = dirOf("intxt-is-a-directory") + "/tables";
        refusedRun(new Spec("intxt-is-a-directory", "MSER").replace("-intxt", aDir), "-intxt " + aDir + ": it is not a regular file", "absent");
        final String locked = dirOf("intxt-cannot-be-read") + "/locked.txt";
        Run lockedRun = run(new Spec("intxt-cannot-be-read", "MSER").replace("-intxt", locked).setup(new Setup() {
            public void run(File dir) throws Exception {
                Files.copy(new File(FIXTURES + "/expr_main.txt").toPath(), new File(locked).toPath());
                if (!new File(locked).setReadable(false, false)) throw new IllegalStateException("cannot lock " + locked);
            }
        }));
        //readable again, so that the files of the tests can be listed and hashed
        new File(locked).setReadable(true, true);
        observe(lockedRun);
        refused(lockedRun, "-intxt " + locked + ": the file cannot be read", "absent");
        String empty = dirOf("intxt-is-empty") + "/empty.txt";
        refusedRun(new Spec("intxt-is-empty", "MSER").replace("-intxt", empty).setup(text("empty.txt", "")), "-intxt " + empty + ": the file cannot be read as a matrix: *", "absent");
        String header = dirOf("intxt-holds-a-header-only") + "/header.txt";
        refusedRun(new Spec("intxt-holds-a-header-only", "MSER").replace("-intxt", header).setup(text("header.txt", "ids\te01\te02\n")),
                "-intxt " + header + ": the file *", "absent");

        OUT.println("== A. the data (issue 77) ==");
        refusedRun(new Spec("gene-size-above-the-data", "MSER").genes(3, GENES + 1), "-gmax " + (GENES + 1) + ": the expression matrix of -intxt has " + GENES + " genes", "absent");
        refusedRun(new Spec("experiment-size-above-the-data", "MSER").exps(3, EXPS + 1), "-emax " + (EXPS + 1) + ": the expression matrix of -intxt has " + EXPS + " experiments", "absent");
        //the largest sizes the data has are taken
        final Run whole = run(new Spec("sizes-up-to-the-whole-matrix-are-taken", "MSER").genes(GENES - 3, GENES).exps(EXPS - 3, EXPS));
        observe(whole);
        clean(whole, "none");
        String shortFeat = dirOf("feature-matrix-with-fewer-genes") + "/feat_short.txt";
        refusedRun(new Spec("feature-matrix-with-fewer-genes", "feat").arg("-infeat", shortFeat).setup(head(FIXTURE11 + "/feat_main.txt", GENES, "feat_short.txt")),
                "-infeat " + shortFeat + ": the feature matrix has " + (GENES - 1) + " genes and the expression matrix of -intxt has " + GENES, "absent");
        final String frame = dirOf("data-frame-in-the-R-data-file") + "/expr_frame.Rdata";
        refusedRun(new Spec("data-frame-in-the-R-data-file", "MSER").replace("-inR", frame).setup(new Setup() {
                    public void run(File dir) throws Exception {
                        rscript("load('" + FIXTURES + "/expr_main.Rdata'); expr_data <- as.data.frame(expr_data); save(expr_data, file='" + frame + "')");
                    }
                }), "-inR " + frame + ": expr_data is a data frame, and a matrix is needed", "ended");
        final String vector = dirOf("vector-in-the-R-data-file") + "/expr_vector.Rdata";
        refusedRun(new Spec("vector-in-the-R-data-file", "MSER").replace("-inR", vector).setup(new Setup() {
                    public void run(File dir) throws Exception {
                        rscript("expr_data <- c(1, 2, 3); save(expr_data, file='" + vector + "')");
                    }
                }), "-inR " + vector + ": expr_data is not a matrix (class numeric)", "ended");
        final String other = dirOf("R-data-file-without-the-matrix") + "/other.Rdata";
        refusedRun(new Spec("R-data-file-without-the-matrix", "MSER").replace("-inR", other).setup(new Setup() {
                    public void run(File dir) throws Exception {
                        rscript("something_else <- matrix(1:4, 2); save(something_else, file='" + other + "')");
                    }
                }), "-inR " + other + ": it holds no object named expr_data: *", "ended");
        String notRdata = dirOf("inR-is-not-an-R-data-file") + "/text.Rdata";
        refusedRun(new Spec("inR-is-not-an-R-data-file", "MSER").replace("-inR", notRdata).setup(text("text.Rdata", "this is not an R data file\n")),
                "-inR " + notRdata + ": R could not load the file: *", "ended");
        String badSource = dirOf("source-with-an-R-error") + "/stops.R";
        refusedRun(new Spec("source-with-an-R-error", "MSER").replace("-source", badSource).setup(text("stops.R", "stop('this methods file cannot be read')\n")),
                "-source " + badSource + ": R could not read the file: *", "ended");

        OUT.println("== A. the output directories (issue 77) ==");
        String deep = dirOf("output-directory-cannot-be-created") + "/missing/deeper";
        refusedRun(new Spec("output-directory-cannot-be-created", "MSER").replace("-out", deep + "/null"),
                "-out " + deep + "/null: the output directory " + deep + " cannot be created", "ended");
        String asFile = dirOf("output-directory-is-a-file") + "/tables";
        refusedRun(new Spec("output-directory-is-a-file", "MSER").setup(new Setup() {
                    public void run(File dir) throws Exception {
                        if (!new File(dir, "tables").delete()) throw new IllegalStateException("cannot remove tables");
                        Files.write(new File(dir, "tables").toPath(), "in the way of the output directory\n".getBytes(StandardCharsets.UTF_8));
                    }
                }), "-out " + asFile + "/null: the output directory " + asFile + " is not a directory", "ended");
        String topFile = dirOf("ranking-directory-is-a-file") + "/tables_top";
        refusedRun(new Spec("ranking-directory-is-a-file", "MSER").setup(text("tables_top", "in the way of the directory of the ranking files\n")),
                "-out " + dirOf("ranking-directory-is-a-file") + "/tables/null: the output directory " + topFile + " is not a directory", "ended");
        String outFile = dirOf("report-directory-is-a-file") + "/tables_out";
        refusedRun(new Spec("report-directory-is-a-file", "MSER").outIsFile(),
                "-out " + dirOf("report-directory-is-a-file") + "/tables/null: the output directory " + outFile + " is not a directory", "ended");
        final String readOnly = dirOf("output-directory-cannot-be-written") + "/tables";
        Run readOnlyRun = run(new Spec("output-directory-cannot-be-written", "MSER").setup(new Setup() {
            public void run(File dir) throws Exception {
                if (!new File(readOnly).setWritable(false, false)) throw new IllegalStateException("cannot lock " + readOnly);
            }
        }));
        new File(readOnly).setWritable(true, true);
        observe(readOnlyRun);
        refused(readOnlyRun, "-out " + readOnly + "/null: the output directory " + readOnly + " cannot be written", "ended");

        OUT.println("== A. a prefix that makes a file name too long (issue 77) ==");
        //The names of the files a run owes are known at start-up, so a prefix that makes one
        //of them longer than 255 bytes is refused there. 221 bytes is the longest prefix the
        //tables of MSER take, 222 before issue 40 made the name of the scale table one byte longer;
        //before issue 77, a run with one byte more went on without the tables it could not write.
        final String p221 = repeat("q", 221), p222 = repeat("r", 222);
        final Run longest = run(new Spec("prefix-of-221-bytes-is-taken", "MSER").prefix(p221));
        observe(longest);
        clean(longest, "none");
        sameFilesAs(longest, cleanU, "/null_", "/" + p221 + "_", "with the longest prefix the tables take, the six result files are those of the clean run under their longer names");
        check(longest, "its longest file name has 255 bytes, and no temporary file stays", new Test() {
            public String run() {
                int most = 0;
                for (String f : longest.files()) most = Math.max(most, bytes(new File(f).getName()));
                return most == 255 && longest.parts().isEmpty() ? null : "the longest name has " + most + " bytes; temporary files " + longest.parts();
            }
        });
        for (String[] c : new String[][]{{"prefix-of-222-bytes", "MSER", "F"}, {"prefix-of-222-bytes-two-criteria", "MSER_FEMR", "F"}, {"prefix-of-222-bytes-chunked", "MSER", "T"}}) {
            Spec s = new Spec(c[0], c[1]).prefix(p222);
            if (c[2].equals("T")) s.chunked();
            String out = dirOf(c[0]) + "/tables/" + p222;
            refusedRun(s, "-out " + out + ": the file name " + p222 + "_abs000_expr_MSER_halfIQR_" + SEED + ".txt, which the criterion MSER needs, has 256 bytes, and a file name can have 255", "absent");
        }

        // ------------------------------------------------------------ B. files that cannot be written
        OUT.println("== B. a directory at the name of a file the run owes (issue 77) ==");
        final String vals = "tables/null_MSER_vals.txt", top = "tables_top/" + cleanU.top("MSER").getName();
        final String median = "tables/" + cleanU.table("MSER", "median").getName(), iqr = "tables/" + cleanU.table("MSER", "halfIQR").getName();
        final String mean = "tables/" + cleanU.table("MSER", "mean").getName(), sd = "tables/" + cleanU.table("MSER", "sd").getName();
        final String isDir = ": it exists and is not a regular file: it is a directory";
        String stageMSER = "MakeNull, criterion MSER" + NO_CELL;

        Run r = run(new Spec("directory-at-a-table", "MSER").directoryAt(median));
        String path = r.dir + "/" + median;
        writeFailed(r, SAMPLES, stageMSER, "could not write the table " + path + ": java.io.IOException: check " + path + isDir, median, new String[]{vals}, cleanU);

        r = run(new Spec("directory-at-the-values-file", "MSER").directoryAt(vals));
        path = r.dir + "/" + vals;
        writeFailed(r, SAMPLES, stageMSER, "could not write the values file " + path + ": java.io.IOException: check " + path + isDir, vals, new String[0], cleanU);

        r = run(new Spec("directory-at-the-ranking-file", "MSER").directoryAt(top));
        //the path of a ranking file is the output directory with _top/ added, as MakeNull builds it
        path = r.dir + "/tables_top/" + cleanU.top("MSER").getName();
        writeFailed(r, SAMPLES, stageMSER, "could not write the ranking file " + path + ": java.io.IOException: check " + path + isDir, top, new String[]{vals, median, iqr}, cleanU);

        r = run(new Spec("directory-at-a-table-of-the-mean-pass", "MSER").directoryAt(sd));
        path = r.dir + "/" + sd;
        writeFailed(r, SAMPLES, stageMSER, "could not write the table " + path + ": java.io.IOException: check " + path + isDir, sd, new String[]{vals, median, iqr, top, mean}, cleanU);

        final String medianFEMR = "tables/" + cleanTwo.table("FEMR", "median").getName();
        r = run(new Spec("directory-at-a-table-of-the-second-criterion", "MSER_FEMR").directoryAt(medianFEMR));
        path = r.dir + "/" + medianFEMR;
        writeFailed(r, 2 * SAMPLES, "MakeNull, criterion FEMR" + NO_CELL, "could not write the table " + path + ": java.io.IOException: check " + path + isDir, medianFEMR,
                new String[]{vals, median, iqr, top, mean, sd, "tables/null_FEMR_vals.txt"}, cleanTwo);

        r = run(new Spec("directory-at-a-table-chunked", "MSER").chunked().directoryAt(median));
        path = r.dir + "/" + median;
        writeFailed(r, SAMPLES, stageMSER, "could not write the table " + path + ": java.io.IOException: check " + path + isDir, median, new String[0], cleanC);

        final String medianFeat = "tables/" + cleanFeat.table("feat", "median").getName();
        r = run(new Spec("directory-at-a-table-of-the-feature-criterion", "feat").arg("-infeat", FIXTURE11 + "/feat_main.txt").directoryAt(medianFeat));
        path = r.dir + "/" + medianFeat;
        writeFailed(r, 0, "MakeNull, criterion feat" + NO_CELL, "could not write the table " + path + ": java.io.IOException: check " + path + isDir, medianFeat,
                new String[]{"tables/null_feat_vals.txt"}, cleanFeat);

        //The temporary file of each kind of file is where the rule puts it: with a directory at
        //that name the write fails at its first step, and the line names the temporary file.
        final String part = tempOf(median);
        r = run(new Spec("directory-at-the-temporary-name-of-a-table", "MSER").directoryAt(part));
        path = r.dir + "/" + median;
        writeFailed(r, SAMPLES, stageMSER, "could not write the table " + path + ": java.io.IOException: open " + r.dir + "/" + part + ": a directory is in the way of the temporary file",
                part, new String[]{vals}, cleanU);
        r = run(new Spec("directory-at-the-temporary-name-of-the-values-file", "MSER").directoryAt(tempOf(vals)));
        path = r.dir + "/" + vals;
        writeFailed(r, SAMPLES, stageMSER, "could not write the values file " + path + ": java.io.IOException: open " + r.dir + "/" + tempOf(vals) + ": a directory is in the way of the temporary file",
                tempOf(vals), new String[0], cleanU);
        r = run(new Spec("directory-at-the-temporary-name-of-the-ranking-file", "MSER").directoryAt(tempOf(top)));
        path = r.dir + "/tables_top/" + cleanU.top("MSER").getName();
        writeFailed(r, SAMPLES, stageMSER, "could not write the ranking file " + path + ": java.io.IOException: open " + r.dir + "/" + tempOf(top) + ": a directory is in the way of the temporary file",
                tempOf(top), new String[]{vals, median, iqr}, cleanU);
        final String reportPart = tempOf("tables_out/" + cleanU.report().getName());
        final Run noReport = run(new Spec("directory-at-the-temporary-name-of-the-report", "MSER").directoryAt(reportPart));
        observe(noReport);
        failed(3, noReport, SAMPLES, "MakeNull, criterion none" + NO_CELL, "could not write the redraw report: java.io.IOException: open " + noReport.dir + "/" + reportPart + ": a directory is in the way of the temporary file",
                null, null, null, "MakeNull could not write its redraw report: ");
        sameFilesAs(noReport, cleanU, "/null_", "/null_", "the result files, which were complete before the report was due, are those of the clean run, and there is no report");
        check(cleanU, "the temporary names hold nothing InterPolateNulls looks for: 32 hexadecimal digits and .part, with no table label, no median, no halfIQR and no 0.5IQR in any case of the letters", new Test() {
            public String run() throws Exception {
                for (String f : new String[]{vals, median, iqr, mean, sd, top, "tables_out/" + cleanU.report().getName()}) {
                    String name = new File(tempOf(f)).getName(), upper = name.toUpperCase();
                    if (!name.matches("[0-9a-f]{32}\\.part") || upper.contains("EXPR") || upper.contains("MEDIAN") || upper.contains("0.5IQR") || upper.contains("HALFIQR") || upper.contains("MSER")) return name;
                }
                return null;
            }
        });

        OUT.println("== B. what was there before is replaced ==");
        final Run stale = run(new Spec("temporary-file-of-a-killed-run-is-replaced", "MSER").setup(text(part, "half a table, left by a run that was killed\n")));
        observe(stale);
        clean(stale, "none");
        sameFilesAs(stale, cleanU, "/null_", "/null_", "the result files are those of the clean run, and the older temporary file is gone");
        final Run rerun = run(new Spec("files-of-an-earlier-run-are-replaced", "MSER").setup(new Setup() {
            public void run(File dir) throws Exception {
                if (!new File(dir, "tables_top").mkdir() || !new File(dir, "tables_out").mkdir()) throw new IllegalStateException("cannot create the directories");
                for (String f : new String[]{vals, median, iqr, mean, sd, top, "tables_out/" + cleanU.report().getName()})
                    Files.write(new File(dir, f).toPath(), "the file of an earlier run\n".getBytes(StandardCharsets.UTF_8));
            }
        }));
        observe(rerun);
        clean(rerun, "none");
        sameFilesAs(rerun, cleanU, "/null_", "/null_", "every file of the earlier run is replaced: the result files are those of the clean run");

        // ------------------------------------------------------------ C. the report
        OUT.println("== C. criteria that are passed by (issue 114) ==");
        final Run passed = run(new Spec("nonull-criterion-is-passed-by", "MSER_MEANnonull"));
        observe(passed);
        clean(passed, "MEANnonull");
        evaluations(passed, SAMPLES);
        sameFilesAs(passed, cleanU, "/null_", "/null_", "no file is written for the criterion that was passed by: the result files are those of the clean run of MSER alone");
        final Run passedFirst = run(new Spec("nonull-criterion-first-is-passed-by", "MEANnonull_MSER_MSERnonull"));
        observe(passedFirst);
        clean(passedFirst, "MEANnonull,MSERnonull");
        sameFilesAs(passedFirst, cleanU, "/null_", "/null_", "the criterion between two that are passed by has the result files of its clean run");
        final Run onlyPassed = run(new Spec("only-nonull-criteria", "MEANnonull_MSERnonull"));
        observe(onlyPassed);
        clean(onlyPassed, "MEANnonull,MSERnonull");
        evaluations(onlyPassed, 0);
        check(onlyPassed, "a run of criteria that are all passed by writes its report and no other file", new Test() {
            public String run() {
                return onlyPassed.filesBesideReport().isEmpty() ? null : onlyPassed.filesBesideReport().toString();
            }
        });
        //the chunked path has the same rule since issues 75 to 100: it passes the criterion by
        //and writes no table for it. Before, it scored it and wrote its tables.
        final Run chunkedNonull = run(new Spec("nonull-criterion-chunked-is-passed-by", "MEANnonull").chunked());
        observe(chunkedNonull);
        clean(chunkedNonull, "MEANnonull");
        check(chunkedNonull, "the chunked path writes its report and no other file for a criterion with nonull in its label", new Test() {
            public String run() {
                return chunkedNonull.filesBesideReport().isEmpty() ? null : chunkedNonull.filesBesideReport().toString();
            }
        });

        OUT.println("== C. the samples for a cell and the share of dropped draws (issue 113) ==");
        //ten samples for a cell and twenty redraws in the first: 20 of 30 draws were dropped
        final Run share = run(new Spec("twenty-redraws-with-ten-samples", "MSER").samples(10).inject("error", "calls:1-20"));
        observe(share);
        endsWith(share, 0);
        reportIs(share, "ok", new String[]{"MSER\t3\t3\t20\t0\t*" + INJECTED});
        check(share, "the report gives 10 samples for a cell on its second line, and the row of the cell gives the share 0.6667, which is 20 of 30 draws", new Test() {
            public String run() throws Exception {
                String[] lines = withoutSettings(read(share.wrote()));
                return lines != null && lines.length == 5 && lines[1].equals("samples_per_cell\t10") && lines[4].startsWith("MSER\t3\t3\t20\t0\t0.6667\t") ? null : Arrays.asList(lines).toString();
            }
        });
        //the limit is twenty redraws for a cell with up to twenty samples, so also for ten; with more
        //samples it is their number (issue 153), which ../issue149_null_settings tests
        final Run over = run(new Spec("twenty-one-redraws-with-ten-samples", "MSER").samples(10).inject("error", "calls:1-21"));
        observe(over);
        failed(over, LIMIT + 1, "MakeNull, criterion MSER, genes 3, experiments 3, sample 0, redraws in the cell 20",
                "R returned no result, and the cell has had its 20 redraws", CALL_MSER, over.calls.isEmpty() ? "" : last(over).block(), INJECTED);
        //the cell in which sampling stopped was not completed: no draw of it was kept, so it
        //has no share of 20 in 30 (issue 122)
        reportIs(over, "failed", new String[]{"!MSER\t3\t3\t20\t0\t*" + INJECTED});
        check(over, "the row of the cell in which the run stopped sampling has the word incomplete where a completed cell has its share", new Test() {
            public String run() throws Exception {
                String[] lines = withoutSettings(read(over.wrote()));
                return lines != null && lines.length == 5 && lines[4].startsWith("MSER\t3\t3\t20\t0\tincomplete\t") ? null : Arrays.asList(lines).toString();
            }
        });
        //a failed run whose failure comes after sampling keeps the number: one redraw in the
        //first cell, then the median of that cell fails
        final Run later = run(new Spec("a-redraw-then-a-failed-summary-with-ten-samples", "MSER").samples(10).inject("nan", "blocks:1").slot(2).env("MAKENULL_TEST_SUMMARY=median:error"));
        observe(later);
        check(later, "a run that fails in a summary, after the sampling of the cell, ends with exit 1 and its row keeps the share 0.0909, which is 1 of 11 draws", new Test() {
            public String run() throws Exception {
                if (!later.endedByItself || later.exit != 1 || later.wrote() == null) return ending(later);
                String[] lines = withoutSettings(read(later.wrote()));
                return lines != null && lines.length == 5 && lines[0].equals("outcome\tfailed") && lines[4].startsWith("MSER\t3\t3\t0\t1\t0.0909\t") ? null : Arrays.asList(lines).toString();
            }
        });

        // ------------------------------------------------------------ D. the temporary files
        OUT.println("== D. InterPolateNulls and a temporary file that a killed run left ==");
        //The tables of two ordinary criteria and of the feature criterion, as a run directory
        //of MAKflow would hold them. InterPolateNulls is run on them as they are, with a
        //leftover temporary file of every file under the name MakeNull gives it, and with a
        //leftover that keeps the name of its table and ends in .part.
        final File ipn = new File(WORK, "interpolate-nulls");
        final File plain = new File(ipn, "tables-plain"), withParts = new File(ipn, "tables-with-leftovers"), control = new File(ipn, "tables-with-a-named-leftover");
        final List<String> finals = new ArrayList<String>();
        for (File dir : new File[]{plain, withParts, control}) {
            if (!dir.mkdirs()) throw new IllegalStateException("cannot create " + dir);
            for (Run from : new Run[]{cleanTwo, cleanFeat})
                for (String f : from.filesIn("tables")) {
                    Files.copy(new File(from.dir, f).toPath(), new File(dir, new File(f).getName()).toPath());
                    if (dir == plain) finals.add(new File(f).getName());
                }
        }
        for (String name : finals)
            Files.copy(new File(plain, name).toPath(), new File(withParts, new File(tempOf("x/" + name)).getName()).toPath());
        final String namedLeftover = cleanTwo.table("MSER", "median").getName().replace(".txt", ".part");
        //it holds other numbers than the table, as a file of another moment of a run would
        Files.copy(new File(plain, cleanTwo.table("FEMR", "median").getName()).toPath(), new File(control, namedLeftover).toPath());
        final String countsPlain = interpolate(plain, new File(ipn, "out-plain")), countsParts = interpolate(withParts, new File(ipn, "out-with-leftovers")),
                countsControl = interpolate(control, new File(ipn, "out-with-a-named-leftover"));
        OUT.println("OBSERVED InterPolateNulls on the tables of MSER, FEMR and feat: " + countsPlain.replace("\n", "; ").replace("doDir label af ", "").replace("'", ""));
        OUT.println("OBSERVED InterPolateNulls with a leftover that keeps the name of the median table of MSER and ends in .part: " + countsControl.replace("\n", "; ").replace("doDir label af ", "").replace("'", ""));
        Run ipnRun = new Run();
        ipnRun.name = "interpolate-nulls";
        check(ipnRun, "InterPolateNulls ends with exit 0 on the tables and takes one median table and one table named halfIQR for each of the three criteria", new Test() {
            public String run() {
                String[] lines = countsPlain.split("\n");
                if (!lines[0].equals("exit 0") || lines.length != 7) return countsPlain;
                for (int a = 1; a < lines.length; a++) if (!lines[a].contains("files 1")) return countsPlain;
                return null;
            }
        });
        check(ipnRun, "with a leftover temporary file of every table and values file in the directory, each a copy of its file under the name MakeNull gives it (" + finals.size() +
                " leftovers), InterPolateNulls takes the same files and writes the same output, byte for byte", new Test() {
            public String run() throws Exception {
                if (new File(withParts, "x").exists() || withParts.list().length != 2 * finals.size()) return withParts.list().length + " files";
                if (!countsParts.equals(countsPlain)) return countsParts;
                return written(new File(ipn, "out-with-leftovers")).equals(written(new File(ipn, "out-plain"))) && written(new File(ipn, "out-plain")).length() > 0 ? null : "the output differs";
            }
        });
        //Until issue 118 this was the control that showed a leftover being taken: a file with the
        //name of a table and the ending .part was one more median table, and the output differed.
        //InterPolateNulls now takes only names that end in .txt, so this leftover is passed by too.
        check(ipnRun, "a leftover that keeps the name of its table and ends in .part is passed by: InterPolateNulls takes the same files and writes the same output, byte for byte, as without it", new Test() {
            public String run() throws Exception {
                if (!countsControl.equals(countsPlain)) return countsControl;
                return written(new File(ipn, "out-with-a-named-leftover")).equals(written(new File(ipn, "out-plain"))) && written(new File(ipn, "out-plain")).length() > 0 ? null : "the output differs";
            }
        });

        OUT.println("== D. util.StrictFile, step by step ==");
        Run sf = new Run();
        sf.name = "strict-file";
        final File sfDir = new File(WORK, "strict-file");
        if (!sfDir.mkdirs()) throw new IllegalStateException("cannot create " + sfDir);
        final Class[] S1 = {String.class}, S2 = {String.class, String.class}, S3 = {String.class, String.class, String.class}, FS = {File.class, String.class};
        check(sf, "write with a temporary file the caller names: the final file holds the text, and the temporary file is gone", new Test() {
            public String run() throws Exception {
                String path = sfDir + "/a.txt", part = sfDir + "/a-temporary";
                String got = strictCall("write", S3, "one\ntwo\n", path, part);
                return got.equals("null") && read(new File(path)).equals("one\ntwo\n") && !new File(part).exists() ? null : got;
            }
        });
        check(sf, "write over an older file replaces it, and write with no temporary name uses the final name with .part for .txt", new Test() {
            public String run() throws Exception {
                String path = sfDir + "/a.txt";
                String got = strictCall("write", S2, "three\n", path), name = strictCall("partName", S1, path);
                return got.equals("null") && read(new File(path)).equals("three\n") && name.equals(sfDir + "/a.part") && !new File(name).exists() ? null : got + ", " + name;
            }
        });
        check(sf, "the temporary name of a final name of 255 bytes has at most 255 bytes, ends in .part, and is the same each time", new Test() {
            public String run() throws Exception {
                String path = sfDir + "/" + repeat("n", 251) + ".txt";
                String name = strictCall("partName", S1, path);
                if (name.startsWith("this jar")) return name;
                String last = new File(name).getName();
                return bytes(last) <= 255 && last.endsWith(".part") && name.equals(strictCall("partName", S1, path)) && !name.equals(strictCall("partName", S1, sfDir + "/" + repeat("n", 250) + "m.txt")) ? null : last;
            }
        });
        check(sf, "a directory at the final path: write throws at the step check and names the path, leaves the directory, and removes its temporary file", new Test() {
            public String run() throws Exception {
                File dir = new File(sfDir, "b.txt");
                if (!dir.mkdir()) throw new IllegalStateException("cannot create " + dir);
                String got = strictCall("write", S3, "text\n", dir.getPath(), sfDir + "/b-temporary");
                return got.equals("threw check " + dir + ": it exists and is not a regular file: it is a directory") && dir.isDirectory() && !new File(sfDir, "b-temporary").exists() ? null : got;
            }
        });
        check(sf, "rename called by itself refuses a directory at the final path, an empty one too: it throws at the step rename, names both files, and the directory and the temporary file are still there", new Test() {
            public String run() throws Exception {
                File dir = new File(sfDir, "c.txt"), part = new File(sfDir, "c-temporary");
                if (!dir.mkdir()) throw new IllegalStateException("cannot create " + dir);
                String wrote = strictCall("writePart", S3, "text\n", dir.getPath(), part.getPath());
                if (!wrote.equals(part.getPath())) return wrote;
                String got = strictCall("rename", FS, part, dir.getPath());
                return got.equals("threw rename " + part + " to " + dir + ": the target is a directory") && dir.isDirectory() && dir.list().length == 0 && read(part).equals("text\n") ? null : got;
            }
        });
        check(sf, "a temporary file in a directory that is not there: writePart throws at the step open and names the temporary file", new Test() {
            public String run() throws Exception {
                String part = sfDir + "/missing/d-temporary";
                String got = strictCall("writePart", S3, "text\n", sfDir + "/d.txt", part);
                return got.startsWith("threw open " + part + ": java.nio.file.NoSuchFileException: ") && !new File(sfDir, "d.txt").exists() ? null : got;
            }
        });
        check(sf, "a directory at the temporary name: writePart throws at the step open, names it, and leaves the directory", new Test() {
            public String run() throws Exception {
                File part = new File(sfDir, "e-temporary");
                if (!part.mkdir()) throw new IllegalStateException("cannot create " + part);
                String got = strictCall("writePart", S3, "text\n", sfDir + "/e.txt", part.getPath());
                return got.equals("threw open " + part + ": a directory is in the way of the temporary file") && part.isDirectory() ? null : got;
            }
        });

        check(sf, "a symbolic link at the temporary path that points to a file elsewhere is not followed: write throws at the step open, the file elsewhere and the older final file are unchanged, and the link is left", new Test() {
            public String run() throws Exception {
                File keep = new File(sfDir, "elsewhere-keep.txt"), part = new File(sfDir, "f-temporary"), path = new File(sfDir, "f.txt");
                Files.write(keep.toPath(), "kept\n".getBytes(StandardCharsets.UTF_8));
                Files.write(path.toPath(), "older\n".getBytes(StandardCharsets.UTF_8));
                Files.createSymbolicLink(part.toPath(), keep.toPath());
                String got = strictCall("write", S3, "new\n", path.getPath(), part.getPath());
                return got.equals("threw open " + part + ": a symbolic link is in the way of the temporary file") && read(keep).equals("kept\n") && read(path).equals("older\n")
                        && Files.isSymbolicLink(part.toPath()) ? null : got + "; elsewhere: " + read(keep).trim() + "; final: " + read(path).trim();
            }
        });
        check(sf, "a symbolic link at the temporary path that points nowhere is refused in the same way: nothing is created where it points, there is no final file, and the link is left", new Test() {
            public String run() throws Exception {
                File nowhere = new File(sfDir, "nowhere.txt"), part = new File(sfDir, "g-temporary"), path = new File(sfDir, "g.txt");
                Files.createSymbolicLink(part.toPath(), nowhere.toPath());
                String got = strictCall("write", S3, "new\n", path.getPath(), part.getPath());
                return got.equals("threw open " + part + ": a symbolic link is in the way of the temporary file") && !nowhere.exists() && !path.exists()
                        && Files.isSymbolicLink(part.toPath()) ? null : got;
            }
        });
        check(sf, "the same path given as the temporary file and as the final file is refused at the step open, and the older file there is unchanged; so is a temporary path that is a second name of the final file", new Test() {
            public String run() throws Exception {
                File path = new File(sfDir, "h.txt"), second = new File(sfDir, "h-second-name");
                Files.write(path.toPath(), "older\n".getBytes(StandardCharsets.UTF_8));
                String got = strictCall("write", S3, "new\n", path.getPath(), path.getPath());
                if (!got.equals("threw open " + path + ": the temporary file is the final file " + path) || !read(path).equals("older\n")) return got;
                Files.createLink(second.toPath(), path.toPath());
                got = strictCall("write", S3, "new\n", path.getPath(), second.getPath());
                return got.equals("threw open " + second + ": the temporary file is the final file " + path) && read(path).equals("older\n") && second.isFile() ? null : got;
            }
        });
        check(sf, "a named pipe at the temporary path is refused at the step open at once, and left: the open does not wait for a reader", new Test() {
            public String run() throws Exception {
                File part = new File(sfDir, "i-temporary"), path = new File(sfDir, "i.txt");
                Process p = new ProcessBuilder("mkfifo", part.getPath()).redirectErrorStream(true).start();
                if (!p.waitFor(10, TimeUnit.SECONDS) || p.exitValue() != 0) throw new IllegalStateException("mkfifo failed");
                String got = strictCallInTime("write", S3, "new\n", path.getPath(), part.getPath());
                return got.equals("threw open " + part + ": something that is not a regular file is in the way of the temporary file") && !path.exists()
                        && Files.exists(part.toPath(), java.nio.file.LinkOption.NOFOLLOW_LINKS) ? null : got;
            }
        });
        check(sf, "a file at the temporary path that cannot be opened for writing is not removed: writePart throws at the step open, and the file is still there with what it held", new Test() {
            public String run() throws Exception {
                File part = new File(sfDir, "j-temporary"), path = new File(sfDir, "j.txt");
                Files.write(part.toPath(), "left by another\n".getBytes(StandardCharsets.UTF_8));
                if (!part.setWritable(false, false)) throw new IllegalStateException("cannot lock " + part);
                String got;
                try {
                    got = strictCall("write", S3, "new\n", path.getPath(), part.getPath());
                } finally {
                    part.setWritable(true, true);
                }
                return got.startsWith("threw open " + part + ": ") && part.isFile() && read(part).equals("left by another\n") && !path.exists() ? null : got;
            }
        });
        check(sf, "a symbolic link at the final path is replaced, not followed: afterwards the final path is a regular file with the text and not a link, and the file the link pointed to is unchanged", new Test() {
            public String run() throws Exception {
                File keep = new File(sfDir, "elsewhere-final.txt"), path = new File(sfDir, "k.txt");
                Files.write(keep.toPath(), "kept\n".getBytes(StandardCharsets.UTF_8));
                Files.createSymbolicLink(path.toPath(), keep.toPath());
                String got = strictCall("write", S3, "new\n", path.getPath(), sfDir + "/k-temporary");
                return got.equals("null") && !Files.isSymbolicLink(path.toPath()) && Files.isRegularFile(path.toPath(), java.nio.file.LinkOption.NOFOLLOW_LINKS)
                        && read(path).equals("new\n") && read(keep).equals("kept\n") ? null : got + "; link: " + Files.isSymbolicLink(path.toPath());
            }
        });
        check(sf, "a symbolic link at the final path that points nowhere is replaced as well, and one that points to a directory is refused at the step check and left, with no temporary file", new Test() {
            public String run() throws Exception {
                File nowhere = new File(sfDir, "nowhere-final.txt"), path = new File(sfDir, "l.txt"), dir = new File(sfDir, "l-directory"), toDir = new File(sfDir, "m.txt");
                Files.createSymbolicLink(path.toPath(), nowhere.toPath());
                String got = strictCall("write", S3, "new\n", path.getPath(), sfDir + "/l-temporary");
                if (!got.equals("null") || Files.isSymbolicLink(path.toPath()) || !read(path).equals("new\n") || nowhere.exists()) return got;
                if (!dir.mkdir()) throw new IllegalStateException("cannot create " + dir);
                Files.createSymbolicLink(toDir.toPath(), dir.toPath());
                got = strictCall("write", S3, "new\n", toDir.getPath(), sfDir + "/m-temporary");
                return got.equals("threw check " + toDir + ": it exists and is not a regular file: it is a directory") && Files.isSymbolicLink(toDir.toPath())
                        && dir.list().length == 0 && !new File(sfDir, "m-temporary").exists() ? null : got;
            }
        });
        check(sf, "rename called by itself with a symbolic link as the temporary file refuses it at the step rename: no link is moved to the final path, and the link and the file it points to are left", new Test() {
            public String run() throws Exception {
                File keep = new File(sfDir, "elsewhere-source.txt"), part = new File(sfDir, "n-temporary"), path = new File(sfDir, "n.txt");
                Files.write(keep.toPath(), "kept\n".getBytes(StandardCharsets.UTF_8));
                Files.createSymbolicLink(part.toPath(), keep.toPath());
                String got = strictCall("rename", FS, part, path.getPath());
                return got.equals("threw rename " + part + " to " + path + ": the temporary file is not a regular file") && !Files.exists(path.toPath(), java.nio.file.LinkOption.NOFOLLOW_LINKS)
                        && Files.isSymbolicLink(part.toPath()) && read(keep).equals("kept\n") ? null : got;
            }
        });

        OUT.println("== D. the temporary names of MakeNull: one for each run (issue 123), and a link there (issue 121) ==");
        Run names = new Run();
        names.name = "temporary-names";
        final String valuesFile = "/some/directory/null_MSER_vals.txt";
        check(names, "MakeNull's temporary file of a values file is the one the rule gives: in the directory of the file, 32 hexadecimal digits of the digest of the file name, the seed and the abs setting, and .part", new Test() {
            public String run() throws Exception {
                String got = tempAsked(valuesFile, SEED, "000");
                return got.equals(tempOf(valuesFile, SEED, "000")) && new File(got).getName().matches("[0-9a-f]{32}\\.part") && new File(got).getParent().equals("/some/directory") ? null : got;
            }
        });
        check(names, "the temporary names of the values file differ for two seeds and for two abs settings, and are equal for the same seed and setting", new Test() {
            public String run() throws Exception {
                String a = tempAsked(valuesFile, SEED, "000"), again = tempAsked(valuesFile, SEED, "000"), otherSeed = tempAsked(valuesFile, SEED + 1, "000"), otherAbs = tempAsked(valuesFile, SEED, "111");
                if (a.startsWith("this jar")) return a;
                return a.equals(again) && !a.equals(otherSeed) && !a.equals(otherAbs) && !otherSeed.equals(otherAbs) ? null : a + " " + again + " " + otherSeed + " " + otherAbs;
            }
        });
        //A run with another seed, and one with another abs setting, do not use the temporary
        //file of the standard run for the values file, whose final name they share: with a
        //directory at that temporary name, which stops the standard run, they run clean.
        for (final String[] c : new String[][]{{"another-seed-has-another-temporary-file", "-seed", "4321"}, {"another-abs-setting-has-another-temporary-file", "-abs", "T"}}) {
            Spec s = new Spec(c[0], "MSER").directoryAt(tempOf(vals));
            if (c[1].equals("-seed")) s.replace("-seed", c[2]);
            else s.arg(c[1], c[2]);
            final Run otherRun = run(s);
            observe(otherRun);
            endsWith(otherRun, 0);
            noFailureLine(otherRun);
            check(otherRun, "the run writes its six result files and its report, and the directory at the temporary name of the standard run is untouched", new Test() {
                public String run() throws Exception {
                    File d = new File(otherRun.dir, tempOf(vals));
                    return otherRun.files().size() == 7 && otherRun.filesIn("tables").contains(vals) && d.isDirectory() && d.list().length == 0 && otherRun.parts().isEmpty() ? null : otherRun.files().toString();
                }
            });
        }
        //a symbolic link at the temporary name of a table, pointing to a file elsewhere
        final Run linked = run(new Spec("link-at-the-temporary-name-of-a-table", "MSER").setup(new Setup() {
            public void run(File dir) throws Exception {
                Files.write(new File(dir, "elsewhere.txt").toPath(), "kept\n".getBytes(StandardCharsets.UTF_8));
                Files.createSymbolicLink(new File(dir, part).toPath(), new File(dir, "elsewhere.txt").toPath());
            }
        }));
        observe(linked);
        failed(3, linked, SAMPLES, stageMSER, "could not write the table " + linked.dir + "/" + median + ": java.io.IOException: open " + linked.dir + "/" + part + ": a symbolic link is in the way of the temporary file",
                null, null, null, null);
        reportIs(linked, "failed", new String[0]);
        check(linked, "the file the link points to is unchanged, the link is left, no table is written, and the values file, which was complete, stays", new Test() {
            public String run() throws Exception {
                List<String> here = linked.filesBesideReport();
                return read(new File(linked.dir, "elsewhere.txt")).equals("kept\n") && Files.isSymbolicLink(new File(linked.dir, part).toPath())
                        && here.equals(Arrays.asList("elsewhere.txt", part, vals)) && read(new File(linked.dir, vals)).equals(read(new File(cleanU.dir, vals))) ? null : here.toString();
            }
        });

        OUT.println("== every run ==");
        Run all = new Run();
        all.name = "all-runs";
        check(all, "no run left a temporary file, whatever its end", new Test() {
            public String run() {
                List<String> found = new ArrayList<String>();
                for (Run one : RUNS) for (String f : one.parts()) found.add(one.name + "/" + f);
                return found.isEmpty() ? null : found.toString();
            }
        });
        check(all, "every run ended by itself, inside the time allowed", new Test() {
            public String run() {
                List<String> stopped = new ArrayList<String>();
                for (Run one : RUNS) if (!one.endedByItself) stopped.add(one.name);
                return stopped.isEmpty() ? null : stopped.toString();
            }
        });
        check(all, "after every run the input files are what they were before the first", new Test() {
            public String run() throws Exception {
                Map<String, String> now = inputs();
                return now.equals(INPUTS) && now.size() == 8 ? null : now + " against " + INPUTS;
            }
        });
    }
}
