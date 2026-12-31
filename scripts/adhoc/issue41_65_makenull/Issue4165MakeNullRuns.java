/*
 * Date: 2026-12-27, extended 2026-12-28
 * Issue: realmarcin/MAK #41 and #65 (MakeNull never writes zeros for a failed or undefined score),
 *        and the review findings #94, #95, #104, #105, #106 and #110. Changed for #77, #108,
 *        #113 and #114 where those change what a run does: the report has two more lines and
 *        one more column, a run with fewer than two samples for a cell or without the input
 *        of its criterion is refused at start-up, and a clean run that cannot write its report
 *        ends with status 3. Changed for #75, #76, #96 and #100 where those change what a
 *        chunked run does: a cell is the summary of its own samples under the right name,
 *        every criterion is sampled at the largest gene size, a special criterion gets the
 *        vector tables and the names of the unchunked path, and a criterion with nonull in
 *        its label is passed by. The run and the helpers of this file are also used by
 *        ../issue77_makenull_inputs/Issue77MakeNullInputs.java and
 *        ../issue75_chunked_tables/Issue75ChunkedTables.java.
 * Purpose: Child-process tests of DataMining.MakeNull with real JRI on the synthetic fixture.
 *          Each run starts MakeNull as its own process with the R methods file
 *          fixture/inject_makenull.R, which records every evaluation of Critp.final and, where
 *          a test asks for it, makes an evaluation fail. The checks read what a run leaves:
 *          its exit status, standard output and error, the tables, the values file, the
 *          ranking file, the redraw report and the record of the evaluations. A clean
 *          unchunked table is compared with a direct calculation in R (fixture/direct_stats.R).
 *          The chunked path gives the tables of the unchunked path since issues 75, 76, 96
 *          and 100, whose own tests are in ../issue75_chunked_tables; here one chunked table
 *          is compared with the direct calculation as well.
 *          The same checks run against any MAK jar; an older jar is expected to fail many.
 *          So that they fail there for the right reason, the criterion of an evaluation is
 *          taken from the arguments of the R call, and the evaluations are grouped into
 *          samples by their blocks: an older jar asks for the same block several times.
 * Inputs:  system properties
 *            mn.jar        the MAK jar under test
 *            mn.jriDir     directory with JRI.jar and the JRI native library
 *            mn.work       new directory for the runs
 *            mn.fixtures   directory with expr_main.txt and expr_main.Rdata (made at test time)
 *            mn.testDir    the directory of this file (for fixture/)
 *            mn.fixture11  the issue 11 fixture directory (for feat_main.txt and tf_map.txt)
 *            mn.minerR     the real Miner.R
 *            mn.rscript    Rscript
 *            mn.classes    the compiled test classes (for Issue4165Launch)
 * Outputs: one directory per run under mn.work, valid-outputs/ with the result files of the
 *          clean runs, and on standard output one RUN line per run, one PASS or FAIL line per
 *          check, OBSERVED lines, and a summary line. Exit status 0 if every check passed,
 *          1 if a check failed, 2 if the tests could not run to the end.
 * Usage:   run by issue41_65_run_tests.sh.
 */

import DataMining.SampleBlocks;
import mathy.SimpleMatrix;

import java.io.File;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.StandardCopyOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.TreeMap;
import java.util.concurrent.TimeUnit;

public class Issue4165MakeNullRuns {

    static final String JAR = System.getProperty("mn.jar");
    static final String JRI_DIR = System.getProperty("mn.jriDir");
    static final File WORK = new File(System.getProperty("mn.work"));
    static final String FIXTURES = System.getProperty("mn.fixtures");
    static final String TEST_DIR = System.getProperty("mn.testDir");
    static final String FIXTURE11 = System.getProperty("mn.fixture11");
    static final String MINER_R = System.getProperty("mn.minerR");
    static final String RSCRIPT = System.getProperty("mn.rscript");
    static final String CLASSES = System.getProperty("mn.classes");

    /*A run takes about a second. A run that is still going after this long is stopped.*/
    static final int WAIT_SECONDS = 60;
    /*A size range narrower than 3 never leaves MakeNull's set-up and prints without end, so the
    output of a run is capped as well as its time.*/
    static final long MAX_OUTPUT_BYTES = 64L * 1024 * 1024;

    static final long SEED = 1234;
    static final int NSAMP = 4;
    /*gene sizes and experiment sizes 3 to 6: four by four cells, four samples each*/
    static final int CELLS = 16;
    static final int SAMPLES = CELLS * NSAMP;
    static final int LIMIT = 20;

    static final String INJECTED = "issue 41 and 65 injected scoring error";
    static final String INJECTED_SUMMARY = "issue 41 and 65 injected summary error";
    static final String ENDED = "MAKENULL TEST EXIT HOOK engine=present alive=false";
    static final String HEADER = "criterion\tgenes\texperiments\tredraws_block_failure\tredraws_undefined\tshare_dropped\tfirst_R_error";
    /*what the exit hook of Issue4165Launch prints when R was never started*/
    static final String NO_ENGINE = "MAKENULL TEST EXIT HOOK engine=absent";
    static final String CALL_MSER = "Critp.final(Ic,Jc,nullMeanData,nullMSEData,nullRegData,nullBinaryData,nullKendData,nullCorData,nullEucData,nullSpearData,nullInteractData,useNull=c(FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE),ECindex=1,ERegindex=-1,KendARCind=-1,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=2,RegARCind=-1,BinaryARCind=-1,InterI=FALSE,Invert=1,meanOnly=0,useAbs=c(0,0,0),frxnsign=F)";
    static final String CALL_FEMR = "Critp.final(Ic,Jc,nullMeanData,nullMSEData,nullRegData,nullBinaryData,nullKendData,nullCorData,nullEucData,nullSpearData,nullInteractData,useNull=c(FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE),ECindex=-1,ERegindex=2,KendARCind=-1,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=-1,RegARCind=2,BinaryARCind=-1,InterI=FALSE,Invert=0,meanOnly=0,useAbs=c(0,0,0),frxnsign=F)";
    /*The arguments of the evaluations of MSER and of FEMR as the R methods file records them:
    every scalar argument that selects the criterion, as name=value. An evaluation belongs to
    a criterion when its record is this text, field for field.*/
    static final String ARGS_MSER = "ECindex=1,ERegindex=-1,KendARCind=-1,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=2,RegARCind=-1,BinaryARCind=-1,InterI=FALSE,Invert=1,meanOnly=0";
    static final String ARGS_FEMR = "ECindex=-1,ERegindex=2,KendARCind=-1,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=-1,RegARCind=2,BinaryARCind=-1,InterI=FALSE,Invert=0,meanOnly=0";
    static final String CALL_INTER = "Critp.final(Ic,Jc,nullMeanData,nullMSEData,nullRegData,nullBinaryData,nullKendData,nullCorData,nullEucData,nullSpearData,nullInteractData,useNull=c(FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE),ECindex=-1,ERegindex=-1,KendARCind=-1,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=-1,RegARCind=-1,BinaryARCind=-1,InterI=TRUE,Invert=0,meanOnly=0,useAbs=c(0,0,0),frxnsign=F)";

    /*The slot of the raw criteria, counted from 0, that each criterion of the tests fills.*/
    static final Map<String, Integer> SLOT = new LinkedHashMap<String, Integer>();

    static {
        for (String c : new String[]{"MEAN", "MEDRMEAN", "MEDCMEAN", "MEANnonull", "MEDRMEANnonull", "MEDCMEANnonull"}) SLOT.put(c, 0);
        for (String c : new String[]{"MSER", "MSE", "MSEC", "MADR"}) SLOT.put(c, 1);
        for (String c : new String[]{"FEMR", "FEMC"}) SLOT.put(c, 2);
        for (String c : new String[]{"KENDALLR", "KENDALLC"}) SLOT.put(c, 3);
        for (String c : new String[]{"CORR", "CORC"}) SLOT.put(c, 4);
        for (String c : new String[]{"EUCR", "EUCC"}) SLOT.put(c, 5);
        for (String c : new String[]{"SPEARMAN", "SPEARMANR", "SPEARMANC"}) SLOT.put(c, 6);
        SLOT.put("inter", 7);
        //the methods file gives zero in every slot for a Binary criterion (issue 103), and the
        //value is the sum of the slots, so its values are compared with one of the zeros
        SLOT.put("BinaryR", 0);
    }

    static int pass = 0, fail = 0;
    /*every run of MakeNull, in the order the runs were made*/
    static final List<Run> RUNS = new ArrayList<Run>();
    /*sha256 of the input files, taken before the first run*/
    static Map<String, String> INPUTS;
    static final PrintStream OUT = System.out;

    /*One recorded evaluation of Critp.final.*/
    static class Call {
        int n;
        int[] genes, exps;
        String what;
        double[] first, second;
        boolean sameSeed;
        String message;
        /*the scalar arguments of the call that select the criterion*/
        String args = "";

        String block() {
            return ids(genes) + "/" + ids(exps);
        }

        String cell() {
            return genes.length + "x" + exps.length;
        }

        /*whether the result of this evaluation is one MakeNull has to accept as a score: the
        real result, a stand-in result, an integer result, or a real result with NaN in a slot
        that does not enter the combined value*/
        boolean scored() {
            return what.equals("real") || what.equals("stub") || what.equals("int") || what.equals("nanother");
        }
    }

    /*One run of MakeNull and what it left.*/
    static class Run {
        String name;
        File dir;
        String[] crits;
        boolean chunked;
        /*the abs setting as the names of the tables and of the report carry it*/
        String abs = "000";
        boolean endedByItself;
        String stopped = "";
        int exit = -1;
        List<String> out = new ArrayList<String>(), err = new ArrayList<String>();
        List<Call> calls = new ArrayList<Call>();
        /*every file under the run directory when the run ended, by its path from there*/
        List<String> inventory = new ArrayList<String>();

        /*the output prefix: the part of -out after the last slash*/
        String outPrefix = "null";
        /*whether the name of its report has been checked*/
        boolean nameChecked;
        /*the samples for a cell the run was started with*/
        int nsamp = NSAMP;
        /*every file and directory under the run directory just before the process started,
        after the test had set the run up; a directory ends in a slash*/
        List<String> before = new ArrayList<String>();
        /*the same when the run had ended*/
        List<String> after = new ArrayList<String>();

        /*what the run added to its directory, files and directories, apart from its two logs
        and the record of the evaluations*/
        List<String> added() {
            List<String> l = new ArrayList<String>(after);
            l.removeAll(before);
            l.removeAll(Arrays.asList("stdout.log", "stderr.log", "calls.tsv"));
            return l;
        }

        /*the files under the run directory whose name ends in .part and that were not there
        before the run: what the test itself put in the way is not counted*/
        List<String> parts() {
            List<String> l = new ArrayList<String>();
            for (String f : after) if (f.endsWith(".part") && !before.contains(f)) l.add(f);
            return l;
        }

        String prefix(String crit) {
            //a special criterion has no abs setting in the names of its files, on both paths (issue 76)
            return (isSpecial(crit) ? outPrefix + "_expr_" : outPrefix + "_abs" + abs + "_expr_") + crit + "_";
        }

        File table(String crit, String kind) {
            return new File(dir, "tables/" + prefix(crit) + kind + "_" + SEED + ".txt");
        }

        File vals(String crit) {
            return new File(dir, "tables/" + outPrefix + "_" + crit + "_vals.txt");
        }

        File top(String crit) {
            return new File(dir, "tables_top/" + (isSpecial(crit) ? outPrefix + "_expr_" : outPrefix + "__abs" + abs + "_expr_") + crit + "_" + SEED + "_top1.txt");
        }

        /*where the name rule puts the report of this run*/
        File report() {
            return new File(dir, "tables_out/" + reportName(outPrefix, abs, crits, SEED));
        }

        /*the report the run wrote, whatever its name: the one file in its _out directory whose
        name holds _redraws_; null when there is none or more than one. The content of a
        report is read from here, so that a jar that names its report by another rule is
        judged by what its report says; the name has its own check (reportNamed).*/
        File wrote() {
            File found = null;
            for (String f : filesIn("tables_out"))
                if (f.contains("_redraws_")) {
                    if (found != null) return null;
                    found = new File(dir, f);
                }
            return found;
        }

        /*the files of the run apart from the report it wrote*/
        List<String> filesBesideReport() {
            List<String> l = files();
            File w = wrote();
            if (w != null) l.remove("tables_out/" + w.getName());
            return l;
        }

        List<String> failureLines() {
            List<String> l = new ArrayList<String>();
            for (String s : err) if (s.startsWith("MAK FAILED")) l.add(s);
            return l;
        }

        /*the files the run left anywhere under its directory, apart from its two logs and
        the record of the evaluations, which the test set up*/
        List<String> files() {
            List<String> l = new ArrayList<String>(inventory);
            l.removeAll(Arrays.asList("stdout.log", "stderr.log", "calls.tsv"));
            return l;
        }

        List<String> filesIn(String d) {
            List<String> l = new ArrayList<String>();
            for (String f : files()) if (f.startsWith(d + "/")) l.add(f);
            return l;
        }
    }

    /*What a run is started with.*/
    static class Spec {
        String name, crits;
        boolean chunked, outIsFile;
        int nsamp = NSAMP, gmin = 3, gmax = 6, emin = 3, emax = 6;
        String abs = "000", prefix = "null";
        List<String> env = new ArrayList<String>(), args = new ArrayList<String>();
        /*options of the standard command to replace or, with a null value, to leave out*/
        List<String[]> replaced = new ArrayList<String[]>();
        /*when set: the whole argument list of MakeNull, in place of the standard command*/
        String[] rawArgs;
        /*what the test does in the run directory before the process starts*/
        List<Setup> setups = new ArrayList<Setup>();

        Spec(String name, String crits) {
            this.name = name;
            this.crits = crits;
        }

        Spec chunked() {
            chunked = true;
            return this;
        }

        Spec inject(String mode, String when) {
            env.add("MAKENULL_TEST_INJECT=" + mode);
            env.add("MAKENULL_TEST_WHEN=" + when);
            return this;
        }

        /*a second rule; where both choose an evaluation the first wins*/
        Spec injectB(String mode, String when) {
            env.add("MAKENULL_TEST_INJECT_B=" + mode);
            env.add("MAKENULL_TEST_WHEN_B=" + when);
            return this;
        }

        Spec samples(int n) {
            nsamp = n;
            return this;
        }

        Spec genes(int min, int max) {
            gmin = min;
            gmax = max;
            return this;
        }

        /*-abs T: the tables and the report then carry abs111 in their names*/
        Spec absolute() {
            args.add("-abs");
            args.add("T");
            abs = "111";
            return this;
        }

        Spec slot(int fromOne) {
            env.add("MAKENULL_TEST_SLOT=" + fromOne);
            return this;
        }

        Spec env(String pair) {
            env.add(pair);
            return this;
        }

        Spec arg(String flag, String value) {
            args.add(flag);
            args.add(value);
            return this;
        }

        /*the output prefix, which every file name of the run starts with*/
        Spec prefix(String p) {
            prefix = p;
            return this;
        }

        /*the place of the _out directory is taken by a file*/
        Spec outIsFile() {
            outIsFile = true;
            return this;
        }

        Spec exps(int min, int max) {
            emin = min;
            emax = max;
            return this;
        }

        /*Gives an option of the standard command another value, or leaves it out when the
        value is null. {dir} in a value stands for the run directory.*/
        Spec replace(String flag, String value) {
            replaced.add(new String[]{flag, value});
            return this;
        }

        /*the whole argument list; {dir} stands for the run directory*/
        Spec raw(String... all) {
            rawArgs = all;
            return this;
        }

        Spec setup(Setup s) {
            setups.add(s);
            return this;
        }

        /*a directory at a path under the run directory, where the run is to write a file*/
        Spec directoryAt(final String path) {
            return setup(new Setup() {
                public void run(File dir) throws Exception {
                    if (!new File(dir, path).mkdirs()) throw new IllegalStateException("cannot create " + path);
                }
            });
        }
    }

    interface Setup {
        void run(File dir) throws Exception;
    }

    interface Test {
        /*null when the check holds, otherwise what was found*/
        String run() throws Exception;
    }

    static void check(Run r, String what, Test t) {
        String found;
        try {
            found = t.run();
        } catch (Throwable e) {
            found = "the check could not be made: " + e;
        }
        //the name of a check does not depend on where the tests are run
        if (found == null) {
            pass++;
            OUT.println("PASS " + r.name + ": " + portable(what));
        } else {
            fail++;
            OUT.println("FAIL " + r.name + ": " + portable(what) + " [" + portable(found).replace('\n', ' ').replace('\t', ' ') + "]");
        }
    }

    /*A text with the directories of this test run written as words, so that the lines of two
    test runs can be compared: the work directory, the two fixture directories and the
    directory of the tests.*/
    static String portable(String s) {
        return s.replace(WORK.getPath(), "WORK").replace(FIXTURES, "FIXTURES").replace(FIXTURE11, "FIXTURE11").replace(TEST_DIR, "TESTS");
    }

    public static void main(String[] args) {
        try {
            if (!WORK.mkdirs() && !WORK.isDirectory())
                throw new IllegalStateException("cannot create " + WORK);
            tests();
            OUT.println("ISSUE41_65 MAKENULL RUNS SUMMARY pass=" + pass + " fail=" + fail);
            System.exit(fail == 0 ? 0 : 1);
        } catch (Throwable e) {
            OUT.println("ISSUE41_65 MAKENULL RUNS ERROR " + e);
            e.printStackTrace(OUT);
            System.exit(2);
        }
    }

    static void tests() throws Exception {
        INPUTS = inputs();
        seedRule();
        seedSpread();
        nameRule();

        OUT.println("== clean runs ==");
        final Run cleanU = run(new Spec("clean-unchunked", "MSER"));
        cleanUnchunked(cleanU);
        observeBaseline(cleanU);
        keep(cleanU);

        final Run cleanC = run(new Spec("clean-chunked", "MSER").chunked());
        cleanChunked(cleanC, SAMPLES);
        //a chunked table holds what its name says, computed from the samples of its own cell
        tablesAreDirect(cleanC);
        keep(cleanC);

        final Run cleanTwo = run(new Spec("clean-unchunked-two-criteria", "MSER_FEMR"));
        cleanUnchunked(cleanTwo);
        keep(cleanTwo);

        final Run cleanZero = run(new Spec("clean-unchunked-zero-scores", "KENDALLC"));
        cleanUnchunked(cleanZero);
        check(cleanZero, "a score of exactly zero is a score: it is in the values file and was not drawn again", new Test() {
            public String run() throws Exception {
                int zeros = 0, samples = 0;
                for (List<Call> s : allSamples(cleanZero)) {
                    samples++;
                    if (accepted(s) != null && accepted(s).second[SLOT.get("KENDALLC")] == 0) zeros++;
                }
                int inFile = 0;
                for (List<Double> l : values(cleanZero, "KENDALLC").values()) for (double d : l) if (d == 0) inFile++;
                if (zeros == 0) return "no sample of this run has a score of zero";
                if (samples != SAMPLES) return samples + " samples";
                return zeros == inFile ? null : zeros + " samples scored zero, " + inFile + " zeros in the values file";
            }
        });
        keep(cleanZero);

        final Run cleanMean = run(new Spec("clean-unchunked-mean-first", "MEAN"));
        cleanUnchunked(cleanMean);
        keep(cleanMean);

        //the other criteria R scores on the fixture, each in a chunked run of its own
        List<Run> single = new ArrayList<Run>(Arrays.asList(cleanU, cleanC, cleanZero, cleanMean));
        for (String crit : new String[]{"MSE", "MSEC", "MADR", "KENDALLR", "FEMR", "FEMC", "CORR", "CORC", "EUCR", "EUCC", "MEDRMEAN", "MEDCMEAN", "SPEARMAN", "SPEARMANR", "SPEARMANC"}) {
            Run one = run(new Spec("clean-chunked-" + crit, crit).chunked());
            cleanChunked(one, SAMPLES);
            keep(one);
            single.add(one);
        }
        observeSlots(single);

        //In a chunked run every criterion is sampled at the largest gene size (issue 100). Before,
        //only the first was: the flag that ends the gene loop was not reset between criteria,
        //so the second criterion had 48 samples, not 64, and the last column of its tables
        //stayed 0. The run records what the jar does.
        final Run chunkedTwo = run(new Spec("clean-chunked-two-criteria", "MSER_FEMR").chunked());
        cleanChunked(chunkedTwo, 2 * SAMPLES);
        observeChunkedSecond(chunkedTwo);
        keep(chunkedTwo);

        for (final boolean chunked : new boolean[]{false, true}) {
            Spec s = new Spec("clean-" + (chunked ? "chunked" : "unchunked") + "-feat", "feat").arg("-infeat", FIXTURE11 + "/feat_main.txt");
            final Run feat = run(chunked ? s.chunked() : s);
            endsWith(feat, 0);
            check(feat, "the feature criterion asks R for no score", new Test() {
                public String run() {
                    return feat.calls.isEmpty() ? null : feat.calls.size() + " evaluations";
                }
            });
            check(feat, "it writes its tables, and its median table holds no zero", new Test() {
                public String run() throws Exception {
                    File f = feat.table("feat", "median");
                    String text = read(f);
                    if (text.trim().length() == 0) return "empty";
                    for (String line : text.split("\n"))
                        for (String v : line.split("\t")) if (v.equals("0.0")) return "a zero in " + f.getName();
                    return null;
                }
            });
            reportIs(feat, "ok", new String[0]);
            noFailureLine(feat);
            keep(feat);
        }

        OUT.println("== one failed or undefined score, drawn again ==");
        final Run errU = run(new Spec("error-once-unchunked", "MSER").inject("error", "blocks:7"));
        redrawOnce(errU, cleanU, "block failure");
        observeOutcome(errU);
        final Run errC = run(new Spec("error-once-chunked", "MSER").chunked().inject("error", "blocks:7"));
        redrawOnce(errC, cleanC, "block failure");
        observeOutcome(errC);
        final Run nanU = run(new Spec("nan-once-unchunked", "MSER").inject("nan", "blocks:7").slot(2));
        redrawOnce(nanU, cleanU, "undefined");
        observeOutcome(nanU);
        final Run nanC = run(new Spec("nan-once-chunked", "MSER").chunked().inject("nan", "blocks:7").slot(2));
        redrawOnce(nanC, cleanC, "undefined");
        observeOutcome(nanC);

        //MEAN first in an unchunked run. Its value was a sum without weights until issue 148; it
        //is weighted now, as on the chunked path. The plain sum is tested with BinaryR below.
        final Run nanMean = run(new Spec("nan-once-unchunked-MEAN", "MEAN").inject("nan", "blocks:7").slot(1));
        redrawOnce(nanMean, cleanMean, "undefined");

        final Run again = run(new Spec("error-once-unchunked-again", "MSER").inject("error", "blocks:7"));
        check(again, "the same run with the same seed gives the same tables, values, ranking, report and evaluations", new Test() {
            public String run() throws Exception {
                if (!again.endedByItself || again.exit != 0) return ending(again);
                if (!again.files().equals(errU.files())) return again.files() + " against " + errU.files();
                if (again.wrote() == null) return "no report";
                for (String f : again.files())
                    if (!read(new File(again.dir, f)).equals(read(new File(errU.dir, f)))) return f + " differs";
                return read(new File(again.dir, "calls.tsv")).equals(read(new File(errU.dir, "calls.tsv"))) ? null : "the evaluations differ";
            }
        });

        final Run errTwo = run(new Spec("error-once-two-criteria", "MSER_FEMR").inject("error", "blocks:7"));
        endsWith(errTwo, 0);
        reportIs(errTwo, "ok", new String[]{"MSER\t" + size(at(cleanTwo, 6)) + "\t1\t0\t*" + INJECTED});
        check(errTwo, "the block drawn again for the first criterion is not handed to the second: its 64 samples are those of the clean run", new Test() {
            public String run() {
                List<List<Call>> here = byCriterion(errTwo), clean = byCriterion(cleanTwo);
                if (here.size() != 2 || clean.size() != 2) return here.size() + " and " + clean.size() + " criteria";
                List<List<Call>> first = samples(here.get(0)), second = samples(here.get(1)), cleanSecond = samples(clean.get(1));
                if (second.size() != SAMPLES || cleanSecond.size() != SAMPLES) return second.size() + " and " + cleanSecond.size() + " samples of the second criterion";
                for (int a = 0; a < SAMPLES; a++) {
                    if (second.get(a).size() != 1) return "sample " + a + " of the second criterion has " + second.get(a).size() + " evaluations";
                    if (!second.get(a).get(0).block().equals(cleanSecond.get(a).get(0).block()))
                        return "sample " + a + " of the second criterion: " + second.get(a).get(0).block() + " against " + cleanSecond.get(a).get(0).block();
                }
                Call redrawn = first.size() > 6 ? accepted(first.get(6)) : null;
                if (redrawn == null || first.get(6).size() != 2) return "the first criterion has no redraw for its seventh sample";
                return second.get(6).get(0).block().equals(redrawn.block()) ? "the second criterion scored the redrawn block" : null;
            }
        });
        valuesAreScored(errTwo);

        final Run debug = run(new Spec("error-once-debug", "MSER").inject("error", "blocks:7").arg("-debug", "T"));
        endsWith(debug, 0);
        check(debug, "with -debug the diagnostic dump evaluates the failed call once more: 66 evaluations, where a run without it makes 65", new Test() {
            public String run() {
                return debug.calls.size() == SAMPLES + 2 && errU.calls.size() == SAMPLES + 1 ? null : debug.calls.size() + " with -debug, " + errU.calls.size() + " without";
            }
        });
        reportIs(debug, "ok", new String[]{"MSER\t" + size(at(cleanU, 6)) + "\t1\t0\t*" + INJECTED});

        OUT.println("== the limit of 20 redraws for a cell ==");
        final Run twenty = run(new Spec("twenty-redraws-in-one-cell", "MSER").inject("error", "cells:3x3:20"));
        endsWith(twenty, 0);
        evaluations(twenty, SAMPLES + 20);
        reportIs(twenty, "ok", new String[]{"MSER\t3\t3\t20\t0\t*" + INJECTED});
        firstDrawsAreClean(twenty, cleanU);
        redrawsFollowTheRule(twenty);
        valuesAreScored(twenty);
        tablesAreDirect(twenty);
        noFailureLine(twenty);

        final Run eleven = run(new Spec("eleven-redraws-in-each-of-two-cells", "MSER").inject("nan", "cells:3x3:11,4x5:11").slot(2));
        endsWith(eleven, 0);
        evaluations(eleven, SAMPLES + 22);
        reportIs(eleven, "ok", new String[]{"MSER\t3\t3\t0\t11\tnone", "MSER\t4\t5\t0\t11\tnone"});
        firstDrawsAreClean(eleven, cleanU);
        redrawsFollowTheRule(eleven);
        valuesAreScored(eleven);
        tablesAreDirect(eleven);
        noFailureLine(eleven);

        //ten redraws for the first sample of a cell, ten for the second, and the third sample needs one more
        final Run across = run(new Spec("limit-counts-all-samples-of-a-cell", "MSER").inject("error", "calls:1-10,12-21,23"));
        failed(across, 23, "MakeNull, criterion MSER, genes 3, experiments 3, sample 2, redraws in the cell 20",
                "R returned no result, and the cell has had its 20 redraws", CALL_MSER, across.calls.isEmpty() ? "" : last(across).block(), INJECTED);
        reportIs(across, "failed", new String[]{"!MSER\t3\t3\t20\t0\t*" + INJECTED});
        leaves(across, new String[0], cleanU);

        OUT.println("== a score that always fails ends the run ==");
        for (boolean chunked : new boolean[]{false, true}) {
            String path = chunked ? "chunked" : "unchunked";
            Spec s = new Spec("error-always-" + path, "MSER").inject("error", "all");
            Run always = run(chunked ? s.chunked() : s);
            failed(always, LIMIT + 1, "MakeNull, criterion MSER, genes 3, experiments 3, sample 0, redraws in the cell 20",
                    "R returned no result, and the cell has had its 20 redraws", CALL_MSER, always.calls.isEmpty() ? "" : last(always).block(), INJECTED);
            reportIs(always, "failed", new String[]{"!MSER\t3\t3\t20\t0\t*" + INJECTED});
            leaves(always, new String[0], cleanU);
            redrawsFollowTheRule(always);
            observeOutcome(always);

            s = new Spec("nan-always-" + path, "MSER").inject("nan", "all").slot(2);
            Run nans = run(chunked ? s.chunked() : s);
            failed(nans, LIMIT + 1, "MakeNull, criterion MSER, genes 3, experiments 3, sample 0, redraws in the cell 20",
                    "the component expr_MSE is undefined (NaN), and the cell has had its 20 redraws", CALL_MSER, nans.calls.isEmpty() ? "" : last(nans).block(), null);
            reportIs(nans, "failed", new String[]{"!MSER\t3\t3\t0\t20\tnone"});
            leaves(nans, new String[0], cleanU);
            observeOutcome(nans);
        }

        final Run wrong = run(new Spec("wrong-length", "MSER").inject("length", "blocks:5"));
        failed(wrong, 5, "MakeNull, criterion MSER, genes " + at(cleanU, 4).genes.length + ", experiments " + at(cleanU, 4).exps.length + ", sample 0, redraws in the cell 0",
                "the first element of the R result has length 9 instead of 10", CALL_MSER, at(cleanU, 4).block(), null);
        reportIs(wrong, "failed", new String[0]);
        leaves(wrong, new String[0], cleanU);

        final Run second = run(new Spec("second-criterion-always-fails", "MSER_FEMR").inject("error", "args:" + ARGS_FEMR));
        failed(second, SAMPLES + LIMIT + 1, "MakeNull, criterion FEMR, genes 3, experiments 3, sample 0, redraws in the cell 20",
                "R returned no result, and the cell has had its 20 redraws", CALL_FEMR, second.calls.isEmpty() ? "" : last(second).block(), INJECTED);
        reportIs(second, "failed", new String[]{"!FEMR\t3\t3\t20\t0\t*" + INJECTED});
        //the control: on a jar that goes on after a failed score the run has as many evaluations as a clean one
        //An evaluation is one of MSER or of FEMR only when every recorded argument is that of the criterion.
        final int[] fired = new int[5];
        for (Call c : second.calls) {
            boolean error = c.what.equals("error");
            if (c.args.equals(ARGS_MSER)) {
                fired[0]++;
                if (error) fired[1]++;
            } else if (c.args.equals(ARGS_FEMR)) {
                fired[2]++;
                if (error) fired[3]++;
            } else fired[4]++;
        }
        check(second, "the injection fired: by the recorded arguments, compared field for field, every evaluation is one of MSER or one of FEMR, every one of FEMR raised the injected error, there was at least one of each, and none of MSER did", new Test() {
            public String run() {
                return fired[0] > 0 && fired[1] == 0 && fired[2] > 0 && fired[3] == fired[2] && fired[4] == 0 ? null
                        : "MSER " + fired[0] + " evaluations, " + fired[1] + " with the injected error; FEMR " + fired[2] + " evaluations, " + fired[3] + " with the injected error; other arguments " + fired[4];
            }
        });
        OUT.println("OBSERVED second-criterion-always-fails, by the recorded arguments: evaluations for MSER " + fired[0] + ", with the injected error " + fired[1] +
                "; evaluations for FEMR " + fired[2] + ", with the injected error " + fired[3] + "; evaluations with other arguments " + fired[4]);
        check(second, "the tables, the values file and the ranking file of the first criterion are those of a clean run, and the second criterion left none", new Test() {
            public String run() throws Exception {
                List<String> expected = new ArrayList<String>();
                for (String f : cleanTwo.files()) if (f.contains("MSER") && !f.startsWith("tables_out/")) expected.add(f);
                if (expected.size() != 6) return "the clean run left " + expected;
                List<String> here = second.filesBesideReport();
                if (!here.equals(expected)) return here.toString();
                for (String f : expected)
                    if (!read(new File(second.dir, f)).equals(read(new File(cleanTwo.dir, f)))) return f + " differs";
                return null;
            }
        });

        OUT.println("== a failed assign and a failed summary end the run at once ==");
        final Run lockIc = run(new Spec("assign-of-the-genes-fails", "MSER").env("MAKENULL_TEST_LOCK=Ic"));
        failed(lockIc, 0, "MakeNull, criterion MSER, genes 3, experiments 3, sample 0, redraws in the cell 0",
                "could not assign Ic in R", null, at(cleanU, 0).block(), null);
        reportIs(lockIc, "failed", new String[0]);
        leaves(lockIc, new String[0], cleanU);
        OUT.println("OBSERVED a locked variable makes Rengine.assign fail in a child run: " + ending(lockIc) + ", " + lockIc.calls.size() +
                " evaluations, values of Ic that R scored: " + icSeen(lockIc) + ", failure lines " + lockIc.failureLines().size());

        final Run lockNull = run(new Spec("clearing-the-regression-null-fails", "MSER").env("MAKENULL_TEST_LOCK=nullRegData"));
        failed(lockNull, 0, "MakeNull, criterion MSER, genes 3, experiments 3, sample 0, redraws in the cell 0",
                "R returned no result", "nullRegData <- NULL", at(cleanU, 0).block(), "cannot change value of locked binding for 'nullRegData'");
        leaves(lockNull, new String[0], cleanU);

        final Run lockJc = run(new Spec("assign-of-the-experiments-fails", "MSER").chunked().env("MAKENULL_TEST_LOCK=Jc"));
        failed(lockJc, 0, "MakeNull, criterion MSER, genes 3, experiments 3, sample 0, redraws in the cell 0",
                "could not assign Jc in R", null, at(cleanC, 0).block(), null);
        leaves(lockJc, new String[0], cleanC);

        final Run lockVals = run(new Spec("assign-of-the-values-fails", "MSER").env("MAKENULL_TEST_LOCK=vals"));
        failed(lockVals, SAMPLES, "MakeNull, criterion MSER, genes 3, experiments 3, sample none, redraws in the cell 0",
                "could not assign vals in R", null, null, null);
        reportIs(lockVals, "failed", new String[0]);
        leaves(lockVals, new String[]{"tables/null_MSER_vals.txt"}, cleanU);

        final Run median = run(new Spec("median-fails", "MSER").env("MAKENULL_TEST_SUMMARY=median:error"));
        failed(median, SAMPLES, "MakeNull, criterion MSER, genes 3, experiments 3, sample none, redraws in the cell 0",
                "R returned no result", "median(vals)", null, INJECTED_SUMMARY);
        reportIs(median, "failed", new String[0]);
        leaves(median, new String[]{"tables/null_MSER_vals.txt"}, cleanU);

        final Run iqr = run(new Spec("iqr-fails", "MSER").env("MAKENULL_TEST_SUMMARY=IQR:error"));
        failed(iqr, SAMPLES, "MakeNull, criterion MSER, genes 3, experiments 3, sample none, redraws in the cell 0",
                "R returned no result", "IQR(vals)", null, INJECTED_SUMMARY);
        reportIs(iqr, "failed", new String[0]);
        leaves(iqr, new String[]{"tables/null_MSER_vals.txt"}, cleanU);

        final Run iqrC = run(new Spec("iqr-fails-chunked", "MSER").chunked().env("MAKENULL_TEST_SUMMARY=IQR:error"));
        failed(iqrC, NSAMP, "MakeNull, criterion MSER, genes 3, experiments 3, sample none, redraws in the cell 0",
                "R returned no result", "IQR(vals)", null, INJECTED_SUMMARY);
        leaves(iqrC, new String[0], cleanC);

        OUT.println("== an R error that ends the run outside a scoring call, in a cell that had a redraw ==");
        //the first block is undefined and is drawn again; then the first summary of its cell fails
        final Run rowU = run(new Spec("summary-fails-in-a-cell-that-had-a-redraw", "MSER").inject("nan", "blocks:1").slot(2).env("MAKENULL_TEST_SUMMARY=median:error"));
        failed(rowU, SAMPLES + 1, "MakeNull, criterion MSER, genes 3, experiments 3, sample none, redraws in the cell 1",
                "R returned no result", "median(vals)", null, INJECTED_SUMMARY);
        reportIs(rowU, "failed", new String[]{"MSER\t3\t3\t0\t1\t*" + INJECTED_SUMMARY});
        check(rowU, "beside the report only the values file stays, which is written before the summaries", new Test() {
            public String run() {
                return rowU.filesBesideReport().equals(Collections.singletonList("tables/null_MSER_vals.txt")) ? null : rowU.filesBesideReport().toString();
            }
        });
        final Run rowC = run(new Spec("summary-fails-in-a-cell-that-had-a-redraw-chunked", "MSER").chunked().inject("nan", "blocks:1").slot(2).env("MAKENULL_TEST_SUMMARY=IQR:error"));
        failed(rowC, NSAMP + 1, "MakeNull, criterion MSER, genes 3, experiments 3, sample none, redraws in the cell 1",
                "R returned no result", "IQR(vals)", null, INJECTED_SUMMARY);
        reportIs(rowC, "failed", new String[]{"MSER\t3\t3\t0\t1\t*" + INJECTED_SUMMARY});
        leaves(rowC, new String[0], cleanC);
        //the redraw is in another cell than the one whose summary fails: the row of that cell keeps none
        final Run rowOther = run(new Spec("summary-fails-in-a-cell-that-had-no-redraw", "MSER").inject("nan", "blocks:7").slot(2).env("MAKENULL_TEST_SUMMARY=median:error"));
        failed(rowOther, SAMPLES + 1, "MakeNull, criterion MSER, genes 3, experiments 3, sample none, redraws in the cell 0",
                "R returned no result", "median(vals)", null, INJECTED_SUMMARY);
        reportIs(rowOther, "failed", new String[]{"MSER\t" + size(at(cleanU, 6)) + "\t0\t1\tnone"});
        check(rowOther, "the redraw was in another cell than the first, whose summary failed", new Test() {
            public String run() {
                return at(cleanU, 6).cell().equals("3x3") ? "the seventh block is in the cell 3x3" : null;
            }
        });
        //the first block is undefined and locks nullRegData; clearing it for the block drawn again fails
        final Run rowLock = run(new Spec("clearing-the-regression-null-fails-after-a-redraw", "MSER").inject("nanlock", "blocks:1").slot(2));
        failed(rowLock, 1, "MakeNull, criterion MSER, genes 3, experiments 3, sample 0, redraws in the cell 1",
                "R returned no result", "nullRegData <- NULL", "*", "cannot change value of locked binding for 'nullRegData'");
        reportIs(rowLock, "failed", new String[]{"!MSER\t3\t3\t0\t1\t*cannot change value of locked binding for 'nullRegData'"});
        leaves(rowLock, new String[0], cleanU);
        check(rowLock, "the block in the failure line is the one drawn again, of the same size, not the block that was rejected", new Test() {
            public String run() {
                if (rowLock.failureLines().isEmpty() || rowLock.calls.isEmpty()) return "no failure line or no evaluation";
                String line = rowLock.failureLines().get(0);
                Map<String, String> f = failureFields(line);
                if (f == null) return line;
                String block = f.get("block"), rejected = rowLock.calls.get(0).block();
                if (!block.matches("[0-9,]+/[0-9,]+")) return block;
                return !block.equals(rejected) && block.split("/")[0].split(",").length == 3 && block.split("/")[1].split(",").length == 3 ? null : block + ", rejected " + rejected;
            }
        });

        final Run iqrTwo = run(new Spec("iqr-returns-two-numbers", "MSER").env("MAKENULL_TEST_SUMMARY=IQR:two"));
        failed(iqrTwo, SAMPLES, "MakeNull, criterion MSER, genes 3, experiments 3, sample none, redraws in the cell 0",
                "R returned 2 values instead of one number", "IQR(vals)", null, null);
        leaves(iqrTwo, new String[]{"tables/null_MSER_vals.txt"}, cleanU);

        //The feature criterion without feature data used to throw a NullPointerException while
        //it scored its first block, which showed that any other exception ends the run the
        //same way. That input is now refused at start-up (issue 77), and no other input is
        //known that raises such an exception after start-up.
        final Run noFeat = run(new Spec("exception-while-scoring", "feat"));
        refused(noFeat, "the criterion feat needs a feature matrix, and there is no -infeat", "absent");

        OUT.println("== undefined components: the test follows the mask and the weighting of the value ==");
        //A label with nonull is passed by on the chunked path as on the unchunked one (issue 114,
        //and for the chunked path the decision made with issues 75 to 100): nothing is scored
        //for it and no table is written. Before, the chunked path ran these labels, and they
        //were the one way to the plain sum on that path: R was asked for the mean, the mask of
        //the value had no entry set, so the value was the plain sum, which skips a NaN.
        for (String label : new String[]{"MEANnonull", "MEDRMEANnonull", "MEDCMEANnonull"}) {
            final Run passed = run(new Spec("clean-chunked-" + label, label).chunked());
            endsWith(passed, 0);
            evaluations(passed, 0);
            check(passed, "a criterion with nonull in its label is passed by on the chunked path: no table and no ranking file", new Test() {
                public String run() {
                    return passed.filesBesideReport().isEmpty() ? null : passed.filesBesideReport().toString();
                }
            });
            reportIs(passed, "ok", new String[0], label);
            noFailureLine(passed);
        }
        //One redraw under the plain sum on the chunked path, with a label that is not passed by:
        //BinaryR. The mask of the value has no entry for the Binary criterion, so the value is
        //the plain sum, and a NaN in the slot of another component makes the score undefined.
        final Run cleanBinary = run(new Spec("clean-chunked-BinaryR", "BinaryR").chunked());
        cleanChunked(cleanBinary, SAMPLES);
        final Run nanBinary = run(new Spec("nan-once-chunked-BinaryR", "BinaryR").chunked().inject("nan", "blocks:7").slot(1));
        redrawOnce(nanBinary, cleanBinary, "undefined", "expr_MEAN", "NaN");
        //The plain sum on the chunked path when every block is undefined: the feature
        //criterion, whose mask has no entry set. A block of one gene has no pair of genes, so
        //its feature score is undefined, and every block of that size is.
        final Run featOneChunked = run(new Spec("feature-criterion-from-one-gene-chunked", "feat").chunked().genes(1, 4).arg("-infeat", FIXTURE11 + "/feat_main.txt"));
        failed(featOneChunked, 0, "MakeNull, criterion feat, genes 1, experiments 6, sample 0, redraws in the cell 20",
                "the component feat is undefined (NaN), and the cell has had its 20 redraws", null, "*", null);
        reportIs(featOneChunked, "failed", new String[]{"!feat\t1\t6\t0\t20\tnone"});

        //With the plain sum every slot is tested, also the TF slot, which a weighted value of an
        //expression criterion does not read. BinaryR is combined by the plain sum on both paths.
        final Run cleanBinaryU = run(new Spec("clean-unchunked-BinaryR", "BinaryR"));
        cleanUnchunked(cleanBinaryU);
        final Run plain = run(new Spec("nan-in-the-mean-slot-of-the-plain-sum", "BinaryR").inject("nan", "blocks:7").slot(1));
        redrawOnce(plain, cleanBinaryU, "undefined", "expr_MEAN", "NaN");
        final Run plainTF = run(new Spec("nan-in-the-TF-slot-of-the-plain-sum", "BinaryR").inject("nan", "blocks:7").slot(10));
        redrawOnce(plainTF, cleanBinaryU, "undefined", "minTF", "NaN");
        final Run plainTFChunked = run(new Spec("nan-in-the-TF-slot-of-the-plain-sum-chunked", "BinaryR").chunked().inject("nan", "blocks:7").slot(10));
        redrawOnce(plainTFChunked, cleanBinary, "undefined", "minTF", "NaN");

        //The weighted value of MEAN, first in an unchunked run, sums the seven expression slots,
        //so a NaN in the slot of another component makes it undefined too.
        final Run weightedMean = run(new Spec("nan-in-another-slot-of-the-weighted-sum-MEAN", "MEAN").inject("nan", "blocks:7").slot(2));
        redrawOnce(weightedMean, cleanMean, "undefined", "expr_MSE", "NaN");

        //The weighted value of MSER sums the seven expression slots, whatever its mask says.
        final Run weighted = run(new Spec("nan-in-another-slot-of-the-weighted-sum", "MSER").inject("nan", "blocks:7").slot(3));
        redrawOnce(weighted, cleanU, "undefined", "expr_FEM", "NaN");

        //It does not read the TF slot, so a NaN there does not make the score undefined.
        final Run unread = run(new Spec("nan-in-a-slot-the-weighted-value-does-not-read", "MSER").inject("nanother", "blocks:7").slot(10));
        endsWith(unread, 0);
        evaluations(unread, SAMPLES);
        reportIs(unread, "ok", new String[0]);
        check(unread, "the NaN is in a slot that does not enter the value: no redraw, and the tables, the values file and the ranking file are those of the clean run", new Test() {
            public String run() throws Exception {
                int fired = 0;
                for (Call c : unread.calls) if (c.what.equals("nanother") && Double.isNaN(c.second[9])) fired++;
                if (fired != 1) return fired + " evaluations with the NaN";
                List<String> here = unread.files(), expected = cleanU.files();
                if (!here.equals(expected)) return here.toString();
                for (String f : expected)
                    if (!f.startsWith("tables_out/") && !read(new File(unread.dir, f)).equals(read(new File(cleanU.dir, f)))) return f + " differs";
                return null;
            }
        });

        OUT.println("== a result of another shape ==");
        final String listShape = "R returned a list with a class or with dimensions instead of a plain list of two numeric vectors";
        final String partShape = "the first element of the R result has a class or dimensions instead of being a plain numeric vector";
        String[][] shapes = {{"null", "R returned NULL instead of a list of two numeric vectors"}, {"vector", "R returned REAL* instead of a list of two numeric vectors"},
                {"dataframe", listShape}, {"listdim", listShape}, {"listclass", listShape}, {"partdim", partShape}, {"partclass", partShape}};
        for (String[] shape : shapes) {
            Run r = run(new Spec("result-" + shape[0], "MSER").inject(shape[0], "blocks:5"));
            failed(r, 5, "MakeNull, criterion MSER, genes " + at(cleanU, 4).genes.length + ", experiments " + at(cleanU, 4).exps.length + ", sample 0, redraws in the cell 0",
                    shape[1], CALL_MSER, at(cleanU, 4).block(), null);
            reportIs(r, "failed", new String[0]);
            leaves(r, new String[0], cleanU);
        }
        //integer vectors are numbers: the block is scored with them
        final Run ints = run(new Spec("result-integer-vectors", "MSER").inject("int", "blocks:5").slot(2));
        endsWith(ints, 0);
        evaluations(ints, SAMPLES);
        reportIs(ints, "ok", new String[0]);
        valuesAreScored(ints);
        tablesAreDirect(ints);
        check(ints, "the integer 2 that R returned for the fifth block is in the values file", new Test() {
            public String run() throws Exception {
                for (List<Double> l : values(ints, "MSER").values()) if (l.contains(2.0)) return null;
                return "no value 2.0";
            }
        });
        final Run intNa = run(new Spec("result-integer-na", "MSER").inject("intna", "blocks:7").slot(2));
        redrawOnce(intNa, cleanU, "undefined", "expr_MSE", "NaN");
        final Run infinite = run(new Spec("result-infinite", "MSER").inject("inf", "blocks:7").slot(2));
        redrawOnce(infinite, cleanU, "undefined", "expr_MSE", "Infinity");

        OUT.println("== a summary that is not one finite plain number ==");
        final String attributed = "R returned a value with a class or with dimensions instead of one plain number";
        String[][] kinds = {{"na", "R returned an undefined value (NaN) instead of one finite number"}, {"nan", "R returned an undefined value (NaN) instead of one finite number"},
                {"inf", "R returned an undefined value (Infinity) instead of one finite number"}, {"intna", "R returned an undefined value (NaN) instead of one finite number"},
                {"matrix", attributed}, {"classed", attributed}};
        for (String fn : new String[]{"median", "IQR"})
            for (String[] kind : kinds)
                for (boolean chunked : new boolean[]{false, true}) {
                    Spec s = new Spec(fn.toLowerCase() + "-returns-" + kind[0] + (chunked ? "-chunked" : ""), "MSER").env("MAKENULL_TEST_SUMMARY=" + fn + ":" + kind[0]);
                    Run r = run(chunked ? s.chunked() : s);
                    failed(r, chunked ? NSAMP : SAMPLES, "MakeNull, criterion MSER, genes 3, experiments 3, sample none, redraws in the cell 0",
                            kind[1], fn + "(vals)", null, null);
                    leaves(r, chunked ? new String[0] : new String[]{"tables/null_MSER_vals.txt"}, chunked ? cleanC : cleanU);
                }

        OUT.println("== no sample, and one sample, for a cell ==");
        //Fewer than two samples for a cell are refused at start-up, on both paths (issue 108).
        //Before, with no sample the chunked path asked R for the median of nothing and the
        //unchunked path wrote no table and ended with exit 0; with one sample the run ended in
        //the mean pass, because one value has no standard deviation.
        final Run noSamples = run(new Spec("no-samples-chunked", "MSER").chunked().samples(0));
        refused(noSamples, "-nsamp 0: a cell needs at least 2 samples", "absent");
        final Run noSamplesU = run(new Spec("no-samples-unchunked", "MSER").samples(0));
        refused(noSamplesU, "-nsamp 0: a cell needs at least 2 samples", "absent");
        OUT.println("OBSERVED an unchunked run with no sample for a cell (-nsamp 0): " + ending(noSamplesU) + ", files " + noSamplesU.files() +
                ", first line of its report: " + (noSamplesU.wrote() != null ? read(noSamplesU.wrote()).split("\n")[0].replace('\t', ' ') : "no report") + ", failure lines " + noSamplesU.failureLines().size());
        final Run oneSample = run(new Spec("one-sample-unchunked", "MSER").samples(1));
        refused(oneSample, "-nsamp 1: a cell needs at least 2 samples", "absent");
        OUT.println("OBSERVED an unchunked run with one sample for a cell (-nsamp 1): " + ending(oneSample) + ", NaN in the table named sd: " + nanIn(oneSample.table("MSER", "sd")) +
                ", failure lines " + oneSample.failureLines().size());
        //the same on the chunked path, and for a criterion that R does not score
        final Run oneSampleC = run(new Spec("one-sample-chunked", "MSER").chunked().samples(1));
        refused(oneSampleC, "-nsamp 1: a cell needs at least 2 samples", "absent");
        final Run oneSampleFeat = run(new Spec("one-sample-unchunked-feat", "feat").samples(1).arg("-infeat", FIXTURE11 + "/feat_main.txt"));
        refused(oneSampleFeat, "-nsamp 1: a cell needs at least 2 samples", "absent");

        OUT.println("== the report: its name, and the first R error of a cell ==");
        final Run abs = run(new Spec("report-name-carries-abs", "MSER").absolute());
        endsWith(abs, 0);
        reportIs(abs, "ok", new String[0]);
        check(abs, "with -abs T the tables carry abs111 in their names and so does the report, so the report of a run with another abs setting is not overwritten", new Test() {
            public String run() {
                //the file itself, by a name written out here: the only file in the _out directory
                if (!abs.filesIn("tables_out").equals(Collections.singletonList("tables_out/null_abs111_redraws_MSER_" + SEED + ".txt"))) return abs.filesIn("tables_out").toString();
                return abs.files().contains("tables/null_abs111_expr_MSER_median_" + SEED + ".txt") ? null : abs.files().toString();
            }
        });
        final String[] thirty = new String[30];
        Arrays.fill(thirty, "MEDRMEAN");
        final Run longName = run(new Spec("report-name-of-thirty-criteria", String.join("_", thirty)));
        endsWith(longName, 0);
        reportIs(longName, "ok", new String[0]);
        check(longName, "a list of criteria that would make the name longer than 255 bytes is replaced by their number and a digest", new Test() {
            public String run() {
                String full = "null_abs000_redraws_" + String.join("-", thirty) + "_" + SEED + ".txt";
                String name = longName.report().getName();
                if (bytes(full) <= 255) return "the full name has " + bytes(full) + " bytes";
                if (!name.matches("null_abs000_redraws_30criteria-[0-9a-f]{16}_" + SEED + "\\.txt")) return name;
                return longName.files().contains("tables_out/" + name) && longName.filesIn("tables_out").size() == 1 ? null : longName.filesIn("tables_out").toString();
            }
        });
        //The prefix can make the name too long as well. Five criteria: the full name is the
        //prefix and 57 bytes, the name with the digest of the criteria the prefix and 51 bytes,
        //and the longest table name the prefix and 38 bytes.
        final String five = "MSER_MSEC_MEAN_MEDRMEAN_MEDCMEAN", fiveList = "MSER-MSEC-MEAN-MEDRMEAN-MEDCMEAN";
        final Run fits = run(new Spec("report-name-prefix-of-204-bytes", five).prefix(repeat("p", 204)));
        endsWith(fits, 0);
        reportIs(fits, "ok", new String[0]);
        check(fits, "with a prefix of 204 bytes and five criteria the name with the digest of the criteria has 255 bytes and is kept as it was: the whole prefix, the number of criteria and the digest of their list", new Test() {
            public String run() {
                String name = repeat("p", 204) + "_abs000_redraws_5criteria-" + sha16(fiveList) + "_" + SEED + ".txt";
                if (bytes(name) != 255) return "the name has " + bytes(name) + " bytes";
                return fits.filesIn("tables_out").equals(Collections.singletonList("tables_out/" + name)) ? null : fits.filesIn("tables_out").toString();
            }
        });
        final Run cut = run(new Spec("report-name-prefix-of-205-bytes", five).prefix(repeat("p", 205)));
        endsWith(cut, 0);
        reportIs(cut, "ok", new String[0]);
        noFailureLine(cut);
        check(cut, "with a prefix of 205 bytes that name would have 256 bytes: the prefix is cut to 204 bytes and the digest is taken over what was left out, the last byte of the prefix, a slash and the list of criteria; the name has 255 bytes", new Test() {
            public String run() {
                String name = repeat("p", 204) + "_abs000_redraws_5criteria-" + sha16("p/" + fiveList) + "_" + SEED + ".txt";
                if (bytes(name) != 255) return "the name has " + bytes(name) + " bytes";
                return cut.filesIn("tables_out").equals(Collections.singletonList("tables_out/" + name)) ? null : cut.filesIn("tables_out").toString();
            }
        });
        check(cut, "its tables, values files and ranking files are all written and are, file by file, those of the run with the shorter prefix", new Test() {
            public String run() throws Exception {
                List<String> here = cut.filesBesideReport(), there = fits.filesBesideReport();
                if (here.size() != 30 || there.size() != 30) return here.size() + " files against " + there.size();
                for (int a = 0; a < here.size(); a++) {
                    if (!here.get(a).equals(there.get(a).replace(repeat("p", 204), repeat("p", 205)))) return here.get(a) + " against " + there.get(a);
                    if (!read(new File(cut.dir, here.get(a))).equals(read(new File(fits.dir, there.get(a))))) return here.get(a) + " differs";
                }
                return null;
            }
        });
        //Two criteria and the longest prefix with which their tables can be written: 221 bytes
        //(222 before issue 40, which made the name of the scale table one byte longer).
        final Run longest = run(new Spec("report-name-longest-prefix-of-the-tables", "MSER_FEMR").prefix(repeat("q", 221)));
        endsWith(longest, 0);
        reportIs(longest, "ok", new String[0]);
        noFailureLine(longest);
        check(longest, "with the longest prefix the tables take (their longest name has 255 bytes) the report is written under its full name, which has 255 bytes, and the tables, values files and ranking files are those of the clean run of the two criteria", new Test() {
            public String run() throws Exception {
                String name = repeat("q", 221) + "_abs000_redraws_MSER-FEMR_" + SEED + ".txt";
                if (bytes(name) != 255) return "the name has " + bytes(name) + " bytes";
                if (!longest.filesIn("tables_out").equals(Collections.singletonList("tables_out/" + name))) return longest.filesIn("tables_out").toString();
                List<String> here = longest.filesBesideReport(), there = cleanTwo.filesBesideReport();
                if (here.size() != 12 || there.size() != 12) return here.size() + " files against " + there.size();
                int most = 0;
                for (int a = 0; a < here.size(); a++) {
                    most = Math.max(most, bytes(new File(here.get(a)).getName()));
                    if (!here.get(a).equals(there.get(a).replace("/null_", "/" + repeat("q", 221) + "_"))) return here.get(a) + " against " + there.get(a);
                    if (!read(new File(longest.dir, here.get(a))).equals(read(new File(cleanTwo.dir, there.get(a))))) return here.get(a) + " differs";
                }
                return most == 255 ? null : "the longest name has " + most + " bytes";
            }
        });
        //A prefix of characters of two bytes after one of one byte: 219 bytes, three criteria. The
        //204 bytes left for the prefix end inside a character, so the cut is one byte earlier.
        final String wide = "x" + repeat("\u00e9", 109);
        final Run wideRun = run(new Spec("report-name-prefix-cut-between-characters", "MSER_FEMR_MSEC").prefix(wide));
        endsWith(wideRun, 0);
        reportIs(wideRun, "ok", new String[0]);
        check(wideRun, "a prefix is cut between two characters, not inside one: of x and 109 characters of two bytes, x and 101 of them stay, and the name has 254 bytes", new Test() {
            public String run() {
                String name = "x" + repeat("\u00e9", 101) + "_abs000_redraws_3criteria-" + sha16(repeat("\u00e9", 8) + "/MSER-FEMR-MSEC") + "_" + SEED + ".txt";
                if (bytes(name) != 254) return "the name has " + bytes(name) + " bytes";
                return wideRun.filesIn("tables_out").equals(Collections.singletonList("tables_out/" + name)) && wideRun.filesBesideReport().size() == 18 ? null
                        : wideRun.filesIn("tables_out").size() + " files in the _out directory, " + wideRun.filesBesideReport().size() + " others";
            }
        });
        //One byte more than the tables take. MakeNull used to go on without the tables it could
        //not write; since issue 77 such a prefix is refused at start-up. The two lines record
        //what the jar under test does; the checks are in the issue 77 tests.
        final Run tooLong = run(new Spec("prefix-too-long-for-the-tables", "MSER").prefix(repeat("r", 222)));
        OUT.println("OBSERVED a prefix of 222 bytes, one more than the table named halfIQR of MSER can take: " + ending(tooLong) +
                ", files beside the report " + tooLong.filesBesideReport().size() + " (a clean run: " + cleanU.filesBesideReport().size() + "), first line of its report: " +
                (tooLong.wrote() != null ? read(tooLong.wrote()).split("\n")[0].replace('\t', ' ') : "no report") + ", failure lines " + tooLong.failureLines().size());
        //The same with two criteria: two of their twelve result files cannot be written.
        final Run tooLongTwo = run(new Spec("prefix-too-long-for-the-tables-of-two-criteria", "MSER_FEMR").prefix(repeat("r", 222)));
        OUT.println("OBSERVED a prefix of 222 bytes with the two criteria MSER and FEMR, one more than their tables named halfIQR can take: " + ending(tooLongTwo) +
                ", files beside the report " + tooLongTwo.filesBesideReport().size() + " (a clean run: " + cleanTwo.filesBesideReport().size() + "), first line of its report: " +
                (tooLongTwo.wrote() != null ? read(tooLongTwo.wrote()).split("\n")[0].replace('\t', ' ') : "no report") + ", failure lines " + tooLongTwo.failureLines().size());
        //twenty undefined scores in a cell, then an R error on the attempt that ends the run
        final Run firstError = run(new Spec("first-r-error-on-the-attempt-that-ends-the-run", "MSER").inject("nan", "calls:1-20").slot(2).injectB("error", "calls:21"));
        failed(firstError, LIMIT + 1, "MakeNull, criterion MSER, genes 3, experiments 3, sample 0, redraws in the cell 20",
                "R returned no result, and the cell has had its 20 redraws", CALL_MSER, firstError.calls.isEmpty() ? "" : last(firstError).block(), INJECTED);
        reportIs(firstError, "failed", new String[]{"!MSER\t3\t3\t0\t20\t*" + INJECTED});

        OUT.println("== the TF criterion, and the feature criterion from one gene ==");
        for (final boolean chunked : new boolean[]{false, true}) {
            Spec s = new Spec("clean-" + (chunked ? "chunked" : "unchunked") + "-maxtf", "MAXTF").arg("-inTF", FIXTURE11 + "/tf_map.txt").arg("-genes", FIXTURES + "/expr_main_geneids.txt");
            final Run tf = run(chunked ? s.chunked() : s);
            endsWith(tf, 0);
            check(tf, "the TF criterion, with a TF map and gene labels, asks R for no score and writes tables of finite values that are not zero", new Test() {
                public String run() throws Exception {
                    if (!tf.calls.isEmpty()) return tf.calls.size() + " evaluations";
                    for (String kind : new String[]{"median", "halfIQR"}) {
                        String text = read(tf.table("MAXTF", kind));
                        if (text.trim().length() == 0) return "empty";
                        if (text.contains("NaN") || text.contains("Infinity")) return "an undefined value in " + tf.table("MAXTF", kind).getName();
                    }
                    for (String line : read(tf.table("MAXTF", "median")).split("\n"))
                        for (String v : line.split("\t")) if (v.equals("0.0")) return "a zero in the median table";
                    return null;
                }
            });
            //A TF map that matches no gene label gives 1.0 for every block, which the check above would accept.
            check(tf, "the TF map was used: the TF value of the ranked block is the one computed here from the TF map and the gene labels and is not 1.0", new Test() {
                public String run() throws Exception {
                    String[] lines = read(tf.top("MAXTF")).split("\n");
                    if (lines.length < 2) return "no ranked block";
                    List<String> names = Arrays.asList(lines[0].split("\t"));
                    String[] f = lines[1].split("\t");
                    String genes = f[names.indexOf("block_id")].split("/")[0], has = f[names.indexOf("TF_crit")];
                    double direct = tfValue(ints(genes));
                    if (!close(direct, Double.parseDouble(has)) || Double.parseDouble(has) == 1.0 || !has.equals(f[names.indexOf("full_crit")]))
                        return "the ranking file has TF_crit " + has + " and full_crit " + f[names.indexOf("full_crit")] + " for the genes " + genes + ", computed here " + direct;
                    return null;
                }
            });
            //The values of the samples are on disk for the unchunked run only: the chunked path
            //writes no values file.
            if (!chunked)
                check(tf, "the values in the values file, one for each sample, are not all the same and none is 1.0", new Test() {
                    public String run() throws Exception {
                        java.util.TreeSet<Double> values = new java.util.TreeSet<Double>();
                        int all = 0;
                        for (String line : read(tf.vals("MAXTF")).split("\n"))
                            for (String v : line.trim().split("\t")) {
                                values.add(Double.parseDouble(v));
                                all++;
                            }
                        return all == CELLS && values.size() >= 2 && !values.contains(1.0) ? null : all + " values: " + values;
                    }
                });
            reportIs(tf, "ok", new String[0]);
            noFailureLine(tf);
            keep(tf);
        }
        //A block of one gene has no pair of genes, so its feature score is undefined: every block of that size is.
        final Run featOne = run(new Spec("feature-criterion-from-one-gene", "feat").genes(1, 4).arg("-infeat", FIXTURE11 + "/feat_main.txt"));
        failed(featOne, 0, "MakeNull, criterion feat, genes 1, experiments 6, sample 0, redraws in the cell 20",
                "the component feat is undefined (NaN), and the cell has had its 20 redraws", null, "*", null);
        reportIs(featOne, "failed", new String[]{"!feat\t1\t6\t0\t20\tnone"});
        leaves(featOne, new String[0], cleanU);
        OUT.println("OBSERVED the feature criterion with gene sizes from 1: " + ending(featOne) + ", the row of its median table: " +
                (featOne.table("feat", "median").isFile() ? read(featOne.table("feat", "median")).split("\n")[1].replace('\t', ' ') : "no table") + ", failure lines " + featOne.failureLines().size());

        OUT.println("== the report cannot be written ==");
        //A directory sits where the report goes. (A file in the place of the _out directory,
        //which these two runs used before, is now refused at start-up.) The report is a file
        //the run owes, so a run with no other failure ends with exit 3, not 1 (issue 77).
        final String reportInTheWay = "tables_out/" + reportName("null", "000", new String[]{"MSER"}, SEED);
        final Run noReport = run(new Spec("report-cannot-be-written", "MSER").directoryAt(reportInTheWay));
        //Since issue 54 the failure line is the one line of the failure on standard error: it
        //says report=unwritable, and why is on standard output.
        check(noReport, "a run that cannot write its report ends by itself with exit 3 and one failure line that names the report and ends in start=none and report=unwritable; why is on standard output once, and nothing else is on standard error", new Test() {
            public String run() {
                if (!noReport.endedByItself || noReport.exit != 3) return ending(noReport);
                int said = 0;
                for (String s : noReport.out) if (s.startsWith("MakeNull could not write its redraw report: ")) said++;
                for (String s : noReport.err) if (!s.startsWith("WARNING: ") && !s.startsWith("MAK FAILED") && s.length() > 0) return "on standard error: " + s;
                if (said != 1 || noReport.failureLines().size() != 1) return said + " lines about the report on standard output, " + noReport.failureLines().size() + " failure lines";
                String line = noReport.failureLines().get(0);
                Map<String, String> f = failureFields(line);
                return f != null && "none".equals(f.get("start")) && "unwritable".equals(f.get("report")) && f.get("exit").equals("3") && f.get("sequence").equals("none")
                        && f.get("stage").equals("MakeNull, criterion none, genes none, experiments none, sample none, redraws in the cell none")
                        && f.get("reason").startsWith("could not write the redraw report: java.io.IOException: ") && f.get("reason").contains(reportInTheWay)
                        && f.get("call").equals("none") && f.get("block").equals("none") && f.get("R error").equals("none") ? null : line;
            }
        });
        check(noReport, "the directory in the way is still there and empty, and no temporary file stays", new Test() {
            public String run() {
                File d = new File(noReport.dir, reportInTheWay);
                if (!d.isDirectory() || d.list().length != 0) return "the directory is gone or not empty";
                return noReport.parts().isEmpty() ? null : noReport.parts().toString();
            }
        });
        check(noReport, "standard output holds the report once, with the outcome failed, and never with the outcome ok", new Test() {
            public String run() {
                int heads = 0, failedLines = 0, okLines = 0;
                for (String s : noReport.out) {
                    if (s.equals("MakeNull redraw report")) heads++;
                    if (s.equals("outcome\tfailed")) failedLines++;
                    if (s.equals("outcome\tok")) okLines++;
                }
                return heads == 1 && failedLines == 1 && okLines == 0 ? null : heads + " reports, " + failedLines + " with failed, " + okLines + " with ok";
            }
        });
        check(noReport, "its tables were complete before the report was due: they are those of the clean run", new Test() {
            public String run() throws Exception {
                List<String> here = noReport.files();
                List<String> expected = cleanU.filesBesideReport();
                if (!here.equals(expected)) return here.toString();
                for (String f : expected)
                    if (!read(new File(noReport.dir, f)).equals(read(new File(cleanU.dir, f)))) return f + " differs";
                return null;
            }
        });

        final Run noReportFailed = run(new Spec("failed-run-whose-report-cannot-be-written", "MSER").inject("error", "all").directoryAt(reportInTheWay));
        failed(noReportFailed, LIMIT + 1, "MakeNull, criterion MSER, genes 3, experiments 3, sample 0, redraws in the cell 20",
                "R returned no result, and the cell has had its 20 redraws", CALL_MSER, noReportFailed.calls.isEmpty() ? "" : last(noReportFailed).block(), INJECTED,
                "MakeNull could not write its redraw report: ");

        OUT.println("== the interaction criterion ==");
        //no interaction data can be handed to MakeNull, so its real call fails for every block
        final Run inter = run(new Spec("interaction-real-call", "inter"));
        check(inter, "every evaluation of the real call raises an R error of its own, so the criterion cannot be scored on any block", new Test() {
            public String run() {
                if (inter.calls.isEmpty()) return "no evaluation";
                for (Call c : inter.calls) if (!c.what.equals("rerror")) return "evaluation " + c.n + " is " + c.what;
                return null;
            }
        });
        check(inter, "the run ends by itself with exit 1 after 21 evaluations, with one failure line that names the criterion and holds R's text", new Test() {
            public String run() {
                if (!inter.endedByItself || inter.exit != 1) return ending(inter);
                if (inter.calls.size() != LIMIT + 1) return inter.calls.size() + " evaluations";
                if (inter.failureLines().size() != 1) return inter.failureLines().size() + " failure lines";
                String line = inter.failureLines().get(0);
                Map<String, String> f = failureFields(line);
                return f != null && f.get("exit").equals("1") && f.get("sequence").equals("none")
                        && f.get("stage").equals("MakeNull, criterion inter, genes 3, experiments 6, sample 0, redraws in the cell 20")
                        && f.get("reason").equals("R returned no result, and the cell has had its 20 redraws") && f.get("call").equals(CALL_INTER)
                        && f.get("block").equals(last(inter).block()) && f.get("R error").startsWith("Error in ") && f.get("R error").length() > "Error in ".length() ? null : line;
            }
        });
        leaves(inter, new String[0], cleanU);

        final Run stub = run(new Spec("interaction-stand-in-result", "inter").inject("stub", "calls:0").slot(8));
        endsWith(stub, 0);
        evaluations(stub, CELLS);
        check(stub, "the values file holds exactly the interaction components R returned", new Test() {
            public String run() throws Exception {
                List<Double> expected = new ArrayList<Double>();
                for (Call c : stub.calls) if (c.scored()) expected.add(c.second[SLOT.get("inter")]);
                List<Double> found = new ArrayList<Double>();
                for (String v : read(stub.vals("inter")).trim().split("\\s+")) found.add(Double.parseDouble(v));
                Collections.sort(expected);
                Collections.sort(found);
                return expected.equals(found) && expected.size() == CELLS ? null : found + " against " + expected;
            }
        });
        reportIs(stub, "ok", new String[0]);

        final Run stubNan = run(new Spec("interaction-undefined-once", "inter").inject("stub", "calls:3").slot(8));
        endsWith(stubNan, 0);
        evaluations(stubNan, CELLS + 1);
        reportIs(stubNan, "ok", new String[]{"inter\t3\t6\t0\t1\tnone"});
        check(stubNan, "the values file holds the components of the blocks that were scored, and nothing for the undefined one", new Test() {
            public String run() throws Exception {
                List<Double> expected = new ArrayList<Double>();
                for (Call c : stubNan.calls) if (c.scored()) expected.add(c.second[SLOT.get("inter")]);
                List<Double> found = new ArrayList<Double>();
                for (String v : read(stubNan.vals("inter")).trim().split("\\s+")) found.add(Double.parseDouble(v));
                Collections.sort(expected);
                Collections.sort(found);
                return expected.equals(found) && expected.size() == CELLS ? null : found + " against " + expected;
            }
        });

        //The name of a report is checked where its content is. The other runs that left a file in
        //their _out directory get the same check here, so that every report has it.
        OUT.println("== the name of the report of every other run that wrote one ==");
        for (Run r : new ArrayList<Run>(RUNS))
            if (!r.nameChecked && !r.filesIn("tables_out").isEmpty()) reportNamed(r);

        Run all = new Run();
        all.name = "all-runs";
        check(all, "after every run the input files are what they were before the first: the matrix, the Rdata file, the gene labels, the feature matrix, the TF map, the R methods file, Miner.R and the jar", new Test() {
            public String run() throws Exception {
                Map<String, String> now = inputs();
                return now.equals(INPUTS) && now.size() == 8 ? null : now + " against " + INPUTS;
            }
        });
    }

    /*The seed rule of the second stream, as MakeNull has it.*/
    static void seedRule() {
        Run rule = new Run();
        rule.name = "seed-rule";
        check(rule, "MakeNull seeds the redraw stream of a sample by the documented rule; at the sizes the pipelines use (2 to 50, 100 samples) and at the ends of the range (0, 1, 65534 and 65535 in each field) no two samples of a criterion share a seed in the 48 bits java.util.Random uses; and the streams of the 100 samples of a cell do not start alike", new Test() {
            public String run() throws Exception {
                java.lang.reflect.Method m = Class.forName("DataMining.MakeNull").getDeclaredMethod("redrawSeed", long.class, String.class, int.class, int.class, int.class);
                m.setAccessible(true);
                java.util.HashSet<Long> seen = new java.util.HashSet<Long>();
                long mask = (1L << 48) - 1;
                for (int genes = 2; genes <= 50; genes++)
                    for (int exps = 2; exps <= 50; exps++)
                        for (int ns = 0; ns < 100; ns++) {
                            long s = (Long) m.invoke(null, SEED, "MSER", genes, exps, ns);
                            if (s != ruleSeed(SEED, "MSER", genes, exps, ns)) return "genes " + genes + ", experiments " + exps + ", sample " + ns + ": " + s;
                            if (!seen.add(s & mask)) return "genes " + genes + ", experiments " + exps + ", sample " + ns + " shares its seed with an earlier sample";
                        }
                //the ends of the range for which the rule promises distinct seeds
                int[] ends = {0, 1, 65534, 65535};
                int more = 0;
                for (int genes : ends)
                    for (int exps : ends)
                        for (int ns : ends) {
                            long s = (Long) m.invoke(null, SEED, "MSER", genes, exps, ns);
                            if (s != ruleSeed(SEED, "MSER", genes, exps, ns)) return "genes " + genes + ", experiments " + exps + ", sample " + ns + ": " + s;
                            if (!seen.add(s & mask)) return "genes " + genes + ", experiments " + exps + ", sample " + ns + " shares its seed with another sample";
                            more++;
                        }
                if (seen.size() != 49 * 49 * 100 + more) return seen.size() + " seeds";
                //the first numbers of java.util.Random are nearly the same for seeds that differ in the lowest bits only
                java.util.HashSet<Integer> hundredths = new java.util.HashSet<Integer>(), sixteenths = new java.util.HashSet<Integer>();
                for (int ns = 0; ns < 100; ns++) {
                    long s = (Long) m.invoke(null, SEED, "MSER", 4, 5, ns);
                    hundredths.add((int) (new Random(s).nextDouble() * 100));
                    sixteenths.add(new Random(s).nextInt(16));
                }
                if (hundredths.size() < 40 || sixteenths.size() < 12)
                    return "the first numbers of the 100 streams of one cell fall into " + hundredths.size() + " of 100 intervals and take " + sixteenths.size() + " of 16 values";
                if (((Long) m.invoke(null, SEED, "FEMR", 3, 3, 0)).equals((Long) m.invoke(null, SEED, "MSER", 3, 3, 0))) return "two criteria share a seed";
                if (((Long) m.invoke(null, SEED + 1, "MSER", 3, 3, 0)).equals((Long) m.invoke(null, SEED, "MSER", 3, 3, 0))) return "two run seeds give the same seed";
                return seen.size() == 49 * 49 * 100 + 64 ? null : seen.size() + " seeds";
            }
        });
    }

    /*The spread of the redraw streams, tested without the formula: only MakeNull's own seeds
    and java.util.Random are used. The first gene of a block is drawn with nextInt(number of
    genes). Seeds that agree in their low bits give streams whose draws agree in their low
    bits, so for a row of streams that differ in one field only, the first draw and a later
    draw are taken for 96 and for 4000 genes and the values they take are counted.*/
    static void seedSpread() {
        Run rule = new Run();
        rule.name = "seed-rule";
        final String[] fields = {"the gene size (2 to 50, 5 experiments, sample 0)", "the experiment size (5 genes, 2 to 50, sample 0)", "the sample number (5 genes, 5 experiments, 0 to 48)",
                "the run seed (" + SEED + " to " + (SEED + 48) + ", 5 genes, 5 experiments, sample 0)", "the criterion label (49 labels whose hash codes follow each other: MSE and one more character, 5 genes, 5 experiments, sample 0)"};
        for (int field = 0; field < fields.length; field++) {
            final int which = field;
            check(rule, "the redraw streams of samples that differ in " + fields[field] + " alone do not run in step: their first and their tenth draw are spread", new Test() {
                public String run() throws Exception {
                    java.lang.reflect.Method m = Class.forName("DataMining.MakeNull").getDeclaredMethod("redrawSeed", long.class, String.class, int.class, int.class, int.class);
                    m.setAccessible(true);
                    //of 49 streams: the values the draw takes among 96 genes, and its remainder modulo 32 among 4000 genes
                    java.util.HashSet<Integer> first96 = new java.util.HashSet<Integer>(), tenth96 = new java.util.HashSet<Integer>(),
                            first32 = new java.util.HashSet<Integer>(), tenth32 = new java.util.HashSet<Integer>();
                    for (int a = 0; a < 49; a++) {
                        long s = (Long) m.invoke(null, which == 3 ? SEED + a : SEED, which == 4 ? "MSE" + (char) ('0' + a) : "MSER", which == 0 ? a + 2 : 5, which == 1 ? a + 2 : 5, which == 2 ? a : 0);
                        Random r96 = new Random(s), r4000 = new Random(s);
                        first96.add(r96.nextInt(96));
                        first32.add(r4000.nextInt(4000) % 32);
                        for (int d = 0; d < 8; d++) {
                            r96.nextInt(96);
                            r4000.nextInt(4000);
                        }
                        tenth96.add(r96.nextInt(96));
                        tenth32.add(r4000.nextInt(4000) % 32);
                    }
                    //49 independent draws take about 38 of 96 values and about 25 of 32
                    String found = "of 96 values the first draw takes " + first96.size() + " and the tenth " + tenth96.size() +
                            "; of 32 remainders the first draw takes " + first32.size() + " and the tenth " + tenth32.size();
                    return first96.size() >= 28 && tenth96.size() >= 28 && first32.size() >= 18 && tenth32.size() >= 18 ? null : found;
                }
            });
        }
    }

    /*The name rule of the report over many prefixes, asked of MakeNull itself. The runs with
    long prefixes show what a file system takes; these checks cover the lengths and the
    characters between them. A jar from before the rule was one method has nothing to ask
    and fails here for that reason alone.*/
    static void nameRule() {
        Run rule = new Run();
        rule.name = "report-name-rule";
        final String[] one = {"MSER"}, five = {"MSER", "MSEC", "MEAN", "MEDRMEAN", "MEDCMEAN"}, thirty = new String[30];
        Arrays.fill(thirty, "MEDRMEAN");
        check(rule, "for prefixes of 0 to 300 bytes, one, five and thirty criteria, both abs settings and two seeds the name has at most 255 bytes, is the one the rule written in the tests gives, and is the name of the head reviewed before wherever that fitted", new Test() {
            public String run() throws Exception {
                java.lang.reflect.Method m = nameMethod();
                if (m == null) return NO_NAME_METHOD;
                int cut = 0, all = 0;
                for (int n = 0; n <= 300; n++)
                    for (String[] crits : new String[][]{one, five, thirty})
                        for (String abs : new String[]{"000", "111"})
                            for (long seed : new long[]{SEED, Long.MIN_VALUE}) {
                                String prefix = repeat("p", n), name = (String) m.invoke(null, prefix, abs, crits, seed);
                                String what = n + " bytes, " + crits.length + " criteria, abs " + abs + ", seed " + seed + ": ";
                                if (bytes(name) > 255) return what + bytes(name) + " bytes";
                                if (!name.equals(reportName(prefix, abs, crits, seed))) return what + name;
                                String before = reportNameBefore(prefix, abs, crits, seed);
                                if (bytes(before) <= 255 && !name.equals(before)) return what + name + " was " + before;
                                if (bytes(before) > 255) cut++;
                                all++;
                            }
                //the prefix is cut in some of the cases and kept in others
                return cut > 500 && all - cut > 500 ? null : cut + " of " + all + " names with a cut prefix";
            }
        });
        check(rule, "a prefix of characters of two, three or four bytes is cut between characters: the name has at most 255 bytes, is valid text, starts with a part of the prefix that ends between two characters, and one more character would not have fitted", new Test() {
            public String run() throws Exception {
                java.lang.reflect.Method m = nameMethod();
                if (m == null) return NO_NAME_METHOD;
                int cut = 0;
                for (String unit : new String[]{"\u00e9", "\u4e2d", "\ud83d\ude00"})
                    for (String lead : new String[]{"", "a", "ab", "abc"})
                        for (int n = 1; n <= 130; n++) {
                            String prefix = lead + repeat(unit, n), name = (String) m.invoke(null, prefix, "000", five, SEED);
                            String what = lead.length() + " and " + n + " characters of " + bytes(unit) + " bytes: ";
                            if (bytes(name) > 255) return what + bytes(name) + " bytes";
                            if (!new String(name.getBytes(StandardCharsets.UTF_8), StandardCharsets.UTF_8).equals(name) || name.indexOf('?') != -1) return what + "not valid text";
                            if (!name.equals(reportName(prefix, "000", five, SEED))) return what + name;
                            String head = name.substring(0, name.indexOf("_abs000_redraws_"));
                            if (!prefix.startsWith(head) || (head.length() - lead.length()) % unit.length() != 0 && head.length() >= lead.length()) return what + "the kept part is " + head.length() + " long";
                            if (head.length() < prefix.length()) {
                                cut++;
                                int next = bytes(prefix.substring(head.length(), head.length() + (head.length() < lead.length() ? 1 : unit.length())));
                                if (bytes(name) + next <= 255) return what + bytes(name) + " bytes, and " + next + " more would have fitted";
                            }
                        }
                return cut > 100 ? null : cut + " names with a cut prefix";
            }
        });
        check(rule, "two runs get different names when they differ in the part of the prefix that is cut off, in the criteria, in the abs setting or in the seed, and a cut name differs from that of a run whose whole prefix is the part that was kept", new Test() {
            public String run() throws Exception {
                java.lang.reflect.Method m = nameMethod();
                if (m == null) return NO_NAME_METHOD;
                String base = repeat("p", 250);
                java.util.LinkedHashSet<String> names = new java.util.LinkedHashSet<String>();
                names.add((String) m.invoke(null, base + "a", "000", five, SEED));
                names.add((String) m.invoke(null, base + "b", "000", five, SEED));
                names.add((String) m.invoke(null, base, "000", five, SEED));
                names.add((String) m.invoke(null, repeat("p", 204), "000", five, SEED));
                names.add((String) m.invoke(null, base + "a", "111", five, SEED));
                names.add((String) m.invoke(null, base + "a", "000", five, SEED + 1));
                names.add((String) m.invoke(null, base + "a", "000", new String[]{"MSER", "MSEC", "MEAN", "MEDRMEAN", "MEDCMEANnonull"}, SEED));
                for (String name : names) if (bytes(name) > 255) return bytes(name) + " bytes";
                return names.size() == 7 ? null : names.size() + " different names of 7";
            }
        });
        check(rule, "the slash keeps the cut part of the prefix and the list of criteria apart: two runs whose cut part and list, written one after the other, are the same characters get different names", new Test() {
            public String run() throws Exception {
                java.lang.reflect.Method m = nameMethod();
                if (m == null) return NO_NAME_METHOD;
                //both names keep the same 204 bytes of the prefix, and both have five criteria
                String base = repeat("p", 250), longer = base + "MSER-";
                String[] list = {"MSEC", "MEAN", "MEDRMEAN", "MEDCMEAN", "FEMR"}, listWithStart = {"MSER-MSEC", "MEAN", "MEDRMEAN", "MEDCMEAN", "FEMR"};
                if (!(longer.substring(204) + String.join("-", list)).equals(base.substring(204) + String.join("-", listWithStart))) return "the pair is not one that only the slash tells apart";
                String one = (String) m.invoke(null, longer, "000", list, SEED), other = (String) m.invoke(null, base, "000", listWithStart, SEED);
                if (!one.startsWith(repeat("p", 204) + "_abs000_redraws_5criteria-") || !other.startsWith(repeat("p", 204) + "_abs000_redraws_5criteria-")) return one + " and " + other;
                if (!one.equals(repeat("p", 204) + "_abs000_redraws_5criteria-" + sha16(longer.substring(204) + "/" + String.join("-", list)) + "_" + SEED + ".txt")) return one;
                //without the slash the two digests would be taken over the same text
                if (!sha16(longer.substring(204) + String.join("-", list)).equals(sha16(base.substring(204) + String.join("-", listWithStart)))) return "the digests without a slash differ";
                return one.equals(other) ? "both runs get " + one : null;
            }
        });
    }

    static final String NO_NAME_METHOD = "this jar has no MakeNull.reportName(prefix, abs, labels, seed) that could be asked";

    static java.lang.reflect.Method nameMethod() throws Exception {
        try {
            java.lang.reflect.Method m = Class.forName("DataMining.MakeNull").getDeclaredMethod("reportName", String.class, String.class, String[].class, long.class);
            m.setAccessible(true);
            return m;
        } catch (NoSuchMethodException e) {
            return null;
        }
    }

    // ---------------------------------------------------------------- groups of checks

    /*A clean unchunked run of criteria that R scores.*/
    static void cleanUnchunked(final Run r) {
        endsWith(r, 0);
        evaluations(r, r.crits.length * SAMPLES);
        valuesAreScored(r);
        tablesAreDirect(r);
        reportIs(r, "ok", new String[0]);
        noFailureLine(r);
    }

    /*A clean chunked run: its evaluations, its files and its report. The values of its tables
    are checked in ../issue75_chunked_tables.*/
    static void cleanChunked(final Run r, int expected) {
        endsWith(r, 0);
        evaluations(r, expected);
        check(r, "it writes the four tables of each criterion", new Test() {
            public String run() {
                List<String> expected = new ArrayList<String>();
                for (String c : r.crits)
                    for (String kind : new String[]{"halfIQR", "mean", "median", "sd"}) expected.add("tables/" + r.table(c, kind).getName());
                Collections.sort(expected);
                return r.filesIn("tables").equals(expected) ? null : r.filesIn("tables").toString();
            }
        });
        reportIs(r, "ok", new String[0]);
        noFailureLine(r);
    }

    static void redrawOnce(Run r, Run clean, String kind) {
        redrawOnce(r, clean, kind, r.crits[0].equals("MEAN") ? "expr_MEAN" : "expr_MSE", "NaN");
    }

    /*The seventh block fails or is undefined, however often it is asked for; the run goes on
    with another block. component and value are those of the reason for an undefined score.*/
    static void redrawOnce(final Run r, final Run clean, final String kind, final String component, final String value) {
        final String crit = r.crits[0];
        endsWith(r, 0);
        evaluations(r, SAMPLES + 1);
        final Call bad = at(clean, 6);
        reportIs(r, "ok", new String[]{crit + "\t" + size(bad) + "\t" +
                (kind.equals("undefined") ? "0\t1\tnone" : "1\t0\t*" + INJECTED)});
        check(r, "standard output names the redraw and holds the text of the report", new Test() {
            public String run() throws Exception {
                String line = "MakeNull redraw 1 in the cell: criterion " + crit + ", genes " + bad.genes.length + ", experiments " + bad.exps.length +
                        ", sample " + sampleOf(clean, 6) + ": " + (kind.equals("undefined") ? "the component " + component + " is undefined (" + value + ")" : "R returned no result");
                if (!r.out.contains(line)) return "no line: " + line;
                if (r.wrote() == null) return "no report";
                return String.join("\n", r.out).contains("MakeNull redraw report\n" + read(r.wrote()).trim()) ? null : "the report text is not on standard output";
            }
        });
        firstDrawsAreClean(r, clean);
        check(r, "the block scored for that sample is another block of the same size", new Test() {
            public String run() {
                List<List<Call>> samples = allSamples(r);
                if (samples.size() <= 6) return samples.size() + " samples";
                List<Call> seventh = samples.get(6);
                if (seventh.size() != 2) return "the seventh sample has " + seventh.size() + " evaluations";
                Call failedCall = seventh.get(0), next = seventh.get(1);
                if (failedCall.scored() || !next.scored()) return "its evaluations are " + failedCall.what + " and " + next.what;
                if (!failedCall.cell().equals(next.cell())) return next.cell() + " after " + failedCall.cell();
                return failedCall.block().equals(next.block()) ? "the same block was evaluated again: " + next.block() : null;
            }
        });
        redrawsFollowTheRule(r);
        if (!r.chunked) {
            valuesAreScored(r);
            tablesAreDirect(r);
        }
        check(r, "the block in the ranking file is one that was scored", new Test() {
            public String run() throws Exception {
                String[] lines = read(r.top(crit)).split("\n");
                if (lines.length != 2) return lines.length + " lines";
                String id = lines[1].split("\t")[2];
                for (Call c : r.calls) if (c.scored() && sortedBlock(c).equals(id)) return null;
                return id;
            }
        });
        noFailureLine(r);
    }

    static void endsWith(final Run r, final int exit) {
        check(r, "the run ends by itself with exit " + exit, new Test() {
            public String run() {
                return r.endedByItself && r.exit == exit ? null : ending(r);
            }
        });
    }

    static void evaluations(final Run r, final int n) {
        check(r, "R is asked for " + n + " scores: one evaluation for each attempt", new Test() {
            public String run() {
                return r.calls.size() == n ? null : r.calls.size() + " evaluations";
            }
        });
    }

    static void noFailureLine(final Run r) {
        check(r, "standard error holds no failure line and nothing a clean run does not print", new Test() {
            public String run() {
                for (String s : r.err) if (!s.startsWith("WARNING: ") && s.length() > 0) return s;
                return null;
            }
        });
    }

    static void reportIs(final Run r, final String outcome, final String[] rows) {
        reportIs(r, outcome, rows, "none");
    }

    /*The share of the draws of a cell that were dropped, as the report has it: the redraws
    over the samples for a cell plus the redraws, with four decimal places.*/
    static String share(int redraws, int nsamp) {
        return String.format(java.util.Locale.ROOT, "%.4f", (double) redraws / (double) (nsamp + redraws));
    }

    /*The lines of the report with the settings of the run (issue 149), between the criteria
    that were passed by and the column names. The tests of that issue check their values.*/
    static final java.util.regex.Pattern SETTINGS = java.util.regex.Pattern.compile("table_form\t1\ncriteria\t[^\t\n]+\ngene_sizes\t[0-9]+(,[0-9]+)*\nexperiment_sizes\t[0-9]+(,[0-9]+)*\n"
            + "abs\t[01],[01],[01]\nfrxnsign\t(true|false)\npath\t(un)?chunked\n(sha256_-(source|intxt|inR|infeat|inTF|genes)\t[0-9a-f]{64}\n){3,6}");

    /*The lines of a report without those of the settings; null when it does not have them, in
    their order and in their place.*/
    static String[] withoutSettings(String text) {
        int start = text.indexOf("\ntable_form\t") + 1, end = text.indexOf("\n" + HEADER + "\n") + 1;
        if (start == 0 || end < start || !SETTINGS.matcher(text.substring(start, end)).matches()) return null;
        return (text.substring(0, start) + text.substring(end)).split("\n");
    }

    /*The report: the outcome, the samples for a cell, the criteria that were passed by, the
    settings of the run, the column names, and exactly the given rows. A row is given without its share of dropped
    draws, which is worked out here from its two counts and the samples of the run and is
    expected before the last column. A row given with ! in front is that of the cell in which
    a failed run stopped sampling, where the report says incomplete (issue 122). A row that has a * holds R's error text there: it starts
    with "Error" and ends with the text after the *. The report is the one the run wrote,
    whatever its name; its name is checked apart from its content.*/
    static void reportIs(final Run r, final String outcome, final String[] given, final String passedBy) {
        final String[] rows = new String[given.length];
        for (int a = 0; a < given.length; a++) {
            //a row given with ! in front is the cell in which a failed run stopped sampling:
            //it was not completed, and the report has the word incomplete in place of a share
            boolean stopped = given[a].startsWith("!");
            String[] f = given[a].substring(stopped ? 1 : 0).split("\t", 6);
            rows[a] = f[0] + "\t" + f[1] + "\t" + f[2] + "\t" + f[3] + "\t" + f[4] + "\t" + (stopped ? "incomplete" : share(Integer.parseInt(f[3]) + Integer.parseInt(f[4]), r.nsamp)) + "\t" + f[5];
        }
        check(r, "the report says " + outcome + ", " + r.nsamp + " samples for a cell and " + (passedBy.equals("none") ? "no criterion passed by" : "passed by: " + passedBy) + ", and holds " +
                (rows.length == 0 ? "no row" : rows.length + " row" + (rows.length == 1 ? "" : "s") + ": " + String.join(" | ", rows).replace('\t', ' ')), new Test() {
            public String run() throws Exception {
                if (r.wrote() == null) return "no report, or more than one, in the _out directory: " + r.filesIn("tables_out");
                String text = read(r.wrote());
                if (!text.endsWith("\n")) return "the last line is not ended";
                String[] lines = withoutSettings(text);
                if (lines == null || lines.length != rows.length + 4) return text;
                if (!lines[0].equals("outcome\t" + outcome) || !lines[1].equals("samples_per_cell\t" + r.nsamp) ||
                        !lines[2].equals("criteria_passed_by\t" + passedBy) || !lines[3].equals(HEADER)) return text;
                for (int a = 0; a < rows.length; a++) {
                    int star = rows[a].indexOf('*');
                    boolean same = star == -1 ? lines[a + 4].equals(rows[a])
                            : lines[a + 4].startsWith(rows[a].substring(0, star) + "Error") && lines[a + 4].endsWith(rows[a].substring(star + 1));
                    if (!same) return lines[a + 4];
                }
                return null;
            }
        });
        reportNamed(r);
    }

    /*A run that a check at start-up refuses: it ends by itself with exit 2 before any block is
    scored, with one failure line whose stage is the start-up and whose reason is the given
    text (a reason that ends in * is the start of the reason), and it writes nothing: no
    report, no other file, and no directory. engine says what the exit hook must report:
    "absent" when R was not started before the check, "ended" when it was.*/
    static void refused(final Run r, final String reason, final String engine) {
        check(r, "the run ends by itself with exit 2", new Test() {
            public String run() {
                return r.endedByItself && r.exit == 2 ? null : ending(r);
            }
        });
        check(r, "exactly one failure line on standard error, with the start-up as its stage and the reason: " + reason, new Test() {
            public String run() {
                if (r.failureLines().size() != 1) return r.failureLines().size() + " failure lines";
                String line = r.failureLines().get(0);
                Map<String, String> f = failureFields(line);
                if (f == null || !f.get("exit").equals("2") || !f.get("sequence").equals("none") || !f.get("stage").equals("MakeNull, start-up")) return line;
                if (!f.get("call").equals("none") || !f.get("block").equals("none") || !f.get("R error").equals("none")) return line;
                String has = f.get("reason");
                return (reason.endsWith("*") ? has.startsWith(reason.substring(0, reason.length() - 1)) : has.equals(reason)) ? null : line;
            }
        });
        check(r, "standard error holds nothing else that a clean run does not print", new Test() {
            public String run() {
                for (String s : r.err) if (!s.startsWith("WARNING: ") && !s.startsWith("MAK FAILED") && s.length() > 0) return s;
                return null;
            }
        });
        check(r, "no block is scored", new Test() {
            public String run() {
                return r.calls.isEmpty() ? null : r.calls.size() + " evaluations";
            }
        });
        check(r, "nothing is written: no report, no other file and no directory beside what the test had set up, and the inputs are unchanged", new Test() {
            public String run() throws Exception {
                if (!r.endedByItself) return ending(r);
                if (!r.added().isEmpty()) return r.added().toString();
                Map<String, String> now = inputs();
                return now.equals(INPUTS) ? null : "an input file changed: " + now + " against " + INPUTS;
            }
        });
        check(r, "the failure line ends in start=none and report=none: a refused run has no report", new Test() {
            public String run() {
                if (r.failureLines().isEmpty()) return "no line";
                Map<String, String> f = failureFields(r.failureLines().get(0));
                return f != null && "none".equals(f.get("start")) && "none".equals(f.get("report")) ? null : r.failureLines().get(0);
            }
        });
        check(r, engine.equals("absent") ? "R was not started" : "R is ended when the process exits", new Test() {
            public String run() {
                String want = engine.equals("absent") ? NO_ENGINE : ENDED;
                int n = 0;
                for (String s : r.out) if (s.equals(want)) n++;
                if (n == 1) return null;
                for (String s : r.out) if (s.startsWith("MAKENULL TEST EXIT HOOK")) return s;
                return "no line from the exit hook";
            }
        });
    }

    /*The name of the report, apart from what it says.*/
    static void reportNamed(final Run r) {
        r.nameChecked = true;
        check(r, "the report is the only file in the _out directory and has the name the rule gives: the prefix, the abs setting, the criteria and the seed", new Test() {
            public String run() {
                List<String> out = r.filesIn("tables_out");
                return out.equals(Collections.singletonList("tables_out/" + r.report().getName())) ? null : out.toString();
            }
        });
    }

    /*Every sample starts with the block the clean run drew for it, and a sample that needed no
    redraw has one evaluation.*/
    static void firstDrawsAreClean(final Run r, final Run clean) {
        check(r, "the blocks of the other samples are those of the clean run: each sample starts with the block drawn for it, and a redraw moves no other sample", new Test() {
            public String run() {
                List<List<Call>> samples = allSamples(r), cleanSamples = allSamples(clean);
                if (cleanSamples.size() != SAMPLES) return "the clean run has " + cleanSamples.size() + " samples";
                if (samples.size() != SAMPLES) return samples.size() + " samples with a score";
                for (int a = 0; a < SAMPLES; a++)
                    if (!samples.get(a).get(0).block().equals(cleanSamples.get(a).get(0).block()))
                        return "sample " + a + " starts with " + samples.get(a).get(0).block() + ", the clean run drew " + cleanSamples.get(a).get(0).block();
                return null;
            }
        });
    }

    /*The replacement blocks are those of the documented second stream: one Random for each
    sample, seeded from the run seed, the criterion label, the cell and the sample number, and
    going on across the redraws of that sample.*/
    static void redrawsFollowTheRule(final Run r) {
        check(r, "each block drawn again is the next one of the second stream of its sample, seeded by the documented rule", new Test() {
            public String run() throws Exception {
                //the classes of the jar print as they work
                System.setOut(new PrintStream(new java.io.ByteArrayOutputStream()));
                double[][] data;
                try {
                    data = new SimpleMatrix(FIXTURES + "/expr_main.txt").data;
                } finally {
                    System.setOut(OUT);
                }
                int redraws = 0;
                int[] inCell = new int[100];
                List<List<Call>> samples = allSamples(r);
                for (int a = 0; a < samples.size(); a++) {
                    List<Call> s = samples.get(a);
                    int genes = s.get(0).genes.length, exps = s.get(0).exps.length;
                    int ns = inCell[genes * 10 + exps]++;
                    if (s.size() == 1) continue;
                    long seed = ruleSeed(SEED, r.crits[0], genes, exps, ns);
                    PrintStream quiet = new PrintStream(new java.io.ByteArrayOutputStream());
                    System.setOut(quiet);
                    try {
                        SampleBlocks second = new SampleBlocks(0.1, 0.2, 0.2, data.length, data[0].length, new Random(seed), data, false);
                        for (int b = 1; b < s.size(); b++) {
                            int[][] block = null;
                            while (block == null || block[0] == null || block[1] == null) block = second.sampleRetInt(genes, exps, false);
                            redraws++;
                            String expected = ids(block[0]) + "/" + ids(block[1]);
                            if (!expected.equals(s.get(b).block()))
                                return "redraw " + b + " of sample " + ns + " in cell " + genes + "x" + exps + " is " + s.get(b).block() + ", the rule gives " + expected;
                        }
                    } finally {
                        System.setOut(OUT);
                    }
                }
                return redraws > 0 ? null : "the run has no redraw";
            }
        });
    }

    /*The values file of each criterion holds, cell by cell, exactly the components R returned
    for the blocks that were scored.*/
    static void valuesAreScored(final Run r) {
        check(r, "each value in the values file is the component R returned for a block that was scored, cell by cell", new Test() {
            public String run() throws Exception {
                List<List<Call>> byCrit = byCriterion(r);
                if (byCrit.size() != r.crits.length) return "evaluations for " + byCrit.size() + " criteria";
                for (int k = 0; k < r.crits.length; k++) {
                    Map<String, List<Double>> expected = scoredByCell(byCrit.get(k), SLOT.get(r.crits[k]));
                    Map<String, List<Double>> found = values(r, r.crits[k]);
                    if (expected.size() != CELLS) return r.crits[k] + ": scored blocks in " + expected.size() + " cells";
                    if (!expected.equals(found)) return r.crits[k] + ": the file holds " + found + ", R returned " + expected;
                }
                return null;
            }
        });
    }

    /*The median table and the table named halfIQR equal median() and half of IQR() of the components R
    returned, computed in R outside MAK.*/
    static void tablesAreDirect(final Run r) {
        check(r, "the median table equals median() and the table named halfIQR equals half of IQR() of those values, computed directly in R", new Test() {
            public String run() throws Exception {
                List<List<Call>> byCrit = byCriterion(r);
                if (byCrit.size() != r.crits.length) return "evaluations for " + byCrit.size() + " criteria";
                for (int k = 0; k < r.crits.length; k++) {
                    Map<String, double[]> direct = direct(r, r.crits[k], scoredByCell(byCrit.get(k), SLOT.get(r.crits[k])), 0);
                    Map<String, Double> median = table(r.table(r.crits[k], "median")), iqr = table(r.table(r.crits[k], "halfIQR"));
                    if (direct.size() != CELLS || median.size() != CELLS || iqr.size() != CELLS)
                        return r.crits[k] + ": " + direct.size() + " cells computed, " + median.size() + " and " + iqr.size() + " in the tables";
                    for (String cell : direct.keySet()) {
                        if (!same(direct.get(cell)[0], median.get(cell))) return r.crits[k] + " median of cell " + cell + ": " + median.get(cell) + ", R gives " + direct.get(cell)[0];
                        if (!same(direct.get(cell)[1] / 2, iqr.get(cell))) return r.crits[k] + " half the IQR of cell " + cell + ": " + iqr.get(cell) + ", R gives an IQR of " + direct.get(cell)[1];
                    }
                }
                return null;
            }
        });
    }

    static void failed(Run r, int evaluations, String stage, String reason, String call, String block, String rerror) {
        failed(r, evaluations, stage, reason, call, block, rerror, null);
    }

    /*The names of the fields a later version may add to the end of the failure line. They are
    read from the end of the line, so the R error keeps its own text.*/
    static final String[] LATER_FIELDS = {"report", "start"};

    /*The fields of a failure line, by name: exit, sequence, stage, reason, call, block and
    R error, and any of LATER_FIELDS that follows them. Every check reads the line through
    this method, so a field added to the end of the line changes no check. The block and the
    R error are looked for from the end, because a reason can hold any text. null when the
    line is not a failure line.*/
    static Map<String, String> failureFields(String line) {
        String head = "MAK FAILED exit=";
        if (line == null || !line.startsWith(head)) return null;
        Map<String, String> f = new LinkedHashMap<String, String>();
        String rest = line;
        boolean cut = true;
        while (cut) {
            cut = false;
            for (String key : LATER_FIELDS) {
                int at = rest.lastIndexOf("; " + key + "=");
                if (at != -1 && rest.indexOf("; ", at + 2) == -1 && rest.indexOf("; R error=") < at) {
                    f.put(key, rest.substring(at + key.length() + 3));
                    rest = rest.substring(0, at);
                    cut = true;
                }
            }
        }
        int is = rest.indexOf("; sequence="), it = rest.indexOf("; stage=", is + 1), ir = rest.indexOf("; reason=", it + 1);
        int ic = rest.indexOf("; call=", ir + 1), ib = rest.lastIndexOf("; block="), ie = rest.lastIndexOf("; R error=");
        if (is == -1 || it < is || ir < it || ic < ir || ib < ic || ie < ib) return null;
        f.put("exit", rest.substring(head.length(), is));
        f.put("sequence", rest.substring(is + 11, it));
        f.put("stage", rest.substring(it + 8, ir));
        f.put("reason", rest.substring(ir + 9, ic));
        f.put("call", rest.substring(ic + 7, ib));
        f.put("block", rest.substring(ib + 8, ie));
        f.put("R error", rest.substring(ie + 10));
        return f;
    }

    /*A run that fails: it ends by itself with exit 1 after the given number of evaluations,
    with one failure line in the fixed format. A reason that ends in * is the start of the
    reason, and a block given as * is any block. rerror null means the field reads none; otherwise the field starts with "Error"
    and ends with the given text. unwritable is null for a run that wrote its report, whose path
    the line then gives; for a run that could not write it, it is the start of the line with
    which standard output says why, and the line then reads report=unwritable.*/
    static void failed(final Run r, final int evaluations, final String stage, final String reason, final String call,
                       final String block, final String rerror, final String unwritable) {
        failed(1, r, evaluations, stage, reason, call, block, rerror, unwritable);
    }

    /*The same for a failure with another exit status: 3 for a file that could not be written.*/
    static void failed(final int code, final Run r, final int evaluations, final String stage, final String reason, final String call,
                       final String block, final String rerror, final String unwritable) {
        check(r, "the run ends by itself, inside the time allowed", new Test() {
            public String run() {
                return r.endedByItself ? null : ending(r);
            }
        });
        check(r, "exit status " + code, new Test() {
            public String run() {
                return r.endedByItself && r.exit == code ? null : ending(r);
            }
        });
        check(r, "it ends after exactly " + evaluations + " evaluation" + (evaluations == 1 ? "" : "s"), new Test() {
            public String run() {
                return r.calls.size() == evaluations ? null : r.calls.size() + " evaluations";
            }
        });
        check(r, "exactly one failure line on standard error", new Test() {
            public String run() {
                return r.failureLines().size() == 1 ? null : r.failureLines().size() + " lines";
            }
        });
        check(r, "the line names the criterion, the cell, the sample and the redraws in the stage field, and gives the reason, the R call as sent, the block and R's text", new Test() {
            public String run() {
                if (r.failureLines().isEmpty()) return "no line";
                String line = r.failureLines().get(0);
                Map<String, String> f = failureFields(line);
                if (f == null || !f.get("exit").equals("" + code) || !f.get("sequence").equals("none") || !f.get("stage").equals(stage)) return line;
                String hasReason = f.get("reason"), hasCall = f.get("call"), hasBlock = f.get("block"), hasError = f.get("R error");
                boolean ok = reason.endsWith("*") ? hasReason.startsWith(reason.substring(0, reason.length() - 1)) : hasReason.equals(reason);
                ok = ok && hasCall.equals(call == null ? "none" : call);
                //a block given as * is any block: the test has no record of the blocks of a criterion that R does not score
                ok = ok && ("*".equals(block) ? hasBlock.matches("[0-9,]+/[0-9,]+") : hasBlock.equals(block == null ? "none" : block));
                ok = ok && (rerror == null ? hasError.equals("none") : hasError.startsWith("Error") && hasError.endsWith(rerror));
                return ok ? null : line;
            }
        });
        check(r, "standard error holds nothing else that a clean run does not print", new Test() {
            public String run() {
                for (String s : r.err) {
                    if (s.startsWith("WARNING: ") || s.startsWith("MAK FAILED") || s.length() == 0) continue;
                    return s;
                }
                return null;
            }
        });
        //Since issue 54 the line says where the report of the failure is, and MakeNull has no start.
        check(r, unwritable == null ? "the failure line ends in start=none and in report= with the path of the report the run wrote, which has the outcome failed"
                : "the failure line ends in start=none and report=unwritable, and standard output says once why the report could not be written", new Test() {
            public String run() throws Exception {
                if (r.failureLines().isEmpty()) return "no line";
                String line = r.failureLines().get(0);
                Map<String, String> f = failureFields(line);
                if (f == null || !"none".equals(f.get("start")) || f.get("report") == null) return line;
                if (unwritable != null) {
                    int said = 0;
                    for (String s : r.out) if (s.startsWith(unwritable)) said++;
                    return f.get("report").equals("unwritable") && said == 1 ? null : said + " lines on standard output, " + line;
                }
                File wrote = r.wrote();
                if (wrote == null) return "no report among " + r.filesIn("tables_out");
                return f.get("report").equals(wrote.getPath()) && read(wrote).startsWith("outcome\tfailed\n") ? null : line;
            }
        });
        check(r, "R is ended when the process exits", new Test() {
            public String run() {
                int n = 0;
                for (String s : r.out) if (s.equals(ENDED)) n++;
                if (n == 1) return null;
                for (String s : r.out) if (s.startsWith("MAKENULL TEST EXIT HOOK")) return s;
                return "no line from the exit hook";
            }
        });
        check(r, "the stack trace is on standard output once", new Test() {
            public String run() {
                int frames = 0;
                for (String s : r.out) if (s.startsWith("\tat DataMining.MakeNull.<init>(")) frames++;
                return frames == 1 ? null : frames + " traces that reach the constructor";
            }
        });
    }

    /*What a failed run leaves: it ended by itself, its whole directory holds nothing but its
    logs, the record of the evaluations, the report and the given files, each of those is
    byte-equal to the same file of the clean run (it was complete before the failure), and no
    input file has changed. A failure while scoring comes before any file of the criterion is
    written.*/
    static void leaves(final Run r, final String[] files, final Run clean) {
        check(r, files.length == 0 ? "no table, no values file and no ranking file is written: the run directory holds its logs, the record and the report only, and the inputs are unchanged"
                : "only the values file stays, which is written before the summaries and equals that of the clean run: no table and no ranking file, and the inputs are unchanged", new Test() {
            public String run() throws Exception {
                if (!r.endedByItself) return ending(r);
                if (r.wrote() == null) return "no report among " + r.files();
                List<String> here = r.filesBesideReport();
                if (!here.equals(Arrays.asList(files))) return here.toString();
                for (String f : files)
                    if (!read(new File(r.dir, f)).equals(read(new File(clean.dir, f)))) return f + " differs from the clean run's";
                Map<String, String> now = inputs();
                return now.equals(INPUTS) ? null : "an input file changed: " + now + " against " + INPUTS;
            }
        });
    }

    // ---------------------------------------------------------------- observations

    /*What the unchunked path does on this jar for an ordinary criterion.*/
    static void observeBaseline(Run r) {
        try {
            int zeros = 0, all = 0;
            for (List<Double> l : values(r, "MSER").values())
                for (double d : l) {
                    all++;
                    if (d == 0) zeros++;
                }
            int tz = 0, ta = 0;
            for (String kind : new String[]{"median", "halfIQR"})
                for (double d : table(r.table("MSER", kind)).values()) {
                    ta++;
                    if (d == 0) tz++;
                }
            Map<Integer, Integer> perBlock = new TreeMap<Integer, Integer>();
            int run = 0;
            for (int a = 0; a < r.calls.size(); a++) {
                run++;
                if (a == r.calls.size() - 1 || !r.calls.get(a + 1).block().equals(r.calls.get(a).block())) {
                    perBlock.put(run, perBlock.containsKey(run) ? perBlock.get(run) + 1 : 1);
                    run = 0;
                }
            }
            OUT.println("OBSERVED clean unchunked run of MSER: " + ending(r) + "; values in the values file that are zero: " + zeros + " of " + all +
                    "; entries of the median table and of the table named halfIQR that are zero: " + tz + " of " + ta + "; evaluations: " + r.calls.size() +
                    " for " + SAMPLES + " samples; evaluations in a row for one block, and how many blocks had that many: " + perBlock);
        } catch (Throwable e) {
            OUT.println("OBSERVED clean unchunked run of MSER: could not be read: " + e);
        }
    }

    /*What R puts into the slots a criterion does not use, and whether a score moves R's random numbers.*/
    static void observeSlots(List<Run> runs) {
        int vectors = 0, otherNonZero = 0, otherNotFinite = 0, seedMoved = 0, evaluations = 0;
        List<String> crits = new ArrayList<String>();
        //runs of one criterion each, so every evaluation of a run belongs to that criterion
        for (Run r : runs) {
            if (!crits.contains(r.crits[0])) crits.add(r.crits[0]);
            int slot = SLOT.get(r.crits[0]);
            for (Call c : r.calls) {
                evaluations++;
                if (!c.sameSeed) seedMoved++;
                if (!c.what.equals("real")) continue;
                for (double[] v : new double[][]{c.first, c.second}) {
                    vectors++;
                    for (int a = 0; a < v.length; a++) {
                        if (a == slot) continue;
                        if (Double.isNaN(v[a]) || Double.isInfinite(v[a])) otherNotFinite++;
                        else if (v[a] != 0) otherNonZero++;
                    }
                }
            }
        }
        OUT.println("OBSERVED slots a criterion does not use, over " + vectors + " vectors R returned for " + crits.size() + " criteria (" + String.join(",", crits) +
                "): values that are not zero: " + otherNonZero + "; values that are NA, NaN or infinite: " + otherNotFinite);
        OUT.println("OBSERVED evaluations after which R's random seed was not what it was before: " + seedMoved + " of " + evaluations);
    }

    /*What this jar does with a run in which a score fails or is undefined: how it ends, and
    what its tables and its values file hold.*/
    static void observeOutcome(Run r) {
        StringBuilder sb = new StringBuilder("OBSERVED " + r.name + ": " + ending(r) + "; evaluations: " + r.calls.size());
        for (String kind : new String[]{"median", "halfIQR"}) {
            try {
                int zero = 0, nan = 0, all = 0;
                for (double d : table(r.table("MSER", kind)).values()) {
                    all++;
                    if (d == 0) zero++;
                    if (Double.isNaN(d)) nan++;
                }
                sb.append("; table " + kind + ": " + zero + " zero and " + nan + " NaN of " + all + " entries");
            } catch (Throwable e) {
                sb.append("; table " + kind + ": none");
            }
        }
        if (!r.chunked) {
            try {
                int zero = 0, nan = 0, all = 0;
                for (List<Double> l : values(r, "MSER").values())
                    for (double d : l) {
                        all++;
                        if (d == 0) zero++;
                        if (Double.isNaN(d)) nan++;
                    }
                sb.append("; values file: " + zero + " zero and " + nan + " NaN of " + all + " values");
            } catch (Throwable e) {
                sb.append("; values file: none");
            }
        }
        sb.append("; report: " + (r.wrote() != null ? r.wrote().getName() : "none") + "; failure lines: " + r.failureLines().size());
        OUT.println(sb);
    }

    /*What a chunked run does for its second criterion.*/
    static void observeChunkedSecond(Run r) {
        try {
            int largest = 0;
            for (int a = SAMPLES; a < r.calls.size(); a++) if (r.calls.get(a).genes.length == 6) largest++;
            int zeros = 0, inLastColumn = 0;
            for (Map.Entry<String, Double> e : table(r.table("FEMR", "median")).entrySet())
                if (e.getValue() == 0) {
                    zeros++;
                    if (e.getKey().startsWith("6x")) inLastColumn++;
                }
            OUT.println("OBSERVED chunked run of two criteria: " + ending(r) + "; evaluations for the second criterion: " + (r.calls.size() - SAMPLES) +
                    ", of them for blocks of the largest gene size: " + largest + "; entries of its median table that are zero: " + zeros +
                    ", of them in the column of the largest gene size: " + inLastColumn);
        } catch (Throwable e) {
            OUT.println("OBSERVED chunked run of two criteria: could not be read: " + e);
        }
    }

    static String icSeen(Run r) {
        List<String> seen = new ArrayList<String>();
        for (Call c : r.calls) if (!seen.contains(ids(c.genes))) seen.add(ids(c.genes));
        return seen.isEmpty() ? "none" : seen.toString();
    }

    // ---------------------------------------------------------------- running

    static Run run(Spec spec) throws Exception {
        Run r = new Run();
        r.name = spec.name;
        r.crits = spec.crits.split("_");
        r.chunked = spec.chunked;
        r.abs = spec.abs;
        r.outPrefix = spec.prefix;
        r.nsamp = spec.nsamp;
        r.dir = new File(WORK, spec.name);
        if (!new File(r.dir, "tables").mkdirs()) throw new IllegalStateException("cannot create " + r.dir);
        if (spec.outIsFile)
            Files.write(new File(r.dir, "tables_out").toPath(), "in the way of the _out directory\n".getBytes(StandardCharsets.UTF_8));
        for (Setup s : spec.setups) s.run(r.dir);
        everything(r.dir, "", r.before);
        Collections.sort(r.before);
        List<String> cmd = new ArrayList<String>(Arrays.asList(System.getProperty("java.home") + "/bin/java",
                "-Djava.library.path=" + JRI_DIR, "-cp", CLASSES + File.pathSeparator + JAR + File.pathSeparator + JRI_DIR + "/JRI.jar", "Issue4165Launch",
                "-source", TEST_DIR + "/fixture/inject_makenull.R", "-intxt", FIXTURES + "/expr_main.txt", "-inR", FIXTURES + "/expr_main.Rdata",
                "-out", r.dir + "/tables/" + spec.prefix, "-gmin", "" + spec.gmin, "-gmax", "" + spec.gmax, "-emin", "" + spec.emin, "-emax", "" + spec.emax,
                "-nsamp", "" + spec.nsamp, "-seed", "" + SEED));
        //the pipelines pass no -chunked, so the unchunked runs pass none either
        if (spec.chunked) cmd.addAll(Arrays.asList("-chunked", "T"));
        cmd.addAll(Arrays.asList("-crits", spec.crits));
        cmd.addAll(spec.args);
        int first = cmd.indexOf("Issue4165Launch") + 1;
        for (String[] p : spec.replaced) {
            int at = cmd.subList(first, cmd.size()).indexOf(p[0]);
            if (at == -1) throw new IllegalStateException("no option " + p[0] + " to replace");
            if (p[1] == null) {
                cmd.remove(first + at);
                cmd.remove(first + at);
            } else
                cmd.set(first + at + 1, p[1].replace("{dir}", r.dir.getPath()));
        }
        if (spec.rawArgs != null) {
            cmd = new ArrayList<String>(cmd.subList(0, first));
            for (String a : spec.rawArgs) cmd.add(a.replace("{dir}", r.dir.getPath()));
        }
        ProcessBuilder pb = new ProcessBuilder(cmd);
        pb.directory(r.dir);
        pb.environment().remove("CLASSPATH");
        pb.environment().put("MAKENULL_TEST_MINER_R", MINER_R);
        pb.environment().put("MAKENULL_TEST_LOG", r.dir + "/calls.tsv");
        for (String e : spec.env) pb.environment().put(e.substring(0, e.indexOf('=')), e.substring(e.indexOf('=') + 1));
        File out = new File(r.dir, "stdout.log"), err = new File(r.dir, "stderr.log");
        pb.redirectOutput(out);
        pb.redirectError(err);
        pb.redirectInput(new File("/dev/null"));
        Process p = pb.start();
        long end = System.currentTimeMillis() + WAIT_SECONDS * 1000L;
        while (!p.waitFor(100, TimeUnit.MILLISECONDS)) {
            if (System.currentTimeMillis() > end) r.stopped = "still running after " + WAIT_SECONDS + " s";
            else if (out.length() > MAX_OUTPUT_BYTES) r.stopped = "more than " + MAX_OUTPUT_BYTES + " bytes of output";
            else continue;
            p.destroyForcibly();
            p.waitFor();
            break;
        }
        r.endedByItself = r.stopped.length() == 0;
        if (r.endedByItself) {
            r.exit = p.exitValue();
            r.out = Files.readAllLines(out.toPath(), StandardCharsets.ISO_8859_1);
        } else if (out.length() > MAX_OUTPUT_BYTES) {
            //the output of a run that printed without end is not kept
            Files.write(out.toPath(), ("(removed: " + out.length() + " bytes)\n").getBytes(StandardCharsets.UTF_8));
        }
        r.err = Files.readAllLines(err.toPath(), StandardCharsets.ISO_8859_1);
        inventory(r.dir, "", r.inventory);
        Collections.sort(r.inventory);
        everything(r.dir, "", r.after);
        Collections.sort(r.after);
        File log = new File(r.dir, "calls.tsv");
        if (log.isFile())
            for (String line : Files.readAllLines(log.toPath(), StandardCharsets.ISO_8859_1)) r.calls.add(call(line));
        OUT.println("RUN " + r.name + ": " + ending(r) + ", evaluations " + r.calls.size() + ", files " + r.files());
        RUNS.add(r);
        return r;
    }

    static void inventory(File dir, String prefix, List<String> into) {
        File[] fs = dir.listFiles();
        for (int a = 0; fs != null && a < fs.length; a++) {
            if (fs[a].isDirectory()) inventory(fs[a], prefix + fs[a].getName() + "/", into);
            else into.add(prefix + fs[a].getName());
        }
    }

    /*every file and every directory under dir, by its path from there; a directory ends in a slash*/
    static void everything(File dir, String prefix, List<String> into) {
        File[] fs = dir.listFiles();
        for (int a = 0; fs != null && a < fs.length; a++) {
            if (fs[a].isDirectory()) {
                into.add(prefix + fs[a].getName() + "/");
                everything(fs[a], prefix + fs[a].getName() + "/", into);
            } else into.add(prefix + fs[a].getName());
        }
    }

    /*sha256 of each input file of the runs*/
    static Map<String, String> inputs() throws Exception {
        Map<String, String> m = new TreeMap<String, String>();
        for (String f : new String[]{FIXTURES + "/expr_main.txt", FIXTURES + "/expr_main.Rdata", FIXTURES + "/expr_main_geneids.txt",
                FIXTURE11 + "/feat_main.txt", FIXTURE11 + "/tf_map.txt", TEST_DIR + "/fixture/inject_makenull.R", MINER_R, JAR}) {
            StringBuilder sb = new StringBuilder();
            for (byte b : java.security.MessageDigest.getInstance("SHA-256").digest(Files.readAllBytes(new File(f).toPath())))
                sb.append(String.format("%02x", b));
            m.put(f, sb.toString());
        }
        return m;
    }

    /*the documented seed of the redraw stream of one sample*/
    static long ruleSeed(long seed, String label, int genes, int exps, int ns) {
        long bits48 = (1L << 48) - 1;
        long k = 1000003L * seed + label.hashCode();
        k = (k ^ (k >>> 30)) * 0xBF58476D1CE4E5B9L;
        k = (k ^ (k >>> 27)) * 0x94D049BB133111EBL;
        k = k ^ (k >>> 31);
        long x = (k + ((long) genes << 32) + ((long) exps << 16) + ns) & bits48;
        x ^= x >>> 24;
        x = (x * 0x9E3779B97F4BL) & bits48;
        x ^= x >>> 24;
        x = (x * 0xC2B2AE3D27D5L) & bits48;
        x ^= x >>> 24;
        return x;
    }

    static String ending(Run r) {
        return r.endedByItself ? "exit " + r.exit : "stopped by the test (" + r.stopped + ")";
    }

    /*copies the result files of a clean run to valid-outputs/, where two jars can be compared*/
    static void keep(Run r) throws Exception {
        File to = new File(WORK, "valid-outputs/" + r.name);
        if (!to.mkdirs()) throw new IllegalStateException("cannot create " + to);
        for (String f : r.files()) {
            if (f.startsWith("tables_out/")) continue;
            Files.copy(new File(r.dir, f).toPath(), new File(to, f.replace('/', '-')).toPath(), StandardCopyOption.COPY_ATTRIBUTES);
        }
    }

    // ---------------------------------------------------------------- reading

    static Call call(String line) {
        String[] f = line.split("\t", -1);
        Call c = new Call();
        c.n = Integer.parseInt(f[0]);
        c.genes = ints(f[1]);
        c.exps = ints(f[2]);
        c.what = f[3];
        c.first = doubles(f[4]);
        c.second = doubles(f[5]);
        c.sameSeed = f[6].equals("TRUE");
        c.message = f.length > 7 ? f[7] : "";
        c.args = f.length > 8 ? f[8] : "";
        return c;
    }

    static int[] ints(String s) {
        String[] f = s.split(",");
        int[] r = new int[f.length];
        for (int a = 0; a < f.length; a++) r[a] = Integer.parseInt(f[a]);
        return r;
    }

    static double[] doubles(String s) {
        if (s.length() == 0) return new double[0];
        String[] f = s.split(",");
        double[] r = new double[f.length];
        for (int a = 0; a < f.length; a++)
            r[a] = f[a].equals("NaN") || f[a].equals("NA") ? Double.NaN : f[a].equals("Inf") ? Double.POSITIVE_INFINITY
                    : f[a].equals("-Inf") ? Double.NEGATIVE_INFINITY : Double.parseDouble(f[a]);
        return r;
    }

    static String ids(int[] a) {
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < a.length; i++) sb.append(i == 0 ? "" : ",").append(a[i]);
        return sb.toString();
    }

    /*the block in the form of the ranking file: both sides in rising order*/
    static String sortedBlock(Call c) {
        int[] g = c.genes.clone(), e = c.exps.clone();
        Arrays.sort(g);
        Arrays.sort(e);
        return ids(g) + "/" + ids(e);
    }

    static String size(Call c) {
        return c.genes.length + "\t" + c.exps.length;
    }

    static Call last(Run r) {
        return r.calls.get(r.calls.size() - 1);
    }

    /*the evaluation that was accepted for the sample with the given index, over all criteria of
    the run, or a stand-in when the run has no such sample: the checks that use it then fail*/
    static Call at(Run r, int index) {
        List<List<Call>> all = allSamples(r);
        if (index < all.size() && accepted(all.get(index)) != null) return accepted(all.get(index));
        Call c = new Call();
        c.genes = new int[]{0};
        c.exps = new int[]{0};
        c.what = "missing";
        return c;
    }

    static boolean isSpecial(String crit) {
        return crit.equals("inter") || crit.equals("feat") || crit.equals("MAXTF");
    }

    static String read(File f) throws Exception {
        return new String(Files.readAllBytes(f.toPath()), StandardCharsets.ISO_8859_1);
    }

    /*equal to twelve significant digits*/
    static boolean close(double a, Double b) {
        return b != null && Math.abs(a - b) <= 1e-12 * Math.max(1, Math.abs(a));
    }

    /*how many values of a table are NaN, as text; "no table" when the file is missing*/
    static String nanIn(File f) {
        try {
            int n = 0, all = 0;
            for (double d : table(f).values()) {
                all++;
                if (Double.isNaN(d)) n++;
            }
            return n + " of " + all;
        } catch (Throwable e) {
            return "no table";
        }
    }

    static boolean same(double a, Double b) {
        return b != null && (a == b || (Double.isNaN(a) && Double.isNaN(b)));
    }

    /*the number of the sample within its cell, counted from 0, of the sample with the given index of a clean run*/
    static int sampleOf(Run clean, int index) {
        int n = 0;
        for (int a = 0; a < index; a++) if (at(clean, a).cell().equals(at(clean, index).cell())) n++;
        return n;
    }

    /*The evaluations of one criterion, sample by sample. Evaluations that follow each other
    with the same block are one request for that block, however often a jar repeats it. A
    sample ends with the first block that has an evaluation whose result is a score; the
    blocks before it are its attempts that gave none. A last sample may have no score.*/
    static List<List<Call>> samples(List<Call> calls) {
        List<List<Call>> all = new ArrayList<List<Call>>();
        List<Call> cur = new ArrayList<Call>();
        boolean scoredInBlock = false;
        for (int a = 0; a < calls.size(); a++) {
            Call c = calls.get(a);
            if (a > 0 && !c.block().equals(calls.get(a - 1).block())) {
                if (scoredInBlock) {
                    all.add(cur);
                    cur = new ArrayList<Call>();
                }
                scoredInBlock = false;
            }
            cur.add(c);
            if (c.scored()) scoredInBlock = true;
        }
        if (!cur.isEmpty()) all.add(cur);
        return all;
    }

    /*the evaluation of a sample whose result was accepted as its score: the last one that is a score, or null*/
    static Call accepted(List<Call> sample) {
        for (int a = sample.size() - 1; a >= 0; a--) if (sample.get(a).scored()) return sample.get(a);
        return null;
    }

    /*the samples of all criteria of a run, in order*/
    static List<List<Call>> allSamples(Run r) {
        List<List<Call>> all = new ArrayList<List<Call>>();
        for (List<Call> crit : byCriterion(r)) all.addAll(samples(crit));
        return all;
    }

    /*The evaluations of each criterion of a run. The criterion is read from the arguments of
    the R call: a new criterion starts where they change.*/
    static List<List<Call>> byCriterion(Run r) {
        List<List<Call>> all = new ArrayList<List<Call>>();
        List<Call> cur = new ArrayList<Call>();
        for (int a = 0; a < r.calls.size(); a++) {
            if (a > 0 && !r.calls.get(a).args.equals(r.calls.get(a - 1).args)) {
                all.add(cur);
                cur = new ArrayList<Call>();
            }
            cur.add(r.calls.get(a));
        }
        if (!cur.isEmpty()) all.add(cur);
        return all;
    }

    /*cell (genes x experiments) to the sorted components of the scores that were accepted, one for each sample*/
    static Map<String, List<Double>> scoredByCell(List<Call> calls, int slot) {
        Map<String, List<Double>> m = new TreeMap<String, List<Double>>();
        for (List<Call> sample : samples(calls)) {
            Call c = accepted(sample);
            if (c == null) continue;
            if (!m.containsKey(c.cell())) m.put(c.cell(), new ArrayList<Double>());
            m.get(c.cell()).add(c.second[slot]);
        }
        for (List<Double> l : m.values()) Collections.sort(l);
        return m;
    }

    /*The file name of the report, written here apart from MakeNull: the prefix, the abs setting,
    the criteria joined by - and the seed. If that has more than 255 bytes of UTF-8, the list
    of criteria is replaced by their number and the first 16 hexadecimal digits of the SHA-256
    digest of the list. If that is still too long, the prefix is cut to the longest start,
    ending between two characters, with which the name has at most 255 bytes, and the digest
    is taken over what was left out: the rest of the prefix, a slash and the list.*/
    static String reportName(String prefix, String abs, String[] crits, long seed) {
        String labels = String.join("-", crits);
        String start = "_abs" + abs + "_redraws_", end = "_" + seed + ".txt";
        String name = prefix + start + labels + end;
        if (bytes(name) <= 255) return name;
        name = prefix + start + crits.length + "criteria-" + sha16(labels) + end;
        if (bytes(name) <= 255) return name;
        for (int cut = prefix.length() - 1; cut >= 0; cut--) {
            //not between the two halves of one character
            if (cut > 0 && Character.isHighSurrogate(prefix.charAt(cut - 1)) && Character.isLowSurrogate(prefix.charAt(cut))) continue;
            name = prefix.substring(0, cut) + start + crits.length + "criteria-" + sha16(prefix.substring(cut) + "/" + labels) + end;
            if (bytes(name) <= 255) return name;
        }
        throw new IllegalStateException("no name of 255 bytes for " + prefix);
    }

    /*the name as the head that was reviewed second (3c57668) made it: the prefix is never cut*/
    static String reportNameBefore(String prefix, String abs, String[] crits, long seed) {
        String labels = String.join("-", crits);
        String name = prefix + "_abs" + abs + "_redraws_" + labels + "_" + seed + ".txt";
        if (bytes(name) <= 255) return name;
        return prefix + "_abs" + abs + "_redraws_" + crits.length + "criteria-" + sha16(labels) + "_" + seed + ".txt";
    }

    /*the first 16 hexadecimal digits of the SHA-256 digest of the UTF-8 bytes of a text*/
    /*n hexadecimal digits of the SHA-256 digest of the UTF-8 bytes of text, from its start*/
    static String sha(String text, int n) throws Exception {
        StringBuilder sb = new StringBuilder();
        for (byte b : java.security.MessageDigest.getInstance("SHA-256").digest(text.getBytes(StandardCharsets.UTF_8))) sb.append(String.format("%02x", b));
        return sb.substring(0, n);
    }

    static String sha16(String text) {
        try {
            StringBuilder hex = new StringBuilder();
            byte[] digest = java.security.MessageDigest.getInstance("SHA-256").digest(text.getBytes(StandardCharsets.UTF_8));
            for (int a = 0; a < 8; a++) hex.append(String.format("%02x", digest[a]));
            return hex.toString();
        } catch (Exception e) {
            throw new IllegalStateException(e);
        }
    }

    /*the length of a text in bytes of UTF-8, which is what a file system counts*/
    static int bytes(String s) {
        return s.getBytes(StandardCharsets.UTF_8).length;
    }

    static String repeat(String s, int n) {
        StringBuilder sb = new StringBuilder();
        for (int a = 0; a < n; a++) sb.append(s);
        return sb.toString();
    }

    /*The TF value of a set of genes, computed here from the TF map and the gene labels of the
    fixture: the mean of each TF column over the genes that the map has, then 1 minus the mean
    of the smallest of those means and the smallest that is larger. With no gene in the map
    the value is 1.*/
    static double tfValue(int[] genes) throws Exception {
        List<String> labels = new ArrayList<String>();
        for (String line : read(new File(FIXTURES + "/expr_main_geneids.txt")).split("\n"))
            if (line.trim().length() > 0) labels.add(line.split("\t")[1].replace("\"", "").trim());
        Map<String, double[]> map = new TreeMap<String, double[]>();
        String[] lines = read(new File(FIXTURE11 + "/tf_map.txt")).split("\n");
        for (int a = 1; a < lines.length; a++) {
            if (lines[a].trim().length() == 0) continue;
            String[] f = lines[a].split("\t");
            double[] row = new double[f.length - 1];
            for (int b = 1; b < f.length; b++) row[b - 1] = Double.parseDouble(f[b]);
            map.put(f[0].replace("\"", "").trim(), row);
        }
        double[] sum = null;
        int found = 0;
        for (int g : genes) {
            double[] row = map.get(labels.get(g - 1));
            if (row == null) continue;
            if (sum == null) sum = new double[row.length];
            for (int b = 0; b < row.length; b++) sum[b] += row[b];
            found++;
        }
        if (found == 0) return 1;
        double least = Double.POSITIVE_INFINITY, next = Double.POSITIVE_INFINITY;
        for (double s : sum) least = Math.min(least, s / found);
        for (double s : sum) if (s / found > least) next = Math.min(next, s / found);
        return 1 - (least + (Double.isInfinite(next) ? 0 : next)) / 2;
    }

    /*a table: the first line holds the gene sizes, each further line an experiment size and its values*/
    static Map<String, Double> table(File f) throws Exception {
        Map<String, Double> m = new TreeMap<String, Double>();
        String[] lines = read(f).split("\n");
        String[] genes = lines[0].split("\t");
        for (int a = 1; a < lines.length; a++) {
            String[] row = lines[a].split("\t");
            for (int b = 1; b < row.length; b++) m.put(genes[b] + "x" + row[0], Double.parseDouble(row[b]));
        }
        return m;
    }

    /*the values file of an unchunked run: each line holds the index of the experiment size,
    the index of the gene size, and the values of that cell*/
    static Map<String, List<Double>> values(Run r, String crit) throws Exception {
        Map<String, List<Double>> m = new TreeMap<String, List<Double>>();
        for (String line : read(r.vals(crit)).split("\n")) {
            String[] f = line.split("\t");
            List<Double> l = new ArrayList<Double>();
            for (int a = 2; a < f.length; a++) l.add(Double.parseDouble(f[a]));
            Collections.sort(l);
            m.put((3 + Integer.parseInt(f[1])) + "x" + (3 + Integer.parseInt(f[0])), l);
        }
        return m;
    }

    /*median and IQR of each cell, computed by R outside MAK; with a sample count also the sum
    of the absolute values over that count, and the root of the summed squared distances from
    that over the count less one, which is what the mean and SD code of MakeNull computes*/
    static Map<String, double[]> direct(Run r, String crit, Map<String, List<Double>> cells, int nsamp) throws Exception {
        File in = new File(r.dir, "direct-" + crit + "-cells.tsv"), out = new File(r.dir, "direct-" + crit + "-stats.tsv");
        StringBuilder sb = new StringBuilder();
        for (Map.Entry<String, List<Double>> e : cells.entrySet()) {
            String[] ge = e.getKey().split("x");
            sb.append(ge[0]).append('\t').append(ge[1]).append('\t');
            //in hexadecimal, which R reads back exactly; its reading of a long decimal can be one unit off
            for (int a = 0; a < e.getValue().size(); a++) sb.append(a == 0 ? "" : ",").append(Double.toHexString(e.getValue().get(a)));
            sb.append('\n');
        }
        Files.write(in.toPath(), sb.toString().getBytes(StandardCharsets.UTF_8));
        List<String> cmd = new ArrayList<String>(Arrays.asList(RSCRIPT, "--vanilla", TEST_DIR + "/fixture/direct_stats.R", in.getPath(), out.getPath()));
        if (nsamp > 0) cmd.add("" + nsamp);
        ProcessBuilder pb = new ProcessBuilder(cmd);
        pb.redirectErrorStream(true);
        pb.redirectOutput(new File(r.dir, "direct-" + crit + "-rscript.log"));
        Process p = pb.start();
        if (!p.waitFor(WAIT_SECONDS, TimeUnit.SECONDS)) {
            p.destroyForcibly();
            throw new IllegalStateException("Rscript did not end");
        }
        if (p.exitValue() != 0) throw new IllegalStateException("Rscript exit " + p.exitValue());
        Map<String, double[]> m = new TreeMap<String, double[]>();
        for (String line : read(out).split("\n")) {
            String[] f = line.split("\t");
            double[] v = new double[f.length - 2];
            for (int a = 2; a < f.length; a++) v[a - 2] = Double.parseDouble(f[a]);
            m.put(f[0] + "x" + f[1], v);
        }
        return m;
    }
}
