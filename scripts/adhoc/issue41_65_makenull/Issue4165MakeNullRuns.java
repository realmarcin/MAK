/*
 * Date: 2026-12-27
 * Issue: realmarcin/MAK #41 and #65 (MakeNull never writes zeros for a failed or undefined score).
 * Purpose: Child-process tests of DataMining.MakeNull with real JRI on the synthetic fixture.
 *          Each run starts MakeNull as its own process with the R methods file
 *          fixture/inject_makenull.R, which records every evaluation of Critp.final and, where
 *          a test asks for it, makes an evaluation fail. The checks read what a run leaves:
 *          its exit status, standard output and error, the tables, the values file, the
 *          ranking file, the redraw report and the record of the evaluations. A clean
 *          unchunked table is compared with a direct calculation in R (fixture/direct_stats.R).
 *          The same checks run against any MAK jar; an older jar is expected to fail many.
 * Inputs:  system properties
 *            mn.jar        the MAK jar under test
 *            mn.jriDir     directory with JRI.jar and the JRI native library
 *            mn.work       new directory for the runs
 *            mn.fixtures   directory with expr_main.txt and expr_main.Rdata (made at test time)
 *            mn.testDir    the directory of this file (for fixture/)
 *            mn.fixture11  the issue 11 fixture directory (for feat_main.txt)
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
    static final String HEADER = "criterion\tgenes\texperiments\tredraws_block_failure\tredraws_undefined\tfirst_R_error";
    static final String CALL_MSER = "Critp.final(Ic,Jc,nullMeanData,nullMSEData,nullRegData,nullBinaryData,nullKendData,nullCorData,nullEucData,nullSpearData,nullInteractData,useNull=c(FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE),ECindex=1,ERegindex=-1,KendARCind=-1,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=2,RegARCind=-1,BinaryARCind=-1,InterI=FALSE,Invert=1,meanOnly=0,useAbs=c(0,0,0),frxnsign=F)";
    static final String CALL_FEMR = "Critp.final(Ic,Jc,nullMeanData,nullMSEData,nullRegData,nullBinaryData,nullKendData,nullCorData,nullEucData,nullSpearData,nullInteractData,useNull=c(FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE),ECindex=-1,ERegindex=2,KendARCind=-1,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=-1,RegARCind=2,BinaryARCind=-1,InterI=FALSE,Invert=0,meanOnly=0,useAbs=c(0,0,0),frxnsign=F)";
    static final String CALL_INTER = "Critp.final(Ic,Jc,nullMeanData,nullMSEData,nullRegData,nullBinaryData,nullKendData,nullCorData,nullEucData,nullSpearData,nullInteractData,useNull=c(FALSE,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE),ECindex=-1,ERegindex=-1,KendARCind=-1,Corindex=-1,Eucindex=-1,Spearindex=-1,UseExprMean=FALSE,MeanARCind=-1,ARCind=-1,RegARCind=-1,BinaryARCind=-1,InterI=TRUE,Invert=0,meanOnly=0,useAbs=c(0,0,0),frxnsign=F)";

    /*The slot of the raw criteria, counted from 0, that each criterion of the tests fills.*/
    static final Map<String, Integer> SLOT = new LinkedHashMap<String, Integer>();

    static {
        for (String c : new String[]{"MEAN", "MEDRMEAN", "MEDCMEAN"}) SLOT.put(c, 0);
        for (String c : new String[]{"MSER", "MSE", "MSEC", "MADR"}) SLOT.put(c, 1);
        for (String c : new String[]{"FEMR", "FEMC"}) SLOT.put(c, 2);
        for (String c : new String[]{"KENDALLR", "KENDALLC"}) SLOT.put(c, 3);
        for (String c : new String[]{"CORR", "CORC"}) SLOT.put(c, 4);
        for (String c : new String[]{"EUCR", "EUCC"}) SLOT.put(c, 5);
        for (String c : new String[]{"SPEARMAN", "SPEARMANR", "SPEARMANC"}) SLOT.put(c, 6);
        SLOT.put("inter", 7);
    }

    static int pass = 0, fail = 0;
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

        String block() {
            return ids(genes) + "/" + ids(exps);
        }

        String cell() {
            return genes.length + "x" + exps.length;
        }

        boolean scored() {
            return what.equals("real") || what.equals("stub");
        }
    }

    /*One run of MakeNull and what it left.*/
    static class Run {
        String name;
        File dir;
        String[] crits;
        boolean chunked;
        boolean endedByItself;
        String stopped = "";
        int exit = -1;
        List<String> out = new ArrayList<String>(), err = new ArrayList<String>();
        List<Call> calls = new ArrayList<Call>();
        /*every file under the run directory when the run ended, by its path from there*/
        List<String> inventory = new ArrayList<String>();

        String prefix(String crit) {
            return (isSpecial(crit) ? "null_expr_" : "null_abs000_expr_") + crit + "_";
        }

        File table(String crit, String kind) {
            return new File(dir, "tables/" + prefix(crit) + kind + "_" + SEED + ".txt");
        }

        File vals(String crit) {
            return new File(dir, "tables/null_" + crit + "_vals.txt");
        }

        File top(String crit) {
            return new File(dir, "tables_top/" + (isSpecial(crit) ? "null_expr_" : "null__abs000_expr_") + crit + "_" + SEED + "_top1.txt");
        }

        File report() {
            return new File(dir, "tables_out/null_redraws_" + String.join("-", crits) + "_" + SEED + ".txt");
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
        List<String> env = new ArrayList<String>(), args = new ArrayList<String>();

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

        /*the place of the _out directory is taken by a file, so the report cannot be written*/
        Spec outIsFile() {
            outIsFile = true;
            return this;
        }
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
        if (found == null) {
            pass++;
            OUT.println("PASS " + r.name + ": " + what);
        } else {
            fail++;
            OUT.println("FAIL " + r.name + ": " + what + " [" + found.replace('\n', ' ').replace('\t', ' ') + "]");
        }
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

        OUT.println("== clean runs ==");
        final Run cleanU = run(new Spec("clean-unchunked", "MSER"));
        cleanUnchunked(cleanU);
        observeBaseline(cleanU);
        keep(cleanU);

        final Run cleanC = run(new Spec("clean-chunked", "MSER").chunked());
        cleanChunked(cleanC, SAMPLES);
        keep(cleanC);

        final Run cleanTwo = run(new Spec("clean-unchunked-two-criteria", "MSER_FEMR"));
        cleanUnchunked(cleanTwo);
        keep(cleanTwo);

        final Run cleanZero = run(new Spec("clean-unchunked-zero-scores", "KENDALLC"));
        cleanUnchunked(cleanZero);
        check(cleanZero, "a score of exactly zero is a score: it is in the values file and was not drawn again", new Test() {
            public String run() throws Exception {
                int zeros = 0;
                for (Call c : cleanZero.calls) if (c.scored() && c.second[SLOT.get("KENDALLC")] == 0) zeros++;
                int inFile = 0;
                for (List<Double> l : values(cleanZero, "KENDALLC").values()) for (double d : l) if (d == 0) inFile++;
                if (zeros == 0) return "no evaluation of this run returned zero";
                if (cleanZero.calls.size() != SAMPLES) return cleanZero.calls.size() + " evaluations";
                return zeros == inFile ? null : zeros + " evaluations returned zero, " + inFile + " zeros in the values file";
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

        //In a chunked run only the first criterion is sampled at the largest gene size: the
        //flag that ends the gene loop is not reset between criteria. The second criterion
        //therefore has 48 samples, not 64, and the last column of its tables stays 0. This is
        //so on every jar and is not changed here; the run records it.
        final Run chunkedTwo = run(new Spec("clean-chunked-two-criteria", "MSER_FEMR").chunked());
        cleanChunked(chunkedTwo, SAMPLES + 3 * 4 * NSAMP);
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
                    File f = chunked ? new File(feat.dir, "tables/null_abs000_expr_feat_median_" + SEED + ".txt") : feat.table("feat", "median");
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
        final Run errU = run(new Spec("error-once-unchunked", "MSER").inject("error", "calls:7"));
        redrawOnce(errU, cleanU, "block failure");
        observeOutcome(errU);
        final Run errC = run(new Spec("error-once-chunked", "MSER").chunked().inject("error", "calls:7"));
        redrawOnce(errC, cleanC, "block failure");
        observeOutcome(errC);
        final Run nanU = run(new Spec("nan-once-unchunked", "MSER").inject("nan", "calls:7").slot(2));
        redrawOnce(nanU, cleanU, "undefined");
        observeOutcome(nanU);
        final Run nanC = run(new Spec("nan-once-chunked", "MSER").chunked().inject("nan", "calls:7").slot(2));
        redrawOnce(nanC, cleanC, "undefined");
        observeOutcome(nanC);

        //a mean-only criterion in first position is combined by a sum without weights, which skips a NaN
        final Run nanMean = run(new Spec("nan-once-unweighted-sum", "MEAN").inject("nan", "calls:7").slot(1));
        redrawOnce(nanMean, cleanMean, "undefined");

        final Run again = run(new Spec("error-once-unchunked-again", "MSER").inject("error", "calls:7"));
        check(again, "the same run with the same seed gives the same tables, values, ranking, report and evaluations", new Test() {
            public String run() throws Exception {
                if (!again.endedByItself || again.exit != 0) return ending(again);
                if (!again.files().equals(errU.files())) return again.files() + " against " + errU.files();
                if (!again.files().contains("tables_out/" + again.report().getName())) return "no report";
                for (String f : again.files())
                    if (!read(new File(again.dir, f)).equals(read(new File(errU.dir, f)))) return f + " differs";
                return read(new File(again.dir, "calls.tsv")).equals(read(new File(errU.dir, "calls.tsv"))) ? null : "the evaluations differ";
            }
        });

        final Run errTwo = run(new Spec("error-once-two-criteria", "MSER_FEMR").inject("error", "calls:7"));
        endsWith(errTwo, 0);
        reportIs(errTwo, "ok", new String[]{"MSER\t" + size(at(cleanTwo, 6)) + "\t1\t0\t*" + INJECTED});
        check(errTwo, "the block drawn again for the first criterion is not handed to the second: its 64 samples are those of the clean run", new Test() {
            public String run() {
                if (errTwo.calls.size() != 2 * SAMPLES + 1) return errTwo.calls.size() + " evaluations";
                for (int a = 0; a < SAMPLES; a++) {
                    Call here = errTwo.calls.get(SAMPLES + 1 + a), clean = cleanTwo.calls.get(SAMPLES + a);
                    if (!here.block().equals(clean.block())) return "sample " + a + " of the second criterion: " + here.block() + " against " + clean.block();
                }
                return errTwo.calls.get(SAMPLES + 1 + 6).block().equals(errTwo.calls.get(7).block()) ? "the second criterion scored the redrawn block" : null;
            }
        });
        valuesAreScored(errTwo);

        final Run debug = run(new Spec("error-once-debug", "MSER").inject("error", "calls:7").arg("-debug", "T"));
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
        reportIs(across, "failed", new String[]{"MSER\t3\t3\t20\t0\t*" + INJECTED});
        leaves(across, new String[0], cleanU);

        OUT.println("== a score that always fails ends the run ==");
        for (boolean chunked : new boolean[]{false, true}) {
            String path = chunked ? "chunked" : "unchunked";
            Spec s = new Spec("error-always-" + path, "MSER").inject("error", "all");
            Run always = run(chunked ? s.chunked() : s);
            failed(always, LIMIT + 1, "MakeNull, criterion MSER, genes 3, experiments 3, sample 0, redraws in the cell 20",
                    "R returned no result, and the cell has had its 20 redraws", CALL_MSER, always.calls.isEmpty() ? "" : last(always).block(), INJECTED);
            reportIs(always, "failed", new String[]{"MSER\t3\t3\t20\t0\t*" + INJECTED});
            leaves(always, new String[0], cleanU);
            redrawsFollowTheRule(always);
            observeOutcome(always);

            s = new Spec("nan-always-" + path, "MSER").inject("nan", "all").slot(2);
            Run nans = run(chunked ? s.chunked() : s);
            failed(nans, LIMIT + 1, "MakeNull, criterion MSER, genes 3, experiments 3, sample 0, redraws in the cell 20",
                    "the component expr_MSE is undefined (NaN), and the cell has had its 20 redraws", CALL_MSER, nans.calls.isEmpty() ? "" : last(nans).block(), null);
            reportIs(nans, "failed", new String[]{"MSER\t3\t3\t0\t20\tnone"});
            leaves(nans, new String[0], cleanU);
            observeOutcome(nans);
        }

        final Run wrong = run(new Spec("wrong-length", "MSER").inject("length", "calls:5"));
        failed(wrong, 5, "MakeNull, criterion MSER, genes " + at(cleanU, 4).genes.length + ", experiments " + at(cleanU, 4).exps.length + ", sample 0, redraws in the cell 0",
                "the first element of the R result has length 9 instead of 10", CALL_MSER, at(cleanU, 4).block(), null);
        reportIs(wrong, "failed", new String[0]);
        leaves(wrong, new String[0], cleanU);

        final Run second = run(new Spec("second-criterion-always-fails", "MSER_FEMR").inject("error", "calls:" + (SAMPLES + 1) + "-"));
        failed(second, SAMPLES + LIMIT + 1, "MakeNull, criterion FEMR, genes 3, experiments 3, sample 0, redraws in the cell 20",
                "R returned no result, and the cell has had its 20 redraws", CALL_FEMR, second.calls.isEmpty() ? "" : last(second).block(), INJECTED);
        reportIs(second, "failed", new String[]{"FEMR\t3\t3\t20\t0\t*" + INJECTED});
        check(second, "the tables, the values file and the ranking file of the first criterion are those of a clean run, and the second criterion left none", new Test() {
            public String run() throws Exception {
                List<String> expected = new ArrayList<String>();
                for (String f : cleanTwo.files()) if (f.contains("MSER") && !f.startsWith("tables_out/")) expected.add(f);
                if (expected.size() != 6) return "the clean run left " + expected;
                List<String> here = second.files();
                here.remove("tables_out/" + second.report().getName());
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

        final Run iqrTwo = run(new Spec("iqr-returns-two-numbers", "MSER").env("MAKENULL_TEST_SUMMARY=IQR:two"));
        failed(iqrTwo, SAMPLES, "MakeNull, criterion MSER, genes 3, experiments 3, sample none, redraws in the cell 0",
                "R returned 2 values instead of one number", "IQR(vals)", null, null);
        leaves(iqrTwo, new String[]{"tables/null_MSER_vals.txt"}, cleanU);

        //Any other exception ends the run the same way. The feature criterion without feature data
        //throws a NullPointerException while it scores its first block; nothing in R is involved.
        final Run noFeat = run(new Spec("exception-while-scoring", "feat"));
        failed(noFeat, 0, "MakeNull, criterion feat, genes 3, experiments 6, sample 0, redraws in the cell 0",
                "java.lang.NullPointerException*", null, at(cleanU, 12).block(), null);
        reportIs(noFeat, "failed", new String[0]);
        leaves(noFeat, new String[0], cleanU);

        OUT.println("== the report cannot be written ==");
        final Run noReport = run(new Spec("report-cannot-be-written", "MSER").outIsFile());
        check(noReport, "a run that cannot write its report ends by itself with exit 1, and says so on standard error beside one failure line", new Test() {
            public String run() {
                if (!noReport.endedByItself || noReport.exit != 1) return ending(noReport);
                int said = 0;
                for (String s : noReport.err) if (s.startsWith("MakeNull could not write its redraw report: ")) said++;
                if (said != 1 || noReport.failureLines().size() != 1) return said + " lines about the report, " + noReport.failureLines().size() + " failure lines";
                String line = noReport.failureLines().get(0);
                return line.startsWith("MAK FAILED exit=1; sequence=none; stage=MakeNull, criterion none, genes none, experiments none, sample none, redraws in the cell none; reason=java.io.FileNotFoundException: ")
                        && line.endsWith("; call=none; block=none; R error=none") ? null : line;
            }
        });
        check(noReport, "its tables were complete before the report was due: they are those of the clean run", new Test() {
            public String run() throws Exception {
                List<String> here = noReport.files();
                here.remove("tables_out");
                List<String> expected = cleanU.files();
                expected.remove("tables_out/" + cleanU.report().getName());
                if (!here.equals(expected)) return here.toString();
                for (String f : expected)
                    if (!read(new File(noReport.dir, f)).equals(read(new File(cleanU.dir, f)))) return f + " differs";
                return null;
            }
        });

        final Run noReportFailed = run(new Spec("failed-run-whose-report-cannot-be-written", "MSER").inject("error", "all").outIsFile());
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
                String start = "MAK FAILED exit=1; sequence=none; stage=MakeNull, criterion inter, genes 3, experiments 6, sample 0, redraws in the cell 20; reason=R returned no result, and the cell has had its 20 redraws; call=" + CALL_INTER + "; block=" + last(inter).block() + "; R error=Error in ";
                return line.startsWith(start) && !line.endsWith("R error=Error in ") ? null : line;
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

        Run all = new Run();
        all.name = "all-runs";
        check(all, "after every run the input files are what they were before the first: the matrix, the Rdata file, the feature matrix, the R methods file, Miner.R and the jar", new Test() {
            public String run() throws Exception {
                Map<String, String> now = inputs();
                return now.equals(INPUTS) && now.size() == 6 ? null : now + " against " + INPUTS;
            }
        });
    }

    /*The seed rule of the second stream, as MakeNull has it.*/
    static void seedRule() {
        Run rule = new Run();
        rule.name = "seed-rule";
        check(rule, "MakeNull seeds the redraw stream of a sample by the documented rule; at the sizes the pipelines use (2 to 50, 100 samples) no two samples of a criterion share a seed in the 48 bits java.util.Random uses; and the streams of the 100 samples of a cell do not start alike", new Test() {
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
                return seen.size() == 49 * 49 * 100 ? null : seen.size() + " seeds";
            }
        });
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

    /*A clean chunked run. Its tables are compared between jars, not with a direct calculation.*/
    static void cleanChunked(final Run r, int expected) {
        endsWith(r, 0);
        evaluations(r, expected);
        check(r, "it writes the four tables of each criterion", new Test() {
            public String run() {
                List<String> expected = new ArrayList<String>();
                for (String c : r.crits)
                    for (String kind : new String[]{"0.5IQR", "mean", "median", "sd"}) expected.add("tables/" + r.table(c, kind).getName());
                Collections.sort(expected);
                return r.filesIn("tables").equals(expected) ? null : r.filesIn("tables").toString();
            }
        });
        reportIs(r, "ok", new String[0]);
        noFailureLine(r);
    }

    /*One evaluation, the seventh, fails or is undefined; the run goes on with another block.*/
    static void redrawOnce(final Run r, final Run clean, final String kind) {
        final String crit = r.crits[0];
        endsWith(r, 0);
        evaluations(r, SAMPLES + 1);
        final Call bad = clean.calls.size() > 6 ? clean.calls.get(6) : null;
        reportIs(r, "ok", new String[]{crit + "\t" + (bad == null ? "?" : size(bad)) + "\t" +
                (kind.equals("undefined") ? "0\t1\tnone" : "1\t0\t*" + INJECTED)});
        check(r, "standard output names the redraw and holds the text of the report", new Test() {
            public String run() throws Exception {
                String line = "MakeNull redraw 1 in the cell: criterion " + crit + ", genes " + bad.genes.length + ", experiments " + bad.exps.length +
                        ", sample " + sampleOf(clean, 6) + ": " + (kind.equals("undefined") ? "the component " + (crit.equals("MEAN") ? "expr_MEAN" : "expr_MSE") + " is undefined (NaN)" : "R returned no result");
                if (!r.out.contains(line)) return "no line: " + line;
                return String.join("\n", r.out).contains("MakeNull redraw report\n" + read(r.report()).trim()) ? null : "the report text is not on standard output";
            }
        });
        firstDrawsAreClean(r, clean);
        check(r, "the block scored for that sample is another block of the same size", new Test() {
            public String run() {
                Call failedCall = r.calls.get(6), next = r.calls.get(7);
                if (failedCall.scored() || !next.scored()) return "evaluations 7 and 8 are " + failedCall.what + " and " + next.what;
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

    /*The report: the outcome, the column names, and exactly the given rows. A row that ends
    in * followed by text must end with that text.*/
    static void reportIs(final Run r, final String outcome, final String[] rows) {
        check(r, "the report says " + outcome + " and holds " + (rows.length == 0 ? "no row" : rows.length + " row" + (rows.length == 1 ? "" : "s") + ": " + String.join(" | ", rows).replace('\t', ' ')), new Test() {
            public String run() throws Exception {
                if (!r.report().isFile()) return "no report " + r.report().getName() + " among " + r.files();
                String text = read(r.report());
                if (!text.endsWith("\n")) return "the last line is not ended";
                String[] lines = text.split("\n");
                if (lines.length != rows.length + 2) return text;
                if (!lines[0].equals("outcome\t" + outcome) || !lines[1].equals(HEADER)) return text;
                for (int a = 0; a < rows.length; a++) {
                    int star = rows[a].indexOf('*');
                    boolean same = star == -1 ? lines[a + 2].equals(rows[a])
                            : lines[a + 2].startsWith(rows[a].substring(0, star) + "Error in ") && lines[a + 2].endsWith(rows[a].substring(star + 1));
                    if (!same) return lines[a + 2];
                }
                return null;
            }
        });
    }

    /*Every sample starts with the block the clean run drew for it, and a sample that needed no
    redraw has one evaluation.*/
    static void firstDrawsAreClean(final Run r, final Run clean) {
        check(r, "the blocks of the other samples are those of the clean run: each sample starts with the block drawn for it, and a redraw moves no other sample", new Test() {
            public String run() {
                List<List<Call>> samples = samples(r.calls);
                if (clean.calls.size() != SAMPLES) return "the clean run has " + clean.calls.size() + " evaluations";
                if (samples.size() != SAMPLES) return samples.size() + " samples";
                for (int a = 0; a < SAMPLES; a++)
                    if (!samples.get(a).get(0).block().equals(clean.calls.get(a).block()))
                        return "sample " + a + " starts with " + samples.get(a).get(0).block() + ", the clean run drew " + clean.calls.get(a).block();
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
                List<List<Call>> samples = samples(r.calls);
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

    /*The median table and the table named 0.5IQR equal median() and IQR() of the components R
    returned, computed in R outside MAK.*/
    static void tablesAreDirect(final Run r) {
        check(r, "the median table equals median() and the table named 0.5IQR equals IQR() of those values, computed directly in R", new Test() {
            public String run() throws Exception {
                List<List<Call>> byCrit = byCriterion(r);
                if (byCrit.size() != r.crits.length) return "evaluations for " + byCrit.size() + " criteria";
                for (int k = 0; k < r.crits.length; k++) {
                    Map<String, double[]> direct = direct(r, r.crits[k], scoredByCell(byCrit.get(k), SLOT.get(r.crits[k])));
                    Map<String, Double> median = table(r.table(r.crits[k], "median")), iqr = table(r.table(r.crits[k], "0.5IQR"));
                    if (direct.size() != CELLS || median.size() != CELLS || iqr.size() != CELLS)
                        return r.crits[k] + ": " + direct.size() + " cells computed, " + median.size() + " and " + iqr.size() + " in the tables";
                    for (String cell : direct.keySet()) {
                        if (!same(direct.get(cell)[0], median.get(cell))) return r.crits[k] + " median of cell " + cell + ": " + median.get(cell) + ", R gives " + direct.get(cell)[0];
                        if (!same(direct.get(cell)[1], iqr.get(cell))) return r.crits[k] + " IQR of cell " + cell + ": " + iqr.get(cell) + ", R gives " + direct.get(cell)[1];
                    }
                }
                return null;
            }
        });
    }

    static void failed(Run r, int evaluations, String stage, String reason, String call, String block, String rerror) {
        failed(r, evaluations, stage, reason, call, block, rerror, null);
    }

    /*A run that fails: it ends by itself with exit 1 after the given number of evaluations,
    with one failure line in the fixed format. A reason that ends in * is the start of the
    reason. rerror null means the field reads none; otherwise the field starts with "Error"
    and ends with the given text. alsoOnStderr is the start of the one other line standard
    error may hold, or null.*/
    static void failed(final Run r, final int evaluations, final String stage, final String reason, final String call,
                       final String block, final String rerror, final String alsoOnStderr) {
        check(r, "the run ends by itself, inside the time allowed", new Test() {
            public String run() {
                return r.endedByItself ? null : ending(r);
            }
        });
        check(r, "exit status 1", new Test() {
            public String run() {
                return r.endedByItself && r.exit == 1 ? null : ending(r);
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
                String fields = "; call=" + (call == null ? "none" : call) + "; block=" + (block == null ? "none" : block) + "; R error=";
                String start = "MAK FAILED exit=1; sequence=none; stage=" + stage + "; reason=";
                if (reason.endsWith("*")) {
                    start += reason.substring(0, reason.length() - 1);
                    if (!line.startsWith(start) || line.indexOf(fields) == -1) return line;
                    start = line.substring(0, line.indexOf(fields) + fields.length());
                } else {
                    start += reason + fields;
                }
                if (!line.startsWith(start)) return line;
                String rest = line.substring(start.length());
                boolean ok = rerror == null ? rest.equals("none") : rest.startsWith("Error") && rest.endsWith(rerror);
                return ok ? null : line;
            }
        });
        check(r, "standard error holds nothing else that a clean run does not print" + (alsoOnStderr == null ? "" : ", apart from the line about the report"), new Test() {
            public String run() {
                int also = 0;
                for (String s : r.err) {
                    if (s.startsWith("WARNING: ") || s.startsWith("MAK FAILED") || s.length() == 0) continue;
                    if (alsoOnStderr != null && s.startsWith(alsoOnStderr)) {
                        also++;
                        continue;
                    }
                    return s;
                }
                return alsoOnStderr == null || also == 1 ? null : also + " lines about the report";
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
                List<String> here = r.files();
                if (!here.remove("tables_out/" + r.report().getName())) return "no report among " + here;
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
            for (String kind : new String[]{"median", "0.5IQR"})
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
                    "; entries of the median table and of the table named 0.5IQR that are zero: " + tz + " of " + ta + "; evaluations: " + r.calls.size() +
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
        for (String kind : new String[]{"median", "0.5IQR"}) {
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
        sb.append("; report: " + (r.report().isFile() ? "written" : "none") + "; failure lines: " + r.failureLines().size());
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
        r.dir = new File(WORK, spec.name);
        if (!new File(r.dir, "tables").mkdirs()) throw new IllegalStateException("cannot create " + r.dir);
        if (spec.outIsFile)
            Files.write(new File(r.dir, "tables_out").toPath(), "in the way of the _out directory\n".getBytes(StandardCharsets.UTF_8));
        List<String> cmd = new ArrayList<String>(Arrays.asList(System.getProperty("java.home") + "/bin/java",
                "-Djava.library.path=" + JRI_DIR, "-cp", CLASSES + File.pathSeparator + JAR + File.pathSeparator + JRI_DIR + "/JRI.jar", "Issue4165Launch",
                "-source", TEST_DIR + "/fixture/inject_makenull.R", "-intxt", FIXTURES + "/expr_main.txt", "-inR", FIXTURES + "/expr_main.Rdata",
                "-out", r.dir + "/tables/null", "-gmin", "3", "-gmax", "6", "-emin", "3", "-emax", "6",
                "-nsamp", "" + NSAMP, "-seed", "" + SEED));
        //the pipelines pass no -chunked, so the unchunked runs pass none either
        if (spec.chunked) cmd.addAll(Arrays.asList("-chunked", "T"));
        cmd.addAll(Arrays.asList("-crits", spec.crits));
        cmd.addAll(spec.args);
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
        File log = new File(r.dir, "calls.tsv");
        if (log.isFile())
            for (String line : Files.readAllLines(log.toPath(), StandardCharsets.ISO_8859_1)) r.calls.add(call(line));
        OUT.println("RUN " + r.name + ": " + ending(r) + ", evaluations " + r.calls.size() + ", files " + r.files());
        return r;
    }

    static void inventory(File dir, String prefix, List<String> into) {
        File[] fs = dir.listFiles();
        for (int a = 0; fs != null && a < fs.length; a++) {
            if (fs[a].isDirectory()) inventory(fs[a], prefix + fs[a].getName() + "/", into);
            else into.add(prefix + fs[a].getName());
        }
    }

    /*sha256 of each input file of the runs*/
    static Map<String, String> inputs() throws Exception {
        Map<String, String> m = new TreeMap<String, String>();
        for (String f : new String[]{FIXTURES + "/expr_main.txt", FIXTURES + "/expr_main.Rdata", FIXTURE11 + "/feat_main.txt",
                TEST_DIR + "/fixture/inject_makenull.R", MINER_R, JAR}) {
            StringBuilder sb = new StringBuilder();
            for (byte b : java.security.MessageDigest.getInstance("SHA-256").digest(Files.readAllBytes(new File(f).toPath())))
                sb.append(String.format("%02x", b));
            m.put(f, sb.toString());
        }
        return m;
    }

    /*the documented seed of the redraw stream of one sample*/
    static long ruleSeed(long seed, String label, int genes, int exps, int ns) {
        long k = 1000003L * (1000003L * seed + label.hashCode());
        return k + 0x9E3779B97F4A7C15L * (((long) genes << 32) + ((long) exps << 16) + ns);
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
        for (int a = 0; a < f.length; a++) r[a] = f[a].equals("NaN") || f[a].equals("NA") ? Double.NaN : Double.parseDouble(f[a]);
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

    /*the evaluation with the given index, or a stand-in when the run has none: the checks that use it then fail*/
    static Call at(Run r, int index) {
        if (index < r.calls.size()) return r.calls.get(index);
        Call c = new Call();
        c.genes = new int[]{0};
        c.exps = new int[]{0};
        c.what = "missing";
        return c;
    }

    static boolean isSpecial(String crit) {
        return crit.equals("inter") || crit.equals("feat");
    }

    static String read(File f) throws Exception {
        return new String(Files.readAllBytes(f.toPath()), StandardCharsets.ISO_8859_1);
    }

    static boolean same(double a, Double b) {
        return b != null && (a == b || (Double.isNaN(a) && Double.isNaN(b)));
    }

    /*the number of the sample within its cell, counted from 0, of the given evaluation of a clean run*/
    static int sampleOf(Run clean, int index) {
        int n = 0;
        for (int a = 0; a < index; a++) if (clean.calls.get(a).cell().equals(clean.calls.get(index).cell())) n++;
        return n;
    }

    /*the evaluations of each sample: the attempts that gave no score, then the one that did*/
    static List<List<Call>> samples(List<Call> calls) {
        List<List<Call>> all = new ArrayList<List<Call>>();
        List<Call> cur = new ArrayList<Call>();
        for (Call c : calls) {
            cur.add(c);
            if (c.scored()) {
                all.add(cur);
                cur = new ArrayList<Call>();
            }
        }
        if (!cur.isEmpty()) all.add(cur);
        return all;
    }

    /*the evaluations of each criterion of a run: a criterion is done when 64 blocks are scored*/
    static List<List<Call>> byCriterion(Run r) {
        List<List<Call>> all = new ArrayList<List<Call>>();
        List<Call> cur = new ArrayList<Call>();
        int scored = 0;
        for (Call c : r.calls) {
            cur.add(c);
            if (c.scored() && ++scored == SAMPLES) {
                all.add(cur);
                cur = new ArrayList<Call>();
                scored = 0;
            }
        }
        if (!cur.isEmpty()) all.add(cur);
        return all;
    }

    /*cell (genes x experiments) to the sorted components of the blocks that were scored*/
    static Map<String, List<Double>> scoredByCell(List<Call> calls, int slot) {
        Map<String, List<Double>> m = new TreeMap<String, List<Double>>();
        for (Call c : calls) {
            if (!c.scored()) continue;
            if (!m.containsKey(c.cell())) m.put(c.cell(), new ArrayList<Double>());
            m.get(c.cell()).add(c.second[slot]);
        }
        for (List<Double> l : m.values()) Collections.sort(l);
        return m;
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

    /*median and IQR of each cell, computed by R outside MAK*/
    static Map<String, double[]> direct(Run r, String crit, Map<String, List<Double>> cells) throws Exception {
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
        ProcessBuilder pb = new ProcessBuilder(RSCRIPT, "--vanilla", TEST_DIR + "/fixture/direct_stats.R", in.getPath(), out.getPath());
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
            m.put(f[0] + "x" + f[1], new double[]{Double.parseDouble(f[2]), Double.parseDouble(f[3])});
        }
        return m;
    }
}
