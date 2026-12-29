package DataMining;

import mathy.SimpleMatrix;
import mathy.SimpleMatrixInt;
import mathy.stat;
import org.rosuda.JRI.REXP;
import org.rosuda.JRI.RVector;
import org.rosuda.JRI.Rengine;
import util.*;

import java.io.File;
import java.util.*;


/**
 * User: marcinjoachimiak
 * Date: Feb 26, 2010
 * Time: 10:42:28 AM
 */
public class MakeNull extends Program {
    public final static String version = "0.1";
    boolean debug = false;

    String[] valid_args = {
            "-source", "-intxt", "-infeat", "-inTF", "-ininter", "-inR", "-out", "-gmin", "-gmax",
            "-emin", "-emax", "-nsamp", "-genes", "-seed", "-abs", "-frxnsign", "-chunked", "-crits", "-debug"
    };

    String Rcodepath;
    String inputtxt;
    String inputfeat;
    //String inputinter;
    String inputR;

    String outf, output_file_prefix, output_path;

    REXP Rexpr;
    Rengine Rengine;

    Random rand;
    SampleBlocks sb;

    String samplepath = "_samp/", toppath = "_top/", stdoutpath = "_out/";

    public static int num_samples = 10;
    //x - exps
    public static int expmin = 2;
    public static int expmax = 200 + 1;
    //x - genes
    public static int genemin = 2;
    public static int genemax = 200 + 1;

    final static int REGRESSION_MIN_SAMPLE = 3;

    SimpleMatrix input_data;
    SimpleMatrixInt feat_data;
    //SimpleMatrixInt inter_data;
    SimpleMatrix TFtargetmap = null;


    public double percent_allowed_missing_genes = MINER_STATIC.DEFAULT_percent_allowed_missing_genes;
    public double percent_allowed_missing_exp = MINER_STATIC.DEFAULT_percent_allowed_missing_exps;
    public double percent_allowed_missing_in_block = MINER_STATIC.DEFAULT_percent_allowed_missing_in_block;

    Criterion criterion;

    /*TODO :  These two variables may need to be generalized for all valid bins and data dimensions */
    double gene_sampling_bins = 5;
    double exp_sampling_bins = 5;

    /*TODO fix SELECT_CRIT_LABELS using user specified criteria */
    public String[] SELECT_CRIT_LABELS = {

            //"COR",
            //"CORR",
            //"CORC",

            //"MADR"
/*

            "EUC",
            "EUCR",
            "EUCC",

            "MSE",
            "MSER",
            "MSEC",

            "KENDALL",
            "KENDALLR",
            "KENDALLC",

            "FEM",
            "FEMR",
            "FEMC",
*/


            /*"MEAN",
            "MEDRMEAN",
            "MEDCMEAN",*/

            //"LARS",
            //"LARSRE",
            //"LARSCE",


            //"feat",
            //"MAXTF",///non-R criterion
            //"inter",
            //"MADR",


            /*
            //combined criteria
            "MSER_KENDALL_FEMR",
            "MSEC_KENDALLC_FEMC",
            "MSER_KENDALL_FEMR_inter",
            "MSEC_KENDALLC_FEMC_inter",
            "MSER_KENDALL_FEMR_MAXTF",
            "MSEC_KENDALLC_FEMC_MAXTF",
            "MSER_KENDALL_FEMR_inter_MAXTF",
            "MSEC_KENDALLC_FEMC_inter_MAXTF",

            "MSE_KENDALL",
            "MSER_KENDALL",
            "MSEC_KENDALL",

            "MSE_KENDALL_FEMR",
            "MSE_KENDALL_FEMC",
            "MSER_KENDALL_FEMR",
            "MSEC_KENDALL_FEMC",
            */

    };

    int CRIT_MASTER_IND;
    int CRIT_IND;
    String curCRITlabel;

    HashMap critvalmapExpCrit;

    String[] gene_labels;

    int dataexpmax, datagenemax;
    HashMap sampleHash;

    int genestep = 1;
    int expstep = 1;
    int maxgcount = 0;
    int maxecount = 0;
    double[] genesampling;
    double[] expsampling;
    int[] genesteps_ind;
    int[] expsteps_ind;
    String[] genesteps_ind_str;
    String[] expsteps_ind_str;

    //set to 10% of number of samples or 1
    int MAX_TOPLIST_LEN = 1;
    ValueBlockList topNlist = new ValueBlockList();

    long seed = MINER_STATIC.RANDOM_SEEDS[0];//759820;

    HashMap options;
    boolean[] forceinv = {true, true, true, true, true, true, true};
    int[] use_abs = MoreArray.initArray(3, 0);
    private AssignCrit assignCrit;

    boolean chunked = false;

    boolean useFrxnSign = false;

    boolean[] neednull;

    /*The most redraws one table cell may need. A cell is one criterion at one gene size and
    one experiment size. The next redraw a cell needs ends the run.*/
    final static int MAX_REDRAWS_PER_CELL = 20;
    /*The longest file name, in bytes, that the common file systems take.*/
    final static int MAX_FILE_NAME = 255;
    /*The two reasons for a redraw: R raised an error for the block, or its score is undefined.*/
    final static int BLOCK_FAILURE = 0, UNDEFINED = 1;

    /*Draws the replacement blocks. It never uses the main random stream (rand), so the blocks
    of all other samples are those of a run with no redraw.*/
    SampleBlocks sbRedraw;
    /*The random stream for the redraws of the current sample, or null while it has had none.*/
    Random randRedraw;

    /*The cells that had a redraw, in the order in which they first needed one. A key holds the
    position of the criterion in the run, its label, the gene size and the experiment size.*/
    ArrayList redrawCells = new ArrayList();
    /*For each such cell: the redraws after a block failure and the redraws after an undefined score.*/
    HashMap redrawCounts = new HashMap();
    /*For each such cell that had one: the first R error text.*/
    HashMap redrawFirstError = new HashMap();

    /*Why the last scoring attempt gave no score: the kind, the reason and R's error text.*/
    int attemptKind;
    String attemptReason, attemptRError;
    /*Why the TF score of the block of this attempt is undefined, or null: from the TF helper, for the reason of the redraw.*/
    String tfUndefined;
    /*The block that was scored for the last sample, and its raw criteria.*/
    int[][] scoredBlock;
    double[] scoredCrits;

    /*What the run is working on, for the failure line: the criterion, the cell, the sample, the
    R call in progress and the block. null and -1 mean none.*/
    String atCriterion;
    int atGenes = -1, atExps = -1, atSample = -1;
    String atCall;
    int[][] atBlock;

    /*The stage field of a failure at start-up, before any criterion is worked on.*/
    final static String START_UP = "MakeNull, start-up";
    /*True once every input is checked and the output directories are ready. A run that fails
    before that writes nothing: no redraw report and no other file.*/
    boolean started = false;
    /*The criteria the unchunked path passed by, in the order of the run. A criterion with nonull
    in its label is scored without a null table, so the run owes none for it.*/
    ArrayList passedBy = new ArrayList();
    /*The labels as -crits gave them. AssignCrit shortens some.*/
    String[] givenLabels;


    /**
     * @param args
     */
    public MakeNull(String[] args) {
        //one catch for everything that can end a run, the summary statistics included
        try {
            init(args);

            initRandVar();

            initSampling();
            System.out.println("debug " + debug);
            sb = new SampleBlocks(percent_allowed_missing_in_block, percent_allowed_missing_genes,
                    percent_allowed_missing_exp, datagenemax, dataexpmax, rand, input_data.data, false);//debug);

            System.out.println("version " + version);

            System.out.println("datagenemax " + datagenemax + "\tdataexpmax " + dataexpmax);
            MoreArray.printArray(assignCrit.CRITindex);

            //the last step of start-up. Until here the run has written nothing.
            prepareOutputDirectories();
            started = true;

            if (chunked)
                doChunked();
            else
                doUnchunked();

            atCriterion = null;
            noCell();
            //the report is printed once, with the outcome it was written with
            String report = reportText("ok");
            printReport(report, writeFinalReport(report));

            System.out.println("finished");
            System.exit(0);
        } catch (Throwable t) {
            runFailed(t);
        }
    }

    /**
     * Ends a failed run: the redraw report with the outcome "failed", then the one exit path of
     * MAK (MinerFailure.exitProcess), which prints the failure line on standard error, ends R
     * and exits with the status of the failure: 2 for a bad input, 3 for a file that could not
     * be written, 1 for everything else. The criterion, the cell, the sample number and the
     * redraw count of the cell are in the stage field of that line. Its last field says where
     * the report is: the path of the report as it was written, "unwritable" when it could not
     * be written, or "none" for a run that failed at start-up, which has written nothing and
     * gets no report. Why a report could not be written is said on standard output; the
     * failure line is the only line of the failure on standard error. This method does not
     * return.
     *
     * @param t what ended the run
     */
    private void runFailed(Throwable t) {
        Throwable failure = t;
        try {
            failure = MinerFailure.from(t, null, failureStage(), atCall,
                    atBlock == null ? null : atBlock[0], atBlock == null ? null : atBlock[1]);
        } catch (Throwable e2) {
            //exitProcess then reports t itself
        }
        try {
            recordFailureError(failure);
        } catch (Throwable e2) {
            //the failure line does not depend on the report
        }
        //A run that failed at start-up writes nothing, so it has no report.
        //Otherwise the report is printed once, after it was written or could not be.
        String report = null, written = null;
        if (started) {
            try {
                report = reportText("failed");
                written = writeReport(report);
            } catch (Throwable e2) {
                try {
                    System.out.println("MakeNull could not write its redraw report: " + MinerFailure.describe(e2));
                } catch (Throwable e3) {
                    //the failure line does not depend on this one
                }
            }
            //The line says where the report is. When the failure could not be made a
            //MinerFailure above, there is nothing to set it on and the line reads none.
            try {
                if (failure instanceof MinerFailure)
                    ((MinerFailure) failure).setReport(written != null ? written : MinerFailure.REPORT_UNWRITABLE);
            } catch (Throwable e2) {
                //the failure line does not depend on this field
            }
        }
        try {
            if (report != null)
                printReport(report, written);
        } catch (Throwable e2) {
            //the failure line does not depend on the report
        }
        //The stack trace is printed once. exitProcess prints it for anything that is not a
        //MinerFailure, so it is printed here only when a MinerFailure is handed on.
        if (failure instanceof MinerFailure) {
            try {
                t.printStackTrace(System.out);
            } catch (Throwable e2) {
                //the failure line does not depend on the stack trace
            }
        }
        MinerFailure.exitProcess(failure);
    }

    /**
     * The R error of the failure that ends the run, for the report. A failure outside a scoring
     * attempt (a failed nullRegData <- NULL, a failed summary) is not seen by scoreSample, so
     * its R error is recorded here: for the cell the run is in, when that cell has a row in the
     * report, which it has after a redraw, and no R error yet. A cell with no redraw gets no
     * row, and a failure between two cells belongs to none; the failure line has the R error
     * in every case.
     *
     * @param failure what ends the run
     */
    private void recordFailureError(Throwable failure) {
        if (!(failure instanceof MinerFailure) || atGenes == -1)
            return;
        String rerror = ((MinerFailure) failure).rerror;
        if (rerror == null)
            return;
        rerror = rerror.replace('\n', ' ').replace('\r', ' ').replace('\t', ' ').trim();
        String cell = cellKey(atGenes, atExps);
        if (rerror.length() > 0 && redrawCounts.get(cell) != null && redrawFirstError.get(cell) == null)
            redrawFirstError.put(cell, rerror);
    }

    /**
     * @return where the run is, for the stage field of the failure line: the criterion, the
     *         cell, the sample number (counted from 0, as in the sample labels) and the redraws
     *         the cell has had. A part that does not apply reads "none".
     */
    private String failureStage() {
        String redraws = "none";
        if (atGenes != -1) {
            int[] counts = (int[]) redrawCounts.get(cellKey(atGenes, atExps));
            redraws = "" + (counts == null ? 0 : counts[BLOCK_FAILURE] + counts[UNDEFINED]);
        }
        return "MakeNull, criterion " + (atCriterion == null ? "none" : atCriterion) +
                ", genes " + (atGenes == -1 ? "none" : "" + atGenes) +
                ", experiments " + (atExps == -1 ? "none" : "" + atExps) +
                ", sample " + (atSample == -1 ? "none" : "" + atSample) +
                ", redraws in the cell " + redraws;
    }

    /**
     * @param genes
     * @param exps
     * @return the key of a table cell of the current criterion
     */
    private String cellKey(int genes, int exps) {
        return "" + CRIT_IND + "\t" + atCriterion + "\t" + genes + "\t" + exps;
    }

    /**
     * The cell the run is working on, for the failure line.
     *
     * @param genes
     * @param exps
     */
    private void atCell(int genes, int exps) {
        atGenes = genes;
        atExps = exps;
        atSample = -1;
        atCall = null;
        atBlock = null;
    }

    /**
     * The run is between cells: a failure now names no cell, no sample, no call and no block.
     */
    private void noCell() {
        atGenes = -1;
        atExps = -1;
        atSample = -1;
        atCall = null;
        atBlock = null;
    }

    /**
     * The redraw report of the run. Four lines head it: the outcome; the number of samples for
     * a cell; the criteria that were passed by because their label holds nonull, separated by
     * commas, or none; and the column names. Then one row for each table cell that had a
     * redraw, with the criterion, the gene size, the experiment size, the redraws after a block
     * failure, the redraws after an undefined score, the share of the draws of the cell that
     * were dropped, and the first R error text of the cell: that of a block of the cell that R
     * raised an error for, or that of the failure that ended the run in the cell
     * (recordFailureError). A run with no redraw has the four first lines.
     * <p/>
     * The share is the redraws of the row over the samples for a cell plus those redraws: every
     * redraw is one dropped draw, and a cell is complete when it has its samples. It has four
     * decimal places. In a failed run, the cell in which sampling stopped was not completed
     * and has the word incomplete in place of a share; its redraw counts, and the sample
     * number and the redraws in the failure line, say how far it got. Every other row is a
     * completed cell and has its number.
     *
     * @param outcome ok or failed
     * @return
     */
    private String reportText(String outcome) {
        StringBuffer text = new StringBuffer();
        text.append("outcome\t" + outcome + "\n");
        text.append("samples_per_cell\t" + num_samples + "\n");
        String passed = "";
        for (int a = 0; a < passedBy.size(); a++)
            passed += (a == 0 ? "" : ",") + passedBy.get(a);
        text.append("criteria_passed_by\t" + (passedBy.size() == 0 ? "none" : passed) + "\n");
        text.append("criterion\tgenes\texperiments\tredraws_block_failure\tredraws_undefined\tshare_dropped\tfirst_R_error\n");
        for (int a = 0; a < redrawCells.size(); a++) {
            String cell = (String) redrawCells.get(a);
            int[] counts = (int[]) redrawCounts.get(cell);
            String rerror = (String) redrawFirstError.get(cell);
            int dropped = counts[BLOCK_FAILURE] + counts[UNDEFINED];
            String share = String.format(Locale.ROOT, "%.4f", (double) dropped / (double) (num_samples + dropped));
            //The cell in which a failed run stopped sampling has fewer samples than a cell
            //is to have, possibly none, so it has no share. A failure in a summary or a
            //write comes after sampling, when the run is at no sample.
            if (outcome.equals("failed") && atGenes != -1 && atSample != -1 && cell.equals(cellKey(atGenes, atExps)))
                share = "incomplete";
            text.append(cell.substring(cell.indexOf("\t") + 1) + "\t" + counts[BLOCK_FAILURE] + "\t" + counts[UNDEFINED] +
                    "\t" + share + "\t" + (rerror == null ? "none" : rerror) + "\n");
        }
        return text.toString();
    }

    /**
     * The file name of the report of this run.
     *
     * @return
     * @throws Exception when the digest cannot be computed
     */
    private String reportName() throws Exception {
        return reportName(output_file_prefix, MoreArray.toString(this.use_abs, ""), SELECT_CRIT_LABELS, seed);
    }

    /**
     * The file name of the report. It carries what tells the tables of one run from those of
     * another: the output prefix, the abs setting as the table names have it, the criteria
     * joined by "-" and the seed:
     * <p/>
     * prefix_abs&lt;abs&gt;_redraws_&lt;criteria&gt;_&lt;seed&gt;.txt
     * <p/>
     * A name longer than MAX_FILE_NAME bytes of UTF-8 would be refused by the file system after
     * the tables are complete, so the name is shortened in two steps, and a name that fits is
     * never changed by a later step. First the list of criteria is replaced by their number,
     * "criteria-" and the first 16 hexadecimal digits of the SHA-256 digest of the list. If
     * that name is still too long, the prefix is cut as well, to the most whole characters
     * with which the name has at most MAX_FILE_NAME bytes, and the digest is then taken over
     * everything that was left out: the part of the prefix that was cut off, a "/", which no
     * prefix holds, and the list of criteria. The name is therefore within the limit for every
     * prefix, and two runs that differ in the prefix, the abs setting, the criteria or the seed
     * get different names unless two digests agree. The name holds no table label.
     *
     * @param prefix the output prefix: the part of -out after the last "/"
     * @param abs    the abs setting, as in the table names
     * @param labels the criterion labels of the run
     * @param seed
     * @return
     * @throws Exception when the digest cannot be computed
     */
    final static String reportName(String prefix, String abs, String[] labels, long seed) throws Exception {
        prefix = "" + prefix;
        String list = "";
        for (int a = 0; labels != null && a < labels.length; a++)
            list += (a == 0 ? "" : "-") + labels[a];
        String start = "_abs" + abs + "_redraws_";
        String end = "_" + seed + ".txt";
        String name = prefix + start + list + end;
        if (name.getBytes("UTF-8").length <= MAX_FILE_NAME)
            return name;
        String count = (labels == null ? 0 : labels.length) + "criteria-";
        name = prefix + start + count + digest16(list) + end;
        if (name.getBytes("UTF-8").length <= MAX_FILE_NAME)
            return name;
        //the bytes left for the prefix beside the fixed parts and the 16 digits
        int room = MAX_FILE_NAME - (start + count + end).getBytes("UTF-8").length - 16;
        int cut = 0, bytes = 0;
        while (cut < prefix.length()) {
            int c = prefix.codePointAt(cut);
            int n = c < 0x80 ? 1 : c < 0x800 ? 2 : c < 0x10000 ? 3 : 4;
            if (bytes + n > room)
                break;
            bytes += n;
            cut += Character.charCount(c);
        }
        return prefix.substring(0, cut) + start + count + digest16(prefix.substring(cut) + "/" + list) + end;
    }

    /**
     * @param text
     * @return the first 16 hexadecimal digits of the SHA-256 digest of the UTF-8 bytes of text
     * @throws Exception when the digest cannot be computed
     */
    private final static String digest16(String text) throws Exception {
        byte[] digest = java.security.MessageDigest.getInstance("SHA-256").digest(text.getBytes("UTF-8"));
        String hex = "";
        for (int a = 0; a < 8; a++)
            hex += Integer.toHexString(0x100 + (digest[a] & 0xff)).substring(1);
        return hex;
    }

    /**
     * Writes the report into the _out directory beside the output directory, not among the
     * tables. It is written to a temporary file and then renamed, like every file of a run,
     * so a report under its final name is complete.
     *
     * @param text
     * @return the path of the file
     * @throws Exception when the report cannot be written
     */
    private String writeReport(String text) throws Exception {
        if (output_path == null)
            throw new java.io.IOException("the output path is not known");
        String f = output_path + stdoutpath + reportName();
        StrictFile.write(text, f, tempPath(f));
        return f;
    }

    /**
     * Writes the report of a run that had no failure. The report is a file the run owes, so a
     * report that cannot be written ends the run with the status of a failed write.
     *
     * @param text
     * @return the path of the file
     */
    private String writeFinalReport(String text) {
        try {
            return writeReport(text);
        } catch (Exception e) {
            throw new MinerFailure(MinerFailure.EXIT_OUTPUT_FAILED, null,
                    "could not write the redraw report: " + MinerFailure.describe(e), null, null, null, e);
        }
    }

    /**
     * @return R's last error message after a colon, to end a reason with, or nothing when R
     *         gave no message
     */
    private String rSays() {
        String rerror = lastRError();
        return rerror == null ? "" : ": " + rerror;
    }

    /**
     * A failure at start-up that the input caused: a missing, unreadable or invalid argument
     * or file, or an output directory that cannot be used. It ends the run with status 2.
     *
     * @param reason names the option or the file
     * @param cause  or null
     * @return
     */
    private static MinerFailure badInput(String reason, Throwable cause) {
        return new MinerFailure(MinerFailure.EXIT_BAD_INPUT, START_UP, reason, null, null, null, cause);
    }

    /**
     * Writes a file the run owes: to its temporary file (tempPath), checked, then renamed
     * (StrictFile). A file that cannot be written ends the run with status 3 and a
     * line that names it; no part of it stays under its final name.
     *
     * @param what the kind of file, for the failure line
     * @param path
     * @param text
     */
    private void writeOwed(String what, String path, String text) {
        try {
            StrictFile.write(text, path, tempPath(path));
        } catch (Exception e) {
            throw new MinerFailure(MinerFailure.EXIT_OUTPUT_FAILED, null,
                    "could not write " + what + " " + path + ": " + MinerFailure.describe(e), null, null, null, e);
        }
    }

    /**
     * @param path the final path of a file this run writes
     * @return its temporary file, for the seed and the abs setting of this run
     */
    private String tempPath(String path) {
        return tempPath(path, seed, MoreArray.toString(this.use_abs, ""));
    }

    /**
     * The temporary file of a file a run writes: in the same directory, named by 32
     * hexadecimal digits of a SHA-256 digest, and .part. The digest is taken over the final
     * file name, a slash, the seed, a slash and the abs setting as the table names have it.
     * <p/>
     * The seed and the abs setting are in it because the values file has neither in its
     * name: two runs with the same -out and another seed or abs setting write the same
     * values file, and with a temporary name from the file name alone they would write
     * through one temporary file at the same time.
     * <p/>
     * The name must be one that InterPolateNulls does not take. It reads the directory of the
     * tables and takes every file whose name, in upper case, holds a table label such as
     * EXPR_MSER_MEDIAN; it does not look at the ending. A temporary file that kept the name of
     * its table, left behind by a run that was killed, would be added into the table and
     * counted as one more seed. A name of hexadecimal digits and .part holds no label, no
     * "median" and no "0.5IQR", in any case of the letters. It is the same for one run every
     * time, so what a killed run left is replaced when the run is made again, and it fits
     * wherever a file name of 37 bytes fits.
     *
     * @param path the final path
     * @param seed the seed of the run
     * @param abs  the abs setting of the run, its three values with nothing between them
     * @return
     */
    final static String tempPath(String path, long seed, String abs) {
        File f = new File(path);
        String name = StrictFile.digest(f.getName() + "/" + seed + "/" + abs, 16) + StrictFile.PART;
        String parent = f.getParent();
        return parent == null ? name : new File(parent, name).getPath();
    }

    /**
     * @param i the position of a criterion in the run
     * @return true if the run passes it by: the unchunked path builds no null table for a
     *         criterion with nonull in its label, in upper or lower case, because such a
     *         criterion is scored without one. The chunked path passes none by.
     */
    private boolean isPassedBy(int i) {
        return !chunked && SELECT_CRIT_LABELS[i].toLowerCase().indexOf("nonull") != -1;
    }

    /**
     * @param master the index of a criterion in MINER_STATIC.CRIT_LABELS, counted from 1
     * @return true for the criteria that are sampled over the gene sizes only: feature,
     *         interaction and TF
     */
    private static boolean isSpecialIndex(int master) {
        return master == 166 || master == 167 || master == 41 || master == 40 || master == -10;
    }

    /**
     * @param label   criterion
     * @param kind    median, 0.5IQR, mean or sd
     * @param special true for the tables of a special criterion on the unchunked path, whose
     *                names carry no abs setting
     * @return the path of a table
     */
    private String tablePath(String label, String kind, boolean special) {
        return output_path + "/" + output_file_prefix + (special ? "_" : "_abs" + MoreArray.toString(this.use_abs, "") + "_") +
                MINER_STATIC.EXPR_LABEL + "_" + label + "_" + kind + "_" + seed + ".txt";
    }

    /**
     * @param label
     * @param special as for tablePath
     * @return the path of the ranking file of a criterion
     */
    private String rankingPath(String label, boolean special) {
        return output_path + toppath + output_file_prefix + "_" + (special ? "" : "_abs" + MoreArray.toString(this.use_abs, "") + "_") +
                MINER_STATIC.EXPR_LABEL + "_" + label + "_" + seed + "_top" + MAX_TOPLIST_LEN + ".txt";
    }

    /**
     * @param label
     * @return the path of the values file of a criterion, which the unchunked path writes
     */
    private String valuesPath(String label) {
        return outf + "_" + label + "_vals.txt";
    }

    /**
     * Refuses at start-up a prefix that makes the name of a file the run owes longer than a
     * file system takes. Every such name is known before the first block is scored: the
     * values file, the four tables and the ranking file of each criterion that is not passed
     * by. Refusing here costs no computed table, and no run ends with some of its files.
     */
    private void checkOutputNames() {
        String[] kinds = {"median", "0.5IQR", "mean", "sd"};
        for (int i = 0; i < SELECT_CRIT_LABELS.length; i++) {
            if (isPassedBy(i))
                continue;
            String label = SELECT_CRIT_LABELS[i];
            boolean special = !chunked && isSpecialIndex(assignCrit.CRITindex[i]);
            ArrayList paths = new ArrayList();
            if (!chunked)
                paths.add(valuesPath(label));
            for (int k = 0; k < kinds.length; k++)
                paths.add(tablePath(label, kinds[k], special));
            paths.add(rankingPath(label, special));
            for (int p = 0; p < paths.size(); p++) {
                String name = new File((String) paths.get(p)).getName();
                int bytes = StrictFile.nameBytes(name);
                if (bytes > MAX_FILE_NAME)
                    throw badInput("-out " + outf + ": the file name " + name + ", which the criterion " + label +
                            " needs, has " + bytes + " bytes, and a file name can have " + MAX_FILE_NAME, null);
            }
        }
    }

    /**
     * Creates the output directory, the directory of the ranking files and the directory of
     * the report where they are missing, and checks that each is a directory that can be
     * written. This is the last step of start-up, so a run with a bad input creates none.
     */
    private void prepareOutputDirectories() {
        String[] axdirs = {"", toppath, stdoutpath};
        //first what can be seen without creating anything: something else at the place of a
        //directory, or a directory that is there and cannot be written
        for (int i = 0; i < axdirs.length; i++) {
            File dir = new File(output_path + axdirs[i]);
            if (dir.exists() && !dir.isDirectory())
                throw badInput("-out " + outf + ": the output directory " + dir.getPath() + " is not a directory", null);
            if (dir.isDirectory() && !dir.canWrite())
                throw badInput("-out " + outf + ": the output directory " + dir.getPath() + " cannot be written", null);
        }
        for (int i = 0; i < axdirs.length; i++) {
            File dir = new File(output_path + axdirs[i]);
            if (!dir.exists())
                dir.mkdir();
            if (!dir.isDirectory())
                throw badInput("-out " + outf + ": the output directory " + dir.getPath() + " cannot be created", null);
            if (!dir.canWrite())
                throw badInput("-out " + outf + ": the output directory " + dir.getPath() + " cannot be written", null);
        }
    }

    /**
     * The text of a table as DelimFile.write(String[][], file, xlabels, ylabels, "\t", null,
     * null) writes it, byte for byte: the column labels after a tab, then each row after its
     * label.
     *
     * @param a
     * @param xlabels
     * @param ylabels
     * @return
     */
    private static String tableText(String[][] a, String[] xlabels, String[] ylabels) {
        StringBuffer out = new StringBuffer();
        if (xlabels != null) {
            out.append("\t");
            for (int j = 0; j < xlabels.length; j++)
                out.append(xlabels[j] + (j < xlabels.length - 1 ? "\t" : "\n"));
        }
        for (int i = 0; i < a.length; i++) {
            if (ylabels != null)
                out.append(ylabels[i] + "\t");
            for (int j = 0; j < a[i].length; j++)
                out.append(a[i][j] + (j < a[i].length - 1 ? "\t" : "\n"));
        }
        return out.toString();
    }

    /**
     * The text of the table of a special criterion as DelimFile.write(String[], file, xlabels,
     * null, "\t", null, null) writes it, byte for byte: the column labels after a tab, then
     * the values on one line.
     *
     * @param a
     * @param xlabels
     * @return
     */
    private static String tableText(String[] a, String[] xlabels) {
        StringBuffer out = new StringBuffer();
        if (xlabels != null) {
            out.append("\t");
            for (int j = 0; j < xlabels.length; j++)
                out.append(xlabels[j] + (j < xlabels.length - 1 ? "\t" : "\n"));
        }
        for (int i = 0; i < a.length; i++)
            out.append(a[i] + (i < a.length - 1 ? "\t" : "\n"));
        return out.toString();
    }

    /**
     * The text of a values file as DelimFile.write(ArrayList[][], file, "\t") writes it, byte
     * for byte: one line for each cell, with its two positions and its values.
     *
     * @param a
     * @return
     */
    private static String valuesText(ArrayList[][] a) {
        String newline = System.getProperty("line.separator");
        StringBuffer out = new StringBuffer();
        for (int i = 0; i < a.length; i++) {
            for (int j = 0; j < a[0].length; j++) {
                double[] cur = MoreArray.ArrayListtoDouble(a[i][j]);
                if (cur.length > 0)
                    out.append(i + "\t" + j + "\t" + MoreArray.toString(cur, "\t") + newline);
                else
                    out.append(i + "\t" + j + newline);
            }
        }
        return out.toString();
    }

    /**
     * The text of the values file of a special criterion as DelimFile.write(ArrayList[], file,
     * "\t") writes it, byte for byte: every value followed by a tab, sample by sample, on one
     * line that is not ended.
     *
     * @param a
     * @return
     */
    private static String valuesText(ArrayList[] a) {
        StringBuffer out = new StringBuffer();
        for (int j = 0; j < a[0].size(); j++) {
            for (int i = 0; i < a.length; i++)
                out.append(a[i].get(j) + "\t");
        }
        return out.toString();
    }

    /**
     * Prints the report on standard output, and where it was written.
     *
     * @param text
     * @param f    the path of the file, or null when it could not be written
     */
    private void printReport(String text, String f) {
        System.out.println("MakeNull redraw report");
        System.out.print(text);
        if (f != null)
            System.out.println("output " + f);
    }

    /**
     *
     */
    private void doChunked() {
        boolean geneexp = false;
        for (CRIT_IND = 0; CRIT_IND < assignCrit.CRITindex.length; CRIT_IND++) {

            boolean genecrit = false;
            if (CRIT_MASTER_IND == 166 || CRIT_MASTER_IND == 167 || CRIT_MASTER_IND == 41 || CRIT_MASTER_IND == 40 || CRIT_MASTER_IND == -10) {
                genecrit = true;
            }

            CRIT_MASTER_IND = assignCrit.CRITindex[CRIT_IND];

            double[][] retmean = new double[expsteps_ind.length][genesteps_ind.length];
            double[][] retsd = new double[expsteps_ind.length][genesteps_ind.length];
            double[][] retmedian = new double[expsteps_ind.length][genesteps_ind.length];
            double[][] retIQR = new double[expsteps_ind.length][genesteps_ind.length];

            curCRITlabel = SELECT_CRIT_LABELS[CRIT_IND];
            atCriterion = curCRITlabel;
            noCell();
            System.out.println("CRIT_MASTER_IND " + CRIT_IND + "\t" + CRIT_MASTER_IND + "\t" + curCRITlabel);
            System.out.println("curCRITlabel :" + curCRITlabel + ":\t" +
                    (CRIT_MASTER_IND > 0 ? MINER_STATIC.CRIT_LABELS[CRIT_MASTER_IND - 1] : -1));

            critvalmapExpCrit = new HashMap();
            int gcount = 0;
            int j = genemin;
            while (j < genemax + 1) {
                int ecount = 0;
                int i = expmin;
                //exps
                boolean endexp = false;
                while (i < expmax + 1) {
                    if (debug)
                        System.out.print("" + j + "_" + i + ".");
                    sampleHash = new HashMap();
                    //System.out.println("sampleBlocks");
                    sampleBlocksChunked(i, j);

                    computeCritChunked(i, j, gcount, ecount);
                    //the summaries of this cell; a failure in them names it
                    atCell(j, i);
                    if (genecrit) {
                        /*retmeansd[ecount][gcount] = doSummaryStatSpecialChunked();
                        retmedianIQR[ecount][gcount] = doSummaryStatSpecialChunked();*/
                        double[][] vals = doSummaryStatSpecialChunked();
                        retmean[ecount][gcount] = vals[0][0];
                        retsd[ecount][gcount] = vals[0][1];
                        retmedian[ecount][gcount] = vals[1][0];
                        retIQR[ecount][gcount] = vals[1][1];
                    } else {
                        double[][] vals = doSummaryStatChunked();
                        retmean[ecount][gcount] = vals[0][0];
                        retsd[ecount][gcount] = vals[0][1];
                        retmedian[ecount][gcount] = vals[1][0];
                        retIQR[ecount][gcount] = vals[1][1];
                    }
                    noCell();
                    if ((i + expsampling[i - expmin] >= expmax && !endexp) || genecrit) {
                        i = expmax;
                        endexp = true;
                    } else
                        i += expsampling[i - expmin];
                    ecount++;
                    if (ecount > maxecount)
                        maxecount = ecount;
                }

                if (j + genesampling[j - genemin] >= genemax && !geneexp) {
                    j = genemax;
                    geneexp = true;
                } else
                    j += genesampling[j - genemin];
                gcount++;

                if (gcount > maxgcount)
                    maxgcount = gcount;

            }

            ArrayList one = new ArrayList();
            one.add(retmean);
            one.add(retsd);

            ArrayList two = new ArrayList();
            two.add(retmedian);
            two.add(retIQR);

            if (two != null)
                output(two, "median", "0.5IQR");
            else
                System.out.println("ERROR no output for " + ("median" + "_0.5IQR"));

            if (one != null)
                output(one, "mean", "sd");
            else
                System.out.println("ERROR no output for " + ("mean" + "_sd"));
            //System.out.println("sampleBlocks j " + j + "\t" + genemax + "\tstep " + gcount + "\t" + genesteps_ind.length);
        }
    }

    /*public MakeNull(String[] args) {

        assignCrit = new AssignCrit(SELECT_CRIT_LABELS);

        init(args);

        initRandVar();

        initSampling();
        System.out.println("debug " + debug);
        sb = new SampleBlocks(percent_allowed_missing_in_block, percent_allowed_missing_genes,
                percent_allowed_missing_exp, datagenemax, dataexpmax, rand, input_data.data, false);//debug);

        System.out.println("version " + version);
        //blocks = MoreArray.initArrayList(expsteps_ind.length, genesteps_ind.length);
        doUnchunked();
    }*/
    private void doUnchunked() {
        sampleHash = new HashMap();
        System.out.println("sampleBlocks");
        sampleBlocks();

        System.out.println("datagenemax " + datagenemax + "\tdataexpmax " + dataexpmax);
        MoreArray.printArray(assignCrit.CRITindex);
        for (CRIT_IND = 0; CRIT_IND < assignCrit.CRITindex.length; CRIT_IND++) {
            CRIT_MASTER_IND = assignCrit.CRITindex[CRIT_IND];
            System.out.println("CRIT_IND " + CRIT_IND);
            System.out.println("SELECT_CRIT_LABELS " + MoreArray.toString(SELECT_CRIT_LABELS, ","));
            System.out.println("assignCrit.CRITindex " + MoreArray.toString(assignCrit.CRITindex, ","));
            curCRITlabel = SELECT_CRIT_LABELS[CRIT_IND];
            atCriterion = curCRITlabel;
            noCell();

            if (!isPassedBy(CRIT_IND)) {
                //if (curCRITlabel.indexOf("LARS") == -1) {
                System.out.println("CRIT_MASTER_IND " + CRIT_IND + "\t" + CRIT_MASTER_IND + "\t" + curCRITlabel);
                System.out.println("curCRITlabel :" + curCRITlabel + ":\t" +
                        (CRIT_MASTER_IND > 0 ? MINER_STATIC.CRIT_LABELS[CRIT_MASTER_IND - 1] : -1));

                critvalmapExpCrit = new HashMap();
                computeCrit();
                if (CRIT_MASTER_IND == 166 || CRIT_MASTER_IND == 167 || CRIT_MASTER_IND == 41 || CRIT_MASTER_IND == 40 || CRIT_MASTER_IND == -10)
                    doSummaryStatSpecial();
                else
                    doSummaryStat();
            } else {
                //no null table is owed for this criterion; the report names it
                passedBy.add(curCRITlabel);
                System.out.println("passed by, no null table is owed: " + curCRITlabel);
            }
            //} else
            //    System.out.println("omitting LARS criteria");
        }

        //save sample random_sizes numbers to a file -- currently generates a file which is too large for hardware
            /*int ecount = expmin;
            int gcount = genemin;
            for (int expind = 0; expind < blocks.length; expind++) {
                for (int geneind = 0; geneind < blocks[0].length; geneind++) {
                    ValueBlockList vbl = new ValueBlockList();
                    System.out.println("writing samples " + expind + "\t" + geneind + "\t" + expsampling.length + "\t" + genesampling.length);
                    int size = blocks[expind][geneind].size();
                    System.out.println("writing samples " + size);
                    for (int i = 0; i < size; i++) {
                        ValueBlock vb = new ValueBlock((ValueBlockPre) blocks[expind][geneind].get(i));
                        vbl.add(vb);
                    }
                    try {
                        int pid = getPID();
                        String s = outf + samplepath + "_" + expind + "_" + geneind + "__" + ecount + "_" + gcount + "_" + pid + "_samples.txt";
                        System.out.println("writing samples " + s);
                        String samples = vbl.toString(ValueBlock.toStringShortColumns());
                        util.TextFile.write(samples, s);
                    } catch (Exception e) {
                        e.printStackTrace();
                    }
                    gcount += genesampling[geneind];
                }
                ecount += expsampling[expind];
            }*/
    }


    /**
     * "-source", "-intxt", "-infeat","-inR", "-out", "-gmin", "-gmax",
     * "-emin", "-emax", "-nsamp", "-inTF", "-genes", "-seed"
     *
     * @param args
     */
    private void init(String[] args) {
        MoreArray.printArray(args);

        try {
            options = MapArgOptions.maptoMap(args, valid_args);
        } catch (RuntimeException e) {
            throw badInput("the arguments cannot be read; the last option may have no value: " + MinerFailure.describe(e), e);
        }

        if (options.get("-source") != null) {
            Rcodepath = (String) options.get("-source");
        }
        if (options.get("-intxt") != null) {
            inputtxt = (String) options.get("-intxt");
        }
        if (options.get("-infeat") != null) {
            inputfeat = (String) options.get("-infeat");
        }
        /*if (options.get("-ininter") != null) {
            inputinter = (String) options.get("-ininter");
        }*/
        if (options.get("-inR") != null) {
            inputR = (String) options.get("-inR");
        }
        if (options.get("-out") != null) {
            outf = (String) options.get("-out");
        }
        if (options.get("-gmin") != null) {
            genemin = wholeNumber("-gmin");
        }
        if (options.get("-gmax") != null) {
            genemax = wholeNumber("-gmax");
        }
        if (options.get("-emin") != null) {
            expmin = wholeNumber("-emin");
        }
        if (options.get("-emax") != null) {
            expmax = wholeNumber("-emax");
        }
        if (options.get("-nsamp") != null) {
            num_samples = wholeNumber("-nsamp");
            int i = (int) ((double) num_samples / 10.0);
            if (i > 0)
                MAX_TOPLIST_LEN = i;
        }
        if (options.get("-seed") != null) {
            seed = wholeNumber("-seed");
        }
        if (options.get("-abs") != null) {
            String s = (String) options.get("-abs");
            System.out.println("use_abs str " + s);
            if (s.equalsIgnoreCase("T") || s.equalsIgnoreCase("true") ||
                    s.equalsIgnoreCase("y") || s.equalsIgnoreCase("yes")) {
                use_abs = MoreArray.initArray(3, 1);
            } else if (s.equalsIgnoreCase("F") || s.equalsIgnoreCase("false") ||
                    s.equalsIgnoreCase("n") || s.equalsIgnoreCase("no")) {
                use_abs = MoreArray.initArray(3, 0);
            } else {
                //Anything else is a list of exactly three values of 0 or 1. A list of another
                //length, or with another value, used to be taken as it was, and a single
                //value used to leave the default in place without a message.
                String[] parts = s.split(",", -1);
                boolean three = parts.length == 3;
                for (int a = 0; three && a < parts.length; a++)
                    three = parts[a].equals("0") || parts[a].equals("1");
                if (!three)
                    throw badInput("-abs " + s + ": it takes T, F or three values of 0 or 1 separated by commas, such as 0,1,0", null);
                use_abs = new int[]{Integer.parseInt(parts[0]), Integer.parseInt(parts[1]), Integer.parseInt(parts[2])};
                System.out.println("use_abs ar " + MoreArray.toString(use_abs));
            }
        }
        System.out.println("debug bf " + debug);
        if (options.get("-debug") != null) {
            String s = (String) options.get("-debug");
            debug = StringUtil.isTrueorYes(s);
            System.out.println("debug af " + debug);
        }
        if (options.get("-chunked") != null) {
            String s = (String) options.get("-chunked");
            chunked = StringUtil.isTrueorYes(s);
            System.out.println("chunked " + chunked);
        }
        if (options.get("-frxnsign") != null) {
            String s = (String) options.get("-frxnsign");
            useFrxnSign = StringUtil.isTrueorYes(s);
            System.out.println("frxnsign " + useFrxnSign);
        }
        if (options.get("-crits") != null) {
            String s = (String) options.get("-crits");
            if (s.indexOf("_") == -1 && s.indexOf(",") == -1) {
                int index = StringUtil.getFirstEqualsIgnoreCaseIndex(MINER_STATIC.CRIT_LABELS, s);
                SELECT_CRIT_LABELS = new String[1];
                SELECT_CRIT_LABELS[0] = s;
                System.out.println("crit " + s + "\t" + index);
            } else if (s.indexOf("_") != -1) {
                String[] ar = s.split("_");
                SELECT_CRIT_LABELS = new String[ar.length];
                for (int z = 0; z < ar.length; z++) {
                    int index = StringUtil.getFirstEqualsIgnoreCaseIndex(MINER_STATIC.CRIT_LABELS, ar[z]);
                    SELECT_CRIT_LABELS[z] = ar[z];
                    System.out.println("crit " + s + "\t" + index);
                }
            } else if (s.indexOf(",") != -1) {
                String[] ar = s.split(",");
                SELECT_CRIT_LABELS = new String[ar.length];
                for (int z = 0; z < ar.length; z++) {
                    int index = StringUtil.getFirstEqualsIgnoreCaseIndex(MINER_STATIC.CRIT_LABELS, ar[z]);
                    SELECT_CRIT_LABELS[z] = ar[z];
                    System.out.println("crit " + s + "\t" + index);
                }
            }
        }

        //From here on: the checks of the input, in three steps. First what the arguments alone
        //show, then that every input file is there, then the files themselves. Nothing is
        //written before the last check has passed (prepareOutputDirectories); a failure ends
        //the run with status 2 and a line that names the option or the file.
        if (Rcodepath == null)
            throw badInput("-source is missing: the R methods file", null);
        if (inputtxt == null)
            throw badInput("-intxt is missing: the expression matrix as text", null);
        if (inputR == null)
            throw badInput("-inR is missing: the expression matrix as an R data file", null);
        if (outf == null)
            throw badInput("-out is missing: the output directory and prefix", null);

        //with fewer than two samples a cell has no standard deviation, and with none no value
        if (num_samples < 2)
            throw badInput("-nsamp " + num_samples + ": a cell needs at least 2 samples", null);

        if (genemin < 1 || expmin < 1)
            throw badInput("-gmin " + genemin + " -emin " + expmin + ": the smallest size is 1", null);
        //a range of 1 or 2 gives a sampling step of 0, with which initSampling never ends
        if (genemax - genemin < 3)
            throw badInput("-gmin " + genemin + " -gmax " + genemax + ": the gene sizes must span at least 3", null);
        if (expmax - expmin < 3)
            throw badInput("-emin " + expmin + " -emax " + expmax + ": the experiment sizes must span at least 3", null);

        System.out.println("SELECT_CRIT_LABELS");
        MoreArray.printArray(SELECT_CRIT_LABELS);
        if (SELECT_CRIT_LABELS == null || SELECT_CRIT_LABELS.length == 0)
            throw badInput("-crits is missing: there is no criterion to build a null table for", null);
        givenLabels = (String[]) SELECT_CRIT_LABELS.clone();
        assignCrit = new AssignCrit(SELECT_CRIT_LABELS);
        //AssignCrit gives a label it does not know the index 0, with which the run used to go
        //on and write tables of zeros under that label
        for (int i = 0; i < assignCrit.CRITindex.length; i++) {
            if (assignCrit.CRITindex[i] == 0)
                throw badInput("-crits " + options.get("-crits") + ": " +
                        (givenLabels[i].length() == 0 ? "an empty criterion label" : "the criterion label " + givenLabels[i] + " is not known"), null);
        }
        //A criterion that is scored needs its input. Without a TF map the TF part stayed at
        //zero, and without the gene labels the TF helper ended the process with status 0.
        boolean needsTF = false;
        for (int i = 0; i < assignCrit.CRITindex.length; i++) {
            if (isPassedBy(i))
                continue;
            if (assignCrit.CRITTF[i] == 1) {
                needsTF = true;
                if (options.get("-inTF") == null)
                    throw badInput("the criterion " + givenLabels[i] + " needs a TF map, and there is no -inTF", null);
                if (options.get("-genes") == null)
                    throw badInput("the criterion " + givenLabels[i] + " needs the gene labels, and there is no -genes", null);
            }
            if ((assignCrit.CRITindex[i] == 166 || assignCrit.CRITindex[i] == 167) && inputfeat == null)
                throw badInput("the criterion " + givenLabels[i] + " needs a feature matrix, and there is no -infeat", null);
        }

        int lastind = outf.lastIndexOf("/");
        output_path = outf.substring(0, lastind != -1 ? lastind : outf.length());
        output_file_prefix = outf.substring(lastind + 1);
        checkOutputNames();

        System.out.println("init g " + genemin + "\t" + genemax);
        System.out.println("init e " + expmin + "\t" + expmax);

        inputFile("-source");
        inputFile("-intxt");
        inputFile("-inR");
        inputFile("-infeat");
        inputFile("-inTF");
        inputFile("-genes");

        if (options.get("-inTF") != null) {
            String path = (String) options.get("-inTF");
            try {
                TFtargetmap = InitRandVar.loadTFranks(path);
                System.out.println("TFtargetmap " + TFtargetmap.xlabels.length + "\t" + TFtargetmap.ylabels.length);
            } catch (RuntimeException e) {
                throw badInput("-inTF " + path + ": the file cannot be read as a TF map: " + MinerFailure.describe(e), e);
            }
            //System.out.println("TFtargetmap.ylabels " + MoreArray.toString(TFtargetmap.ylabels, ","));
        }
        if (options.get("-genes") != null) {
            String path = (String) options.get("-genes");
            try {
                String[][] sarray = TabFile.readtoArray(path);
                int col = 2;

                System.out.println("gene_labels " + col + "\t" + MoreArray.toString(sarray[1]));
                gene_labels = MoreArray.replaceAll(MoreArray.extractColumnStr(sarray, col), "\"", "");
                System.out.println("gene_labels " + gene_labels.length + "\t" + MoreArray.toString(gene_labels, ","));
            } catch (RuntimeException e) {
                throw badInput("-genes " + path + ": the file cannot be read as gene labels: " + MinerFailure.describe(e), e);
            }
        }

        try {
            input_data = new SimpleMatrix(inputtxt);
        } catch (RuntimeException e) {
            throw badInput("-intxt " + inputtxt + ": the file cannot be read as a matrix: " + MinerFailure.describe(e), e);
        }
        if (input_data.data == null || input_data.data.length == 0 || input_data.data[0] == null || input_data.data[0].length == 0)
            throw badInput("-intxt " + inputtxt + ": the file holds no matrix", null);

        if (inputfeat != null) {
            try {
                feat_data = new SimpleMatrixInt(inputfeat);
            } catch (RuntimeException e) {
                throw badInput("-infeat " + inputfeat + ": the file cannot be read as a matrix: " + MinerFailure.describe(e), e);
            }
            if (feat_data.data == null || feat_data.data.length == 0 || feat_data.data[0] == null)
                throw badInput("-infeat " + inputfeat + ": the file holds no matrix", null);

            System.out.println("read feat_data " + feat_data.data.length + "\t" + feat_data.data[0].length);
        }

       /* if (inputinter != null) {
            inter_data = new SimpleMatrixInt(inputinter);
            System.out.println("read inter_data " + inter_data.data.length + "\t" + inter_data.data[0].length);
        }*/


        //genes
        datagenemax = input_data.data.length;
        //exps
        dataexpmax = input_data.data[0].length;


        if (feat_data != null && datagenemax != feat_data.data.length) {
            System.out.println("expression and feature data gene axis do not match.");
            throw badInput("-infeat " + inputfeat + ": the feature matrix has " + feat_data.data.length +
                    " genes and the expression matrix of -intxt has " + datagenemax, null);
        }

        /*if (inter_data != null && datagenemax != inter_data.data.length) {
            System.out.println("expression and interaction data gene axis do not match.");
            System.exit(0);
        }*/

        if (genemax > datagenemax) {
            System.out.println("genemax > datagenemax " + genemax + " > " + datagenemax);
            throw badInput("-gmax " + genemax + ": the expression matrix of -intxt has " + datagenemax + " genes", null);
        }
        if (expmax > dataexpmax) {
            System.out.println("expmax > dataexpmax " + expmax + " > " + dataexpmax);
            throw badInput("-emax " + expmax + ": the expression matrix of -intxt has " + dataexpmax + " experiments", null);
        }

        //The TF helper looks up the label of every gene of a block. A missing label made it
        //end the process with status 0; with a label for every gene it cannot get there.
        if (needsTF) {
            if (TFtargetmap == null || TFtargetmap.ylabels == null)
                throw badInput("-inTF " + options.get("-inTF") + ": the TF map has no gene labels", null);
            if (gene_labels == null || gene_labels.length < datagenemax)
                throw badInput("-genes " + options.get("-genes") + ": it has " + (gene_labels == null ? 0 : gene_labels.length) +
                        " gene labels and the expression matrix of -intxt has " + datagenemax + " genes", null);
            for (int i = 0; i < datagenemax; i++) {
                if (gene_labels[i] == null)
                    throw badInput("-genes " + options.get("-genes") + ": gene " + (i + 1) + " has no label", null);
            }
        }

        /*TODO disable this feature */
    /*    if (SELECT_CRIT_LABELS == null || SELECT_CRIT_LABELS.length == 0) {
            System.out.println("WARNING WARNING WARNING");
            System.out.println("USING ALL CRITERIA!!! ... except inter and feat and maxtf");

            ArrayList ar = new ArrayList();
            for (int i = 0; i < MINER_STATIC.CRIT_LABELS.length; i++) {
                //filter out inter and feat
                if (MINER_STATIC.CRIT_LABELS[i].indexOf("inter") == -1
                        && MINER_STATIC.CRIT_LABELS[i].indexOf("feat") == -1
                        && MINER_STATIC.CRIT_LABELS[i].indexOf("noninvert") == -1
                        && MINER_STATIC.CRIT_LABELS[i].indexOf("MAXTF") == -1) {
                    ar.add(MINER_STATIC.CRIT_LABELS[i]);
                }
            }
            SELECT_CRIT_LABELS = MoreArray.ArrayListtoString(ar);
        }*/

        neednull = new boolean[7];
        for (int i = 0; i < neednull.length; i++) {
            neednull[i] = false;
        }
    }

    /**
     * @param option an option that was given and takes a whole number
     * @return its value
     */
    private int wholeNumber(String option) {
        String value = (String) options.get(option);
        try {
            return Integer.parseInt(value);
        } catch (NumberFormatException e) {
            throw badInput(option + " " + value + ": it takes a whole number", e);
        }
    }

    /**
     * An input file that was given must be a regular file that can be read.
     *
     * @param option
     */
    private void inputFile(String option) {
        String path = (String) options.get(option);
        if (path == null)
            return;
        File f = new File(path);
        if (!f.exists())
            throw badInput(option + " " + path + ": there is no such file", null);
        if (!f.isFile())
            throw badInput(option + " " + path + ": it is not a regular file", null);
        if (!f.canRead())
            throw badInput(option + " " + path + ": the file cannot be read", null);
    }

    /**
     *
     */
    private double[][] doSummaryStatChunked() {

        double[][] ret = new double[2][2];
        ret[0] = meanAndSDExpCritChunked(true);
        ret[1] = meanAndSDExpCritChunked(false);

        /*if (retexp2 != null)
            output(retexp2, "mean", "sd");
        else
            System.out.println("ERROR no output for " + ("mean" + "_sd"));*/

        return ret;
    }

    /**
     *
     */
    private void doSummaryStat() {
        //a criterion with no value for any cell cannot have its tables: the run ends
        ArrayList retexp1 = meanAndSDExpCrit(true);
        if (retexp1 != null)
            output(retexp1, "median", "0.5IQR");
        else
            throw noValues("median and 0.5IQR");

        ArrayList retexp2 = meanAndSDExpCrit(false);
        if (retexp2 != null)
            output(retexp2, "mean", "sd");
        else
            throw noValues("mean and sd");
    }

    /**
     * @param tables the pair of tables that cannot be built
     * @return the failure for a criterion that has no value for any cell. With at least two
     *         samples for a cell, and every sample scored or the run ended, this is not
     *         expected; it used to print a message and go on without the tables.
     */
    private MinerFailure noValues(String tables) {
        return MinerFailure.score("no cell of the criterion has a value, so its tables named " + tables + " cannot be built",
                null, null, null, null, null);
    }

    /**
     *
     */
    private double[][] doSummaryStatSpecialChunked() {
        double[][] ret = new double[2][2];
        ret[0] = meanAndSDExpCritSpecialChunked(true);
           /*if (retexp1 != null)
               outputSpecial(retexp1, "median", "0.5IQR");
           else
               System.out.println("ERROR no output for " + ("median" + "_0.5IQR"));
            */
        ret[1] = meanAndSDExpCritSpecialChunked(false);
           /*if (retexp2 != null)
               outputSpecial(retexp2, "mean", "sd");
           else
               System.out.println("ERROR no output for " + ("mean" + "_sd"));*/
        return ret;
    }

    /**
     *
     */
    private void doSummaryStatSpecial() {
        ArrayList retexp1 = meanAndSDExpCritSpecial(true);
        if (retexp1 != null)
            outputSpecial(retexp1, "median", "0.5IQR");
        else
            throw noValues("median and 0.5IQR");

        ArrayList retexp2 = meanAndSDExpCritSpecial(false);
        if (retexp2 != null)
            outputSpecial(retexp2, "mean", "sd");
        else
            throw noValues("mean and sd");
    }


    /**
     *
     */
    private void initSampling() {

        int gene_range = genemax - genemin;
        ArrayList genesamples = new ArrayList();
        int interval = (int) stat.roundUp(gene_range / gene_sampling_bins, 0);
        System.out.println("initSampling gene_range " + genemin + "\t" + genemax + "\t" + gene_range +
                "\tgene_sampling_bins " + gene_sampling_bins + "\tinterval " + interval);
        int curdist = 0;
        double curstep = 1;//gene_sampling_bins;
        //for (int i = gene_range; i > -1;) {
        for (int i = 0; i < gene_range; ) {
            if (curdist >= interval) {
                genesamples.add(curstep);
                //genesampling[i] = curstep;
                System.out.println("g initSampling g >= " + i + "\tcurstep " + curstep);
                System.out.println("g initSampling g >= interval, gene i " +
                        i + "\tcurdist " + curdist + "\tcurstep " + curstep + "\tgenestep " + genestep);
                curdist = 0;
                curstep += genestep;
            } else {
                System.out.println("g initSampling g < interval, gene i " +
                        i + "\tcurdist " + curdist + "\tcurstep " + curstep + "\tgenestep " + genestep);
                curdist += curstep;
                for (int j = i; j > Math.max(i - curstep, -1); j--) {
                    genesamples.add(curstep);
                    //genesampling[j] = curstep;
                    System.out.println("g initSampling g < " + j + "\tcurstep " + curstep + "\tsize " + genesamples.size());
                }
                i += curstep;
            }
        }
        genesampling = MoreArray.ArrayListtoDouble(genesamples);//new double[gene_range + 2];

        int exp_range = expmax - expmin;
        ArrayList expsamples = new ArrayList();
        interval = (int) stat.roundUp(exp_range / exp_sampling_bins, 0);
        System.out.println("e initSampling exp_range " + exp_range +
                "\tsampling_bins " + exp_sampling_bins + "\tinterval " + interval);
        curdist = 0;
        curstep = 1;//exp_sampling_bins;
        //for (int i = exp_range; i > -1;) {
        for (int i = 0; i < exp_range; ) {
            if (curdist >= interval) {
                expsamples.add(curstep);
                //expsampling[i] = curstep;
                System.out.println("e initSampling e >= " + i + "\tcurstep " + curstep);
                System.out.println("e initSampling e >= interval, exp i " +
                        i + "\tcurdist " + curdist + "\tcurstep " + curstep + "\texpstep " + expstep);
                curdist = 0;
                curstep += expstep;
            } else {
                System.out.println("e initSampling e < interval, exp i " +
                        i + "\tcurdist " + curdist + "\tcurstep " + curstep + "\texpstep " + expstep);
                curdist += curstep;
                for (int j = i; j > Math.max(i - curstep, -1); j--) {
                    expsamples.add(curstep);
                    //expsampling[j] = curstep;
                    System.out.println("e initSampling e < " + j + "\tcurstep " + curstep + "\tsize " + expsamples.size());
                }
                i += curstep;
            }
        }

        expsampling = MoreArray.ArrayListtoDouble(expsamples);//new double[exp_range + 2];

        System.out.println("genesampling");
        MoreArray.printArray(genesampling);
        System.out.println("expsampling");
        MoreArray.printArray(expsampling);

        System.out.println("sizes sample g " + genesampling.length + "\te " + expsampling.length);
        System.out.println("sizes range g " + (genemax - genemin) + "\te " + (expmax - expmin));

        ArrayList genesteps = new ArrayList();
        ArrayList expsteps = new ArrayList();
        int j = 0;
        int jcount = 0;
        //for (j = genemax; j > genemin - 1;) {
        for (j = genemin; j < genemax + 1; ) {
            genesteps.add(new Integer(j));
            String sample_val = "null";
            try {
                sample_val = "" + genesampling[j - genemin];
            } catch (Exception e) {
                e.printStackTrace();
            }
            System.out.println("gene sampling " + j + "\t" + jcount + "\t" +
                    (j - genemin) + "\t" + genesampling.length + "\tsample_val " + sample_val);
            j += genesampling[j - genemin];
            jcount++;
        }

        int last = (Integer) genesteps.get(genesteps.size() - 1);
        if (last < genemax)
            genesteps.add(new Integer(genemax));

        int i = 0;
        int icount = 0;
        //for (i = expmax; i > expmin - 1;) {
        for (i = expmin; i < expmax + 1; ) {
            expsteps.add(new Integer(i));
            System.out.println("exp sampling " + i + "\t" + icount + "\t" + expsampling[i - expmin]);
            i += expsampling[i - expmin];
            icount++;
        }

        int laste = (Integer) expsteps.get(expsteps.size() - 1);
        if (laste < expmax)
            expsteps.add(new Integer(expmax));

        genesteps_ind = MoreArray.ArrayListtoInt(genesteps);
        expsteps_ind = MoreArray.ArrayListtoInt(expsteps);
        System.out.println("genesteps_ind CRIT_LEN " + genesteps_ind.length +
                "\tsampling " + genesampling.length + "\t" + jcount);
        System.out.println("expsteps_ind CRIT_LEN " + expsteps_ind.length +
                "\tsampling " + expsampling.length + "\t" + icount);

        genesteps_ind_str = MoreArray.toStringArray(genesteps_ind);//MoreArray.reverse(MoreArray.toStringArray(genesteps_ind));
        expsteps_ind_str = MoreArray.toStringArray(expsteps_ind);//MoreArray.reverse(MoreArray.toStringArray(expsteps_ind));

        System.out.println("genesteps_ind_str");
        MoreArray.printArray(genesteps_ind_str);
        System.out.println("expsteps_ind_str");
        MoreArray.printArray(expsteps_ind_str);
    }


    /**
     *
     */
    private void sampleBlocksChunked(int i, int j) {
        //System.out.print(".");
                /*if (debug)
                    System.out.println("sampleBlocks " + i + "\t" + j + "\t" +
                            ecount + "\t" + gcount);*/
        for (int a = 0; a < num_samples; a++) {
            sampleOneBlock(j, i, a);
        }
        //System.out.println("sampleBlocks done");
    }

    /**
     *
     */
    private void sampleBlocks() {
        int gcount = 0;
        //genes
        boolean geneexp = false;
        int j = genemin;
        while (j < genemax + 1) {
            int ecount = 0;
            int i = expmin;
            //exps
            boolean endexp = false;
            while (i < expmax + 1) {
                if (debug)
                    System.out.print(".");
                if (debug)
                    System.out.println("sampleBlocks " + i + "\t" + j + "\t" +
                            ecount + "\t" + gcount);
                for (int a = 0; a < num_samples; a++) {
                    sampleOneBlock(j, i, a);
                }
                if (i + expsampling[i - expmin] >= expmax && !endexp) {
                    i = expmax;
                    endexp = true;
                } else
                    i += expsampling[i - expmin];
                ecount++;
            }
            if (j + genesampling[j - genemin] >= genemax && !geneexp) {
                j = genemax;
                geneexp = true;
            } else
                j += genesampling[j - genemin];
            gcount++;
            //System.out.println("sampleBlocks j " + j + "\t" + genemax + "\tstep " + gcount + "\t" + genesteps_ind.length);
        }
        System.out.println("sampleBlocks done");
    }

    /**
     * @param g
     * @param e
     */
    private void sampleOneBlock(int g, int e, int count) {
        boolean stop = false;
        while (!stop) {
            //System.out.println("sampleOneBlock " + aboveNaNThreshold + "\t" + aboveNaNThresholdGene + "\t" + aboveNaNThresholdExp);
            //System.out.print(".");
            int[][] sample = sb.sampleRetInt(g, e, false);//debug);
            String label = "" + e + "_" + g + "__" + count;
            /*if (debug) {
                System.out.println("sampleOneBlock " + label);
                System.out.println("sampleOneBlock g " + sample[0].length);
                System.out.println("sampleOneBlock e " + sample[1].length);
            }*/
            if (sample != null && sample[0] != null && sample[1] != null) {
                sampleHash.put(label, sample);
                stop = true;
                if (debug) {
                    //System.out.println("sampleHash added " + label);
                    //System.out.println("sampleHash added 0 "+MoreArray.toString(sample[0], ","));
                    //System.out.println("sampleHash added 1 "+MoreArray.toString(sample[1], ","));
                }
            }
            if (sample == null) {
                System.out.println("sampleHash is NULL " + label);
            } else if (sample[0] == null) {
                System.out.println("sampleHash genes ind 0 is NULL " + label);
            } else if (sample[1] == null) {
                System.out.println("sampleHash exp ind 1 is NULL " + label);
            }
        }
    }

    /**
     * @param retexp
     */

    private void output(ArrayList retexp, String mlabel, String vlabel) {
        //every file is one the run owes: a write that fails ends the run (writeOwed)
        double[][] meanExpcrit = (double[][]) retexp.get(0);
        String f1 = tablePath(curCRITlabel, mlabel, false);
        writeOwed("the table", f1, tableText(MoreArray.toString(meanExpcrit, "", ""), genesteps_ind_str, expsteps_ind_str));
        System.out.println("output " + f1);

        double[][] sdExpcrit = (double[][]) retexp.get(1);
        String f3 = tablePath(curCRITlabel, vlabel, false);
        writeOwed("the table", f3, tableText(MoreArray.toString(sdExpcrit, "", ""), genesteps_ind_str, expsteps_ind_str));
        System.out.println("output " + f3);

        String f4 = rankingPath(curCRITlabel, false);
        System.out.println("output " + f4);
        String sftop100 = topNlist.toString(MINER_STATIC.HEADER_VBL);//ValueBlock.toStringShortColumns());
        writeOwed("the ranking file", f4, sftop100);
    }

    /**
     * @param retexp
     */

    private void outputSpecial(ArrayList retexp, String mlabel, String vlabel) {
        //every file is one the run owes: a write that fails ends the run (writeOwed)
        double[] meanExpcrit = (double[]) retexp.get(0);
        String f1 = tablePath(curCRITlabel, mlabel, true);
        writeOwed("the table", f1, tableText(MoreArray.toStringArray(meanExpcrit), genesteps_ind_str));
        System.out.println("output special " + f1);

        double[] sdExpcrit = (double[]) retexp.get(1);
        String f3 = tablePath(curCRITlabel, vlabel, true);
        writeOwed("the table", f3, tableText(MoreArray.toStringArray(sdExpcrit), genesteps_ind_str));
        System.out.println("output special " + f3);

        String f4 = rankingPath(curCRITlabel, true);
        System.out.println("output special " + f4 + "\t" + topNlist.size());
        String sftop100 = topNlist.toString(MINER_STATIC.HEADER_VBL);//ValueBlock.toStringShortColumns());
        writeOwed("the ranking file", f4, sftop100);
    }

    /**
     *
     */
    private void computeCritChunked(int i, int j, int gcount, int ecount) {
        if (debug)
            System.out.println("computeCritChunked");
        criterion = new Criterion(CRIT_MASTER_IND,
                assignCrit.CRITmean[CRIT_IND] == 1 ? true : false, true, use_abs,
                assignCrit.CRITTF[CRIT_IND] == 1 ? true : false, forceinv, false, useFrxnSign, debug);
        //int gcount = 0;
        //for (int j = genemax; j > genemin - 1;) {
        //boolean endgene = false;
        //for (int j = genemin; j < genemax + 1; ) {
        //int ecount = 0;
        if (debug)
            System.out.print("-");
        //for gene-only criteria
        boolean isSpecialCrit = CRIT_MASTER_IND == 166 || CRIT_MASTER_IND == 167 ||
                CRIT_MASTER_IND == 41 || CRIT_MASTER_IND == 40 || CRIT_MASTER_IND == -10;
        //int expstart = isSpecialCrit ? expmax : expmin;
        //boolean endexp = false;
        //for (int i = expstart; i > expmin - 1;) {
        //for (int i = expstart; i < expmax + 1; ) {
        //System.out.print(j+"_"+i+" ");
        //System.out.println("gene " + j + "\texp " + i);
        for (int ns = 0; ns < num_samples; ns++) {
            String label = "" + i + "_" + j + "__" + ns;
            int[][] VBPInitial = (int[][]) sampleHash.get(label);
            if (debug) {
                System.out.println("computeCritChunked CRIT_MASTER_IND " + CRIT_MASTER_IND +
                        "\tsize exps " + i + "\tgenes " + j + "\t" + label);
                        /*try {
                            System.out.println("computeCrit VBPInitial 0 " + MoreArray.toString(VBPInitial[0], ","));

                        } catch (Exception e) {
                            System.out.println("computeCrit VBPInitial 0 is NULL " + label);
                            e.printStackTrace();
                        }
                        try {
                            System.out.println("computeCrit VBPInitial 1 " + MoreArray.toString(VBPInitial[1], ","));
                        } catch (Exception e) {
                            System.out.println("computeCrit VBPInitial 1 is NULL " + label);
                            e.printStackTrace();
                        }*/
            }

            boolean[] passcrits = Criterion.getExprCritTypes(criterion, true,
                    assignCrit.CRITmean[CRIT_IND] == 1 ? true : false, debug);
            //the weighted full criterion of this sample: its block is scored, or drawn again until one is
            double fullcrit = scoreSample(VBPInitial, j, i, ns, passcrits, true);
            //after a redraw this is the block that was scored
            VBPInitial = scoredBlock;
            double[] critsraw = scoredCrits;
            //System.out.println("CRIT_IND " + CRIT_IND + "\t" + CRITTF[CRIT_IND] + "\tTF crit " + critsraw[5]);
            if (debug) {
                String label1 = null;
                try {
                    label1 = MINER_STATIC.CRIT_LABELS[CRIT_MASTER_IND - 1];
                } catch (Exception e) {
                    //e.printStackTrace();
                }
                System.out.println("criterion wo null " + CRIT_IND + "\t" + label1);
                MoreArray.printArray(critsraw);
            }
            if (debug) {
                System.out.println("fullcrit " + MoreArray.toString(critsraw, ",") + "\t=\t" + fullcrit);
                System.out.println("passcrits " + MoreArray.toString(passcrits, ","));
            }

            int posFull = ValueBlockListMethods.findPosFull(topNlist, fullcrit, MAX_TOPLIST_LEN);
            //System.out.println("posFull " + posFull);
            if (posFull != -1) {
                ValueBlock VBPInitialblock = new ValueBlock(VBPInitial[0], VBPInitial[1]);
                VBPInitialblock.updateCrit(critsraw, true, passcrits, debug);
                if (posFull < topNlist.size() || topNlist.size() == 0) {
                    topNlist.add(posFull, VBPInitialblock);
                    //System.out.println("posFull added " + topNlist.size() + "\t" + fullcrit);
                } else if (topNlist.size() < MAX_TOPLIST_LEN)
                    topNlist.add(VBPInitialblock);
                while (topNlist.size() > MAX_TOPLIST_LEN) {
                    int i1 = topNlist.size() - 1;
                    //ValueBlock cur = (ValueBlock) topNlist.get(i1);
                    topNlist.remove(i1);
                    //System.out.println("posFull removed " + topNlist.size() + "\t" + cur.full_criterion);
                }
            }
            String key = "" + ns + "_" + ecount + "_" + gcount;
                   /* if (ecount > maxecount)
                        maxecount = ecount;
                    if (gcount > maxgcount)
                        maxgcount = gcount;*/

            critvalmapExpCrit.put(key, fullcrit);
            if (debug)
                System.out.println("critvalmap key " + key + "\t" + critvalmapExpCrit.size() + "\t" + fullcrit);
        }
                /*if (i + expsampling[i - expmin] >= expmax && !endexp && !isSpecialCrit) {
                    i = expmax;
                    endexp = true;
                } else
                    i += expsampling[i - expmin];

                ecount++;
            }
            if (j + genesampling[j - genemin] >= genemax && !endgene) {
                j = genemax;
                endgene = true;
            } else
                j += genesampling[j - genemin];
            gcount++;
        }*/

        if (debug) {
            System.out.println("maxgcount " + maxgcount + "\tgenesteps_ind " + genesteps_ind.length);
            System.out.println("maxecount " + maxecount + "\texpsteps_ind " + expsteps_ind.length);
        }
    }

    /**
     * Scores one sample of one table cell. A block that R could not score (a block failure) or
     * whose score is undefined is drawn again and counted, up to MAX_REDRAWS_PER_CELL redraws
     * for the cell over all its samples; the next redraw the cell needs ends the run. Nothing
     * stands in for a score, and each attempt evaluates the R call once.
     * <p/>
     * A score is undefined when a component that enters the combined value is not finite, or
     * when the combined value is not finite. The components are tested before they are
     * combined, because the sum without weights skips a NaN. Which components enter is decided
     * by the mask and the weighting the value is computed with (undefinedComponent).
     * <p/>
     * The block that was scored and its raw criteria are left in scoredBlock and scoredCrits.
     * A redrawn block is not written back to sampleHash, and a block that was not scored never
     * reaches the ranking list.
     *
     * @param first     the block drawn for this sample
     * @param genes     gene size of the cell
     * @param exps      experiment size of the cell
     * @param ns        sample number
     * @param passcrits the mask the combined value is computed with
     * @param weigh     whether the combined value is weighted
     * @return the combined value of the block that was scored; it is finite
     */
    private double scoreSample(int[][] first, int genes, int exps, int ns, boolean[] passcrits, boolean weigh) {
        atCell(genes, exps);
        atSample = ns;
        randRedraw = null;
        int[][] block = first;
        while (true) {
            atBlock = block;
            atCall = null;
            double[] critsraw = scoreAttempt(block);
            if (critsraw != null) {
                int bad = undefinedComponent(critsraw, passcrits, weigh);
                if (bad == -1) {
                    double fullcrit = ValueBlock.computeFullCrit(critsraw, weigh, passcrits, debug);
                    if (MinerFailure.finite(fullcrit)) {
                        scoredBlock = block;
                        scoredCrits = critsraw;
                        //the cell is left: a failure before the next one names none
                        noCell();
                        return fullcrit;
                    }
                    attemptReason = "the combined value is undefined (" + fullcrit + ")";
                } else {
                    attemptReason = "the component " + ValueBlock_STATIC.criteria_labels[bad] +
                            " is undefined (" + critsraw[bad] + ")" +
                            (bad == ValueBlock_STATIC.TF_IND && tfUndefined != null ? ": " + tfUndefined : "");
                }
                attemptKind = UNDEFINED;
                attemptRError = null;
            }
            //the diagnostic dump evaluates the call again and prints the data: only with -debug
            if (debug && atCall != null)
                moreDebugCrit(atCall);

            String cell = cellKey(genes, exps);
            int[] counts = (int[]) redrawCounts.get(cell);
            int had = counts == null ? 0 : counts[BLOCK_FAILURE] + counts[UNDEFINED];
            //the first R error of the cell is kept for the report, also when this attempt is the
            //one that ends the run
            if (attemptRError != null && redrawFirstError.get(cell) == null)
                redrawFirstError.put(cell, attemptRError);
            if (had >= MAX_REDRAWS_PER_CELL)
                throw MinerFailure.score(attemptReason + ", and the cell has had its " + MAX_REDRAWS_PER_CELL + " redraws",
                        atCall, block[0], block[1], attemptRError, null);
            if (counts == null) {
                counts = new int[2];
                redrawCounts.put(cell, counts);
                redrawCells.add(cell);
            }
            counts[attemptKind]++;
            System.out.println("MakeNull redraw " + (had + 1) + " in the cell: criterion " + atCriterion + ", genes " + genes +
                    ", experiments " + exps + ", sample " + ns + ": " + attemptReason);
            //the rejected block and its call do not belong to a failure of the redraw itself
            atBlock = null;
            atCall = null;
            block = redrawBlock(genes, exps, ns);
        }
    }

    /**
     * One scoring attempt of one block: one evaluation of the R call, where the criterion has
     * one, then its interaction, feature or TF part.
     *
     * @param block
     * @return the raw criteria, or null when R raised an error for this block; attemptReason
     *         and attemptRError then say what happened
     */
    private double[] scoreAttempt(int[][] block) {
        double[] critsraw = null;
        tfUndefined = null;
        //get R criteria values, skip if PPI or TF
        if (CRIT_MASTER_IND != 166 && CRIT_MASTER_IND != 167 &&
                CRIT_MASTER_IND != 41 && CRIT_MASTER_IND != 40 &&
                CRIT_MASTER_IND != -10) {
            assignBlock(block);

            int onlymean = 0;
            int arrayInd = -1;
            try {
                arrayInd = MoreArray.getArrayInd(MINER_STATIC.MEANCritAll, CRIT_MASTER_IND);
            } catch (Exception e) {
                e.printStackTrace();
            }
            if (arrayInd != -1)
                onlymean = 1;

            String rcall = ComputeCrit.buildCritCallTotal(neednull,
                    onlymean == 1 ? true : false, onlymean, criterion);
            critsraw = evalScore(rcall);
            //for these criteria a missing vector is a block failure, never a vector of zeros
            if (critsraw == null)
                return null;
        } else {
            //the starting vector that the interaction, feature or TF part fills
            critsraw = new double[ValueBlock_STATIC.NUM_CRIT];
        }

        /*special cases for maxTF, PPI, feature*/
        if (assignCrit.CRITTF[CRIT_IND] == 1) {
            critsraw = critMaxTF(block, critsraw);
        } else if (CRIT_MASTER_IND == 41 || CRIT_MASTER_IND == 40) {
            critsraw = critInter(block, critsraw);
        } else if (CRIT_MASTER_IND == 166 || CRIT_MASTER_IND == 167) {
            critsraw = critFeat(block, critsraw);
        }
        return critsraw;
    }

    /**
     * Hands a block to R. A failed assign ends the run: R would still hold the previous block,
     * so the score would be for the wrong block.
     *
     * @param block
     */
    private void assignBlock(int[][] block) {
        if (debug)
            System.out.println("R: Ic<-c(" + MoreArray.toString(block[0], ",") + ")");
        if (!Rengine.assign("Ic", block[0]))
            throw MinerFailure.score("could not assign Ic in R", null, block[0], block[1], null, null);
        if (debug)
            System.out.println("R: Jc<-c(" + MoreArray.toString(block[1], ",") + ")");
        if (!Rengine.assign("Jc", block[1]))
            throw MinerFailure.score("could not assign Jc in R", null, block[0], block[1], null, null);
        if (debug)
            System.out.println("R: nullRegData <- NULL");
        atCall = "nullRegData <- NULL";
        if (Rengine.eval("nullRegData <- NULL") == null)
            throw MinerFailure.score("R returned no result", atCall, block[0], block[1], lastRError(), null);
        atCall = null;
    }

    /**
     * Evaluates one scoring call, once.
     *
     * @param rcall
     * @return the raw criteria, or null when R raised an error, which is a block failure. A
     *         result that is not a list of two numeric vectors of length NUM_CRIT ends the run.
     */
    private double[] evalScore(String rcall) {
        atCall = rcall;
        if (debug)
            System.out.println("R: " + rcall);
        Rexpr = Rengine.eval(rcall);
        if (Rexpr == null) {
            attemptKind = BLOCK_FAILURE;
            attemptReason = "R returned no result";
            attemptRError = lastRError();
            return null;
        }
        return rawCriteria(Rexpr, rcall);
    }

    /**
     * Reads the raw criteria, the second vector of the result of a scoring call. The result is
     * well formed when it is a plain list of two plain numeric vectors of length NUM_CRIT;
     * anything else ends the run. NaN is returned as it is.
     *
     * @param result not null
     * @param rcall  the R call as sent
     * @return
     */
    private double[] rawCriteria(REXP result, String rcall) {
        String wrong = null;
        double[] raw = null;
        if (result.getType() != REXP.XT_VECTOR) {
            wrong = "R returned " + REXP.xtName(result.getType()) + " instead of a list of two numeric vectors";
        } else if (result.getAttribute("class") != null || result.getAttribute("dim") != null) {
            wrong = "R returned a list with a class or with dimensions instead of a plain list of two numeric vectors";
        } else {
            RVector parts = result.asVector();
            if (parts == null || parts.size() != 2)
                wrong = "R returned a list of " + (parts == null ? 0 : parts.size()) + " elements instead of two numeric vectors";
            for (int k = 0; wrong == null && k < 2; k++) {
                REXP part = parts.at(k);
                String name = k == 0 ? "first" : "second";
                if (part == null || (part.getType() != REXP.XT_ARRAY_DOUBLE && part.getType() != REXP.XT_ARRAY_INT)) {
                    wrong = "the " + name + " element of the R result is " +
                            (part == null ? "missing" : REXP.xtName(part.getType())) + " instead of a numeric vector";
                } else if (part.getAttribute("class") != null || part.getAttribute("dim") != null) {
                    wrong = "the " + name + " element of the R result has a class or dimensions instead of being a plain numeric vector";
                } else {
                    double[] vals = numericValues(part);
                    if (vals == null || vals.length != ValueBlock_STATIC.NUM_CRIT)
                        wrong = "the " + name + " element of the R result has length " +
                                (vals == null ? 0 : vals.length) + " instead of " + ValueBlock_STATIC.NUM_CRIT;
                    raw = vals;
                }
            }
        }
        if (wrong != null)
            throw MinerFailure.score(wrong, rcall, atBlock == null ? null : atBlock[0],
                    atBlock == null ? null : atBlock[1], null, null);
        return raw;
    }

    /**
     * @param x an R double or integer vector
     * @return its values, NA_integer_ as NaN
     */
    private static double[] numericValues(REXP x) {
        if (x.getType() == REXP.XT_ARRAY_DOUBLE)
            return x.asDoubleArray();
        int[] ints = x.asIntArray();
        if (ints == null)
            return null;
        double[] vals = new double[ints.length];
        for (int a = 0; a < ints.length; a++)
            vals[a] = ints[a] == Integer.MIN_VALUE ? Double.NaN : ints[a];//NA_integer_
        return vals;
    }

    /**
     * R's last error message, asked for only after an evaluation returned nothing.
     *
     * @return the message on one line, or null
     */
    private String lastRError() {
        try {
            REXP msg = Rengine.eval("geterrmessage()");
            String s = msg == null ? null : msg.asString();
            if (s == null)
                return null;
            s = s.replace('\n', ' ').replace('\r', ' ').replace('\t', ' ').trim();
            return s.length() == 0 ? null : s;
        } catch (Exception e) {
            return null;
        }
    }

    /**
     * Tests the components that enter the combined value, which are those
     * ValueBlock.computeFullCrit reads for the same mask and the same weighting:
     * with the plain sum (no weighting, or a mask with no entry set) every slot; otherwise
     * the seven expression slots, which are summed whatever the mask says, unless the mask has
     * the TF entry alone; the TF slot when the mask has its entry; and the interaction and
     * feature slots, which are always added.
     *
     * @param critsraw
     * @param passcrits the mask the combined value is computed with
     * @param weigh     whether the combined value is weighted
     * @return the index of the first component that enters the value and is not finite, or -1
     */
    private static int undefinedComponent(double[] critsraw, boolean[] passcrits, boolean weigh) {
        boolean expression = false;
        for (int a = 0; a < 7; a++) {
            if (passcrits[a])
                expression = true;
        }
        boolean plainSum = !weigh || (!expression && !passcrits[7]);
        for (int a = 0; a < critsraw.length; a++) {
            boolean enters = true;
            if (!plainSum && a < 7)
                enters = expression;
            else if (!plainSum && a == ValueBlock_STATIC.TF_IND)
                enters = passcrits[7];
            if (enters && !MinerFailure.finite(critsraw[a]))
                return a;
        }
        return -1;
    }

    /**
     * Draws a replacement block for one sample, from a second sampler that never uses the main
     * random stream. The stream of a sample is seeded once (redrawSeed) and goes on across the
     * redraws of that sample: a new seed for each redraw would draw the same block again.
     *
     * @param genes
     * @param exps
     * @param ns    sample number
     * @return
     */
    private int[][] redrawBlock(int genes, int exps, int ns) {
        if (randRedraw == null)
            randRedraw = new Random(redrawSeed(seed, atCriterion, genes, exps, ns));
        if (sbRedraw == null)
            sbRedraw = new SampleBlocks(percent_allowed_missing_in_block, percent_allowed_missing_genes,
                    percent_allowed_missing_exp, datagenemax, dataexpmax, randRedraw, input_data.data, false);
        sbRedraw.rand = randRedraw;
        int[][] sample = null;
        //as for the first draw: a block the sampler could not complete is drawn again, not counted
        while (sample == null || sample[0] == null || sample[1] == null)
            sample = sbRedraw.sampleRetInt(genes, exps, false);
        return sample;
    }

    /**
     * The seed of the redraw stream of one sample. It depends on the run seed, the criterion
     * label, the cell and the sample number and on nothing else, so the same run gives the
     * same redraws. In 64-bit arithmetic, with >> an unsigned shift:
     * <p/>
     * k = 1000003 * seed + h, where h is String.hashCode() of the criterion label, which the
     * Java language fixes; then k = (k ^ (k >> 30)) * 0xBF58476D1CE4E5B9,
     * k = (k ^ (k >> 27)) * 0x94D049BB133111EB, k = k ^ (k >> 31).
     * <p/>
     * x = (k + genes * 2^32 + exps * 2^16 + sample) mod 2^48; then, twice with the two
     * multipliers 0x9E3779B97F4B and 0xC2B2AE3D27D5 in turn: x = x ^ (x >> 24),
     * x = (x * multiplier) mod 2^48; and last x = x ^ (x >> 24). The seed is x.
     * <p/>
     * java.util.Random uses 48 bits of a seed, and seeds that agree in their low bits give
     * streams that stay in step in those bits. So every field has to reach the low bits: the
     * shifts carry the gene size, the experiment size, the run seed and the label down, where
     * a multiplication alone only carries bits up. Each step on x is one-to-one on 48 bits and
     * k is fixed for one run and one criterion, so while the two sizes and the sample number
     * are below 65536 no two samples of the criterion share a seed, in any cell.
     *
     * @param seed  the run seed
     * @param label the criterion label
     * @param genes gene size of the cell
     * @param exps  experiment size of the cell
     * @param ns    sample number, counted from 0
     * @return
     */
    final static long redrawSeed(long seed, String label, int genes, int exps, int ns) {
        final long bits48 = (1L << 48) - 1;
        long k = 1000003L * seed + (label == null ? 0 : label.hashCode());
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

    /**
     * Hands the values of one table cell to R. A failed assign ends the run.
     *
     * @param vals
     */
    private void assignVals(double[] vals) {
        atSample = -1;
        atBlock = null;
        atCall = null;
        if (!Rengine.assign("vals", vals))
            throw MinerFailure.score("could not assign vals in R", null, null, null, null, null);
    }

    /**
     * Evaluates one summary of the values of a table cell. It ends the run unless R returns
     * one finite plain number, with no dimensions and no class: nothing stands in for a table
     * value, and an undefined one is not written.
     *
     * @param rcall median(vals) or IQR(vals)
     * @return
     */
    private double summaryValue(String rcall) {
        atCall = rcall;
        if (debug)
            System.out.println("R: " + rcall);
        Rexpr = Rengine.eval(rcall);
        if (Rexpr == null)
            throw MinerFailure.score("R returned no result", rcall, null, null, lastRError(), null);
        double[] vals = null;
        if (Rexpr.getType() == REXP.XT_ARRAY_DOUBLE || Rexpr.getType() == REXP.XT_ARRAY_INT)
            vals = numericValues(Rexpr);
        if (vals == null || vals.length != 1)
            throw MinerFailure.score("R returned " + (vals == null ? REXP.xtName(Rexpr.getType()) : vals.length + " values") +
                    " instead of one number", rcall, null, null, null, null);
        if (Rexpr.getAttribute("class") != null || Rexpr.getAttribute("dim") != null)
            throw MinerFailure.score("R returned a value with a class or with dimensions instead of one plain number",
                    rcall, null, null, null, null);
        if (!MinerFailure.finite(vals[0]))
            throw MinerFailure.score("R returned an undefined value (" + vals[0] + ") instead of one finite number",
                    rcall, null, null, null, null);
        atCall = null;
        return vals[0];
    }

    /**
     * A mean or a standard deviation computed here for a table cell. An undefined one ends
     * the run, as an undefined median or IQR does.
     *
     * @param what  mean or standard deviation
     * @param value
     * @return value, which is finite
     */
    private double finiteSummary(String what, double value) {
        if (!MinerFailure.finite(value))
            throw MinerFailure.score("the " + what + " of the values of the cell is undefined (" + value + ")",
                    null, null, null, null, null);
        return value;
    }

    /**
     *
     */
    private void computeCrit() {
        if (debug)
            System.out.println("computeCrit CRIT_MASTER_IND " + CRIT_MASTER_IND + "\tCRIT_IND " + CRIT_IND);
        criterion = new Criterion(CRIT_MASTER_IND,
                assignCrit.CRITmean[CRIT_IND] == 1 ? true : false, true, use_abs,
                assignCrit.CRITTF[CRIT_IND] == 1 ? true : false, forceinv, false, useFrxnSign, debug);
        int gcount = 0;
        //for (int j = genemax; j > genemin - 1;) {
        boolean endgene = false;
        for (int j = genemin; j < genemax + 1; ) {
            int ecount = 0;
            //if (debug)
            final double i2 = (genemax + 1 - j) / (genemax + 1 - genemin);
            //double rounded = mathy.stat.roundUp(i2, 2);
            //final String str = ("" + i2);
            //System.out.print("" + str.substring(0, Math.min(str.length(), str.indexOf(".") + 3)) + "-");
            if (debug)
                System.out.print("" + i2 + "-");
            //for gene-only criteria
            boolean isSpecialCrit = CRIT_MASTER_IND == 166 || CRIT_MASTER_IND == 167 ||
                    CRIT_MASTER_IND == 41 || CRIT_MASTER_IND == 40 || CRIT_MASTER_IND == -10;
            if (debug)
                System.out.println("computeCrit isSpecialCrit " + isSpecialCrit);
            int expstart = isSpecialCrit ? expmax : expmin;
            boolean endexp = false;
            //for (int i = expstart; i > expmin - 1;) {
            for (int i = expstart; i < expmax + 1; ) {
                //System.out.print(j+"_"+i+" ");
                //System.out.println("gene " + j + "\texp " + i);
                for (int ns = 0; ns < num_samples; ns++) {
                    String label = "" + i + "_" + j + "__" + ns;
                    int[][] VBPInitial = (int[][]) sampleHash.get(label);
                    if (debug) {
                        System.out.println("computeCrit CRIT_MASTER_IND " + CRIT_MASTER_IND +
                                "\tsize exps " + i + "\tgenes " + j + "\t" + label);
                        /*try {
                            System.out.println("computeCrit VBPInitial 0 " + MoreArray.toString(VBPInitial[0], ","));

                        } catch (Exception e) {
                            System.out.println("computeCrit VBPInitial 0 is NULL " + label);
                            e.printStackTrace();
                        }
                        try {
                            System.out.println("computeCrit VBPInitial 1 " + MoreArray.toString(VBPInitial[1], ","));
                        } catch (Exception e) {
                            System.out.println("computeCrit VBPInitial 1 is NULL " + label);
                            e.printStackTrace();
                        }*/
                    }

                    String label1 = null;
                    try {
                        label1 = MINER_STATIC.CRIT_LABELS[CRIT_MASTER_IND - 1];
                    } catch (Exception e) {
                        //e.printStackTrace();
                    }

                    boolean[] passcrits = null;

                    if (CRIT_IND > 0) {
                        passcrits = Criterion.getExprCritTypes(criterion, true,
                                assignCrit.CRITmean[CRIT_IND] == 1 ? true : false, debug);
                    } else {
                        passcrits = Criterion.getExprCritTypes(criterion, false, false, debug);
                    }

                    //compute weighted full criterion

                    boolean weigh = true;
                    if (label1 != null && label1.toLowerCase().contains("Binary".toLowerCase()))
                        weigh = false;

                    if (debug)
                        System.out.println("computeCrit " + label1 + "\t" + weigh);

                    //the full criterion of this sample: its block is scored, or drawn again until one is
                    double fullcrit = scoreSample(VBPInitial, j, i, ns, passcrits, weigh);
                    //after a redraw this is the block that was scored. It is not written back to
                    //sampleHash, which the criteria of the run share.
                    VBPInitial = scoredBlock;
                    double[] critsraw = scoredCrits;
                    //System.out.println("CRIT_IND " + CRIT_IND + "\t" + CRITTF[CRIT_IND] + "\tTF crit " + critsraw[5]);
                    if (debug) {
                        System.out.println("criterion wo null " + CRIT_IND + "\t" + label1);
                        MoreArray.printArray(critsraw);
                    }
                    if (debug) {
                        System.out.println("fullcrit " + MoreArray.toString(critsraw, ",") + "\t=\t" + fullcrit);
                        System.out.println("passcrits " + MoreArray.toString(passcrits, ","));
                    }

                    int posFull = ValueBlockListMethods.findPosFull(topNlist, fullcrit, MAX_TOPLIST_LEN);
                    //System.out.println("posFull " + posFull);
                    if (posFull != -1) {
                        ValueBlock VBPInitialblock = new ValueBlock(VBPInitial[0], VBPInitial[1]);
                        VBPInitialblock.updateCrit(critsraw, true, passcrits, debug);
                        if (posFull < topNlist.size() || topNlist.size() == 0) {
                            topNlist.add(posFull, VBPInitialblock);
                            //System.out.println("posFull added " + topNlist.size() + "\t" + fullcrit);
                        } else if (topNlist.size() < MAX_TOPLIST_LEN)
                            topNlist.add(VBPInitialblock);
                        while (topNlist.size() > MAX_TOPLIST_LEN) {
                            int i1 = topNlist.size() - 1;
                            //ValueBlock cur = (ValueBlock) topNlist.get(i1);
                            topNlist.remove(i1);
                            //System.out.println("posFull removed " + topNlist.size() + "\t" + cur.full_criterion);
                        }
                    }
                    String key = "" + ns + "_" + ecount + "_" + gcount;
                    if (ecount > maxecount)
                        maxecount = ecount;
                    if (gcount > maxgcount)
                        maxgcount = gcount;

                    critvalmapExpCrit.put(key, fullcrit);
                    if (debug)
                        System.out.println("critvalmap key " + key + "\t" + critvalmapExpCrit.size() + "\t" + fullcrit);
                }
                if (i + expsampling[i - expmin] >= expmax && !endexp && !isSpecialCrit) {
                    i = expmax;
                    endexp = true;
                } else
                    i += expsampling[i - expmin];

                ecount++;
            }
            if (j + genesampling[j - genemin] >= genemax && !endgene) {
                j = genemax;
                endgene = true;
            } else
                j += genesampling[j - genemin];
            gcount++;
        }
        System.out.println();
        System.out.println("maxgcount " + maxgcount + "\tgenesteps_ind " + genesteps_ind.length);
        System.out.println("maxecount " + maxecount + "\texpsteps_ind " + expsteps_ind.length);
    }

    /**
     * @param rcall
     */
    private void moreDebugCrit(String rcall) {
        System.out.println("R: " + rcall);
        try {
            System.out.println("eval " + Rengine.eval(rcall));
        } catch (Exception e) {
            //e1.printStackTrace();
            System.out.println("eval output is null");
        }
        try {
            System.out.println("Rexpr.asList " + Rexpr.asList().toString());
        } catch (Exception e) {
            //e1.printStackTrace();
            System.out.println("Rexpr.asList output is null");
        }
        System.out.println("Ic " + Rengine.eval("Ic"));
        System.out.println("Jc " + Rengine.eval("Jc"));
        System.out.println("Ic len " + Rengine.eval("length(Ic)"));
        System.out.println("Jc len " + Rengine.eval("length(Jc)"));

        //System.out.println("dim " + Rengine.eval("dim(expr_data[Ic,Jc])"));
        System.out.println("colSums " + Rengine.eval("colSums(!is.na(expr_data[Ic,Jc]))/length(Ic)"));
        System.out.println("rowSums " + Rengine.eval("rowSums(!is.na(expr_data[Ic,Jc]))/length(Jc)"));
        System.out.println("missing " + Rengine.eval("sum(is.na(expr_data[Ic,Jc]))"));
        System.out.println("var " + Rengine.eval("var(expr_data[Ic,Jc])"));
        System.out.println("data " + Rengine.eval("expr_data[Ic,Jc]"));

        if (feat_data != null) {
            try {
                //System.out.println("dim " + Rengine.eval("dim(feat_data[Ic,Jc])"));
                System.out.println("colSums " + Rengine.eval("colSums(!is.na(feat_data[Ic,Jc]))/length(Ic)"));
                System.out.println("rowSums " + Rengine.eval("rowSums(!is.na(feat_data[Ic,Jc]))/length(Jc)"));
                System.out.println("missing " + Rengine.eval("sum(is.na(feat_data[Ic,Jc]))"));
                System.out.println("var " + Rengine.eval("var(feat_data[Ic,Jc])"));
                System.out.println("data " + Rengine.eval("feat_data[Ic,Jc]"));
            } catch (Exception e) {
                e.printStackTrace();
            }
        }

        /*if (inter_data != null) {
            try {
                //System.out.println("dim " + Rengine.eval("dim(interact_data[Ic,Jc])"));
                System.out.println("colSums " + Rengine.eval("colSums(!is.na(interact_data[Ic,Jc]))/length(Ic)"));
                System.out.println("rowSums " + Rengine.eval("rowSums(!is.na(interact_data[Ic,Jc]))/length(Jc)"));
                System.out.println("missing " + Rengine.eval("sum(is.na(interact_data[Ic,Jc]))"));
                System.out.println("var " + Rengine.eval("var(interact_data[Ic,Jc])"));
                System.out.println("data " + Rengine.eval("interact_data[Ic,Jc]"));
            } catch (Exception e) {
                e.printStackTrace();
            }
        }*/

    }

    /**
     * @param VBPInitial
     * @param critsraw
     * @return
     */
    private double[] critMaxTF(int[][] VBPInitial, double[] critsraw) {
        if (TFtargetmap != null) {
            //An undefined score is NaN here, with its reason kept for the redraw: the rule of
            //scoreSample draws the block again and counts it. What cannot be looked up is
            //thrown by the helper and ends the run.
            TFCrit.Rank rank = TFCrit.rank(VBPInitial[0], TFtargetmap, gene_labels, debug);
            //System.out.println("computeCritSpecial MaxTF " + pass);
            critsraw[ValueBlock_STATIC.TF_IND] = rank.value;
            tfUndefined = rank.undefined;
        }
        return critsraw;
    }

    /**
     * The interaction criterion of one block, from one evaluation in R.
     *
     * @param VBPInitial
     * @param critsraw   the starting vector; not used
     * @return the raw criteria, or null when R raised an error for this block
     */
    private double[] critInter(int[][] VBPInitial, double[] critsraw) {
        assignBlock(VBPInitial);

        int onlymean = 0;
        int arrayInd = 0;
        try {
            arrayInd = MoreArray.getArrayInd(MINER_STATIC.MEANCrit, CRIT_MASTER_IND);
        } catch (Exception e) {
            e.printStackTrace();
        }
        if (arrayInd != -1)
            onlymean = 1;
        String rcall = ComputeCrit.buildCritCallTotal(neednull, false, onlymean, criterion);

        //the same outcomes as for the main call. The vector that was handed in is never
        //returned in place of a result.
        return evalScore(rcall);
    }

    /**
     * @param VBPInitial
     * @param critsraw
     * @return
     */
    private double[] critFeat(int[][] VBPInitial, double[] critsraw) {
        if (critsraw == null)
            critsraw = new double[9];

        critsraw = ComputeCrit.computeFeat(critsraw, VBPInitial[0], feat_data.data, debug);

        return critsraw;
    }

    /**
     * @param useMedianAndIQR
     * @return
     */
    private double[] meanAndSDExpCritChunked(boolean useMedianAndIQR) {
        Set set = critvalmapExpCrit.keySet();
        Iterator iter = set.iterator();
        //System.out.println("keys " + set.size());
        int count = 0;
        //ArrayList[][] critvals = MoreArray.initArrayList(expsteps_ind.length, genesteps_ind.length);
        ArrayList critvals = new ArrayList();
        while (iter.hasNext()) {
            String key = (String) iter.next();
            //System.out.println("start " + key + "\t" + critvalmapExpCrit.get(key));
            ArrayList ind = StringUtil.locateOccurtoList(key, "_");

            /*if (debug) {
                int[] data = MoreArray.ArrayListtoInt(ind);
                System.out.println("meanAndSDExpCrit " + key + "\t" + data.length);
                MoreArray.printArray(data);
            }*/
            int first = (Integer) ind.get(0);
            int second = (Integer) ind.get(1);
            int y = Integer.parseInt(key.substring(first + 1, second));
            int x = Integer.parseInt(key.substring(second + 1));
            Double aDouble = (Double) critvalmapExpCrit.get(key);
            if (debug) {
                System.out.println("meanAndSDExpCrit " + y + "_" + x + "\t" + count + "\t" + aDouble);
            }
            count++;
            try {
                critvals.add(aDouble);
            } catch (Exception e) {
                System.out.println("meanAndSDExpCrit expsteps " + expsteps_ind.length +
                        "\tgenesteps " + genesteps_ind.length + "\tcritvals " +
                        "\texp " + y + "\tgene " + x);
                e.printStackTrace();
            }
        }

        double[] ret = new double[2];

            /*String f = outf + "_" + curCRITlabel + "_vals.txt";
            System.out.println("meanAndSDExpCrit attempting to write value file " + f);
            TabFile.write(critvals, f, "\t");*/

        double mean = Double.NaN;
        double sd = Double.NaN;

        if (debug)
            System.out.println("meanAndSDExpCrit expsteps" + expsteps_ind.length +
                    "\tgenesteps " + genesteps_ind.length + "\tcritvals ");

        for (int j = 0; j < expsteps_ind.length; j++) {
            for (int i = 0; i < genesteps_ind.length; i++) {
                if (debug) {
                    System.out.println("meanAndSDExpCrit median exp " + i + "\tgene " + j + "\t" + genesteps_ind[i] + "\t" + expsteps_ind[j]);
                }

                if (!useMedianAndIQR) {
                    mean = finiteSummary("mean", stat.avgABSOverSamp(MoreArray.ArrayListtoDouble(critvals), num_samples));
                    sd = finiteSummary("standard deviation", stat.SDOverSample(MoreArray.ArrayListtoDouble(critvals), mean, num_samples));
                } else {
                    double[] vals = MoreArray.ArrayListtoDouble(critvals);
                    if (debug)
                        try {
                            System.out.println("R: vals<-c(" + MoreArray.toString(vals, ",") + ")");
                        } catch (Exception e) {
                            System.out.println("meanAndSDExpCrit i " + i + "\tj " + j);
                            e.printStackTrace();
                        }
                    //a failed assign or summary ends the run: nothing stands in for a table value
                    assignVals(vals);
                    mean = summaryValue("median(vals)");
                    sd = summaryValue("IQR(vals)");
                }
                if (debug)
                    System.out.println("meanAndSDExpCrit median exp " + i + "\tgene " + j + "\t" + mean + "\tsd " + sd);
            }
        }
        ret[0] = mean;
        ret[1] = sd;

        return ret;
    }

    /**
     * @param useMedianAndIQR
     * @return
     */
    private ArrayList meanAndSDExpCrit(boolean useMedianAndIQR) {
        Set set = critvalmapExpCrit.keySet();
        Iterator iter = set.iterator();
        //System.out.println("keys " + set.size());
        int count = 0;
        ArrayList[][] critvals = MoreArray.initArrayList(expsteps_ind.length, genesteps_ind.length);
        while (iter.hasNext()) {
            String key = (String) iter.next();
            //System.out.println("start " + key + "\t" + critvalmapExpCrit.get(key));
            ArrayList ind = StringUtil.locateOccurtoList(key, "_");

            /*if (debug) {
                int[] data = MoreArray.ArrayListtoInt(ind);
                System.out.println("meanAndSDExpCrit " + key + "\t" + data.length);
                MoreArray.printArray(data);
            }*/
            int first = (Integer) ind.get(0);
            int second = (Integer) ind.get(1);
            int y = Integer.parseInt(key.substring(first + 1, second));
            int x = Integer.parseInt(key.substring(second + 1));
            Double aDouble = (Double) critvalmapExpCrit.get(key);
            if (debug) {
                System.out.println("meanAndSDExpCrit " + y + "_" + x + "\t" + count + "\t" + aDouble);
            }
            count++;
            try {
                critvals[y][x].add(aDouble);
            } catch (Exception e) {
                System.out.println("meanAndSDExpCrit expsteps " + expsteps_ind.length +
                        "\tgenesteps " + genesteps_ind.length + "\tcritvals " +
                        critvals.length + "\t" + critvals[0].length +
                        "\texp " + y + "\tgene " + x);
                e.printStackTrace();
            }
        }

        //test
        int passed = 0;
        for (int i = 0; i < critvals.length; i++) {
            for (int j = 0; j < critvals[0].length; j++) {
                if (critvals[i][j].size() > 0)
                    passed++;
                else {
                    System.out.println("WARNING meanAndSDExpCrit no values " + i + "\t" + j);
                }
            }
        }

        ArrayList ret = new ArrayList();

        if (passed > 0) {
            String f = valuesPath(curCRITlabel);
            System.out.println("meanAndSDExpCrit attempting to write value file " + f);
            writeOwed("the values file", f, valuesText(critvals));

            double[][] mean = new double[expsteps_ind.length][genesteps_ind.length];
            double[][] sd = new double[expsteps_ind.length][genesteps_ind.length];

            System.out.println("meanAndSDExpCrit expsteps" + expsteps_ind.length +
                    "\tgenesteps " + genesteps_ind.length + "\tcritvals " +
                    critvals.length + "\t" + critvals[0].length + "\tmean " + mean.length + "\t" + mean[0].length);

            for (int j = 0; j < expsteps_ind.length; j++) {
                for (int i = 0; i < genesteps_ind.length; i++) {
                    if (debug) {
                        System.out.println("meanAndSDExpCrit median exp " + i + "\tgene " + j + "\t" + genesteps_ind[i] + "\t" + expsteps_ind[j]);
                        System.out.println("meanAndSDExpCrit critvals[j][i] " + critvals[j][i].size());
                    }

                    atCell(genesteps_ind[i], expsteps_ind[j]);
                    if (!useMedianAndIQR) {
                        mean[j][i] = finiteSummary("mean", stat.avgABSOverSamp(MoreArray.ArrayListtoDouble(critvals[j][i]), num_samples));
                        sd[j][i] = finiteSummary("standard deviation", stat.SDOverSample(MoreArray.ArrayListtoDouble(critvals[j][i]), mean[j][i], num_samples));
                    } else {
                        double[] vals = MoreArray.ArrayListtoDouble(critvals[j][i]);
                        if (debug)
                            try {
                                System.out.println("R: vals<-c(" + MoreArray.toString(vals, ",") + ")");
                            } catch (Exception e) {
                                System.out.println("meanAndSDExpCrit i " + i + "\tj " + j);
                                e.printStackTrace();
                            }
                        //a failed assign or summary ends the run: nothing stands in for a table value
                        assignVals(vals);
                        mean[j][i] = summaryValue("median(vals)");
                        sd[j][i] = summaryValue("IQR(vals)");
                    }
                    if (debug)
                        System.out.println("meanAndSDExpCrit median exp " + i + "\tgene " + j + "\t" + mean[j][i] + "\tsd " + sd[j][i]);

                }
            }
            noCell();

            ret.add(mean);
            ret.add(sd);
        } else {
            ret = null;
        }
        return ret;
    }

    /**
     * @param useMedianAndIQR
     * @return
     */
    private double[] meanAndSDExpCritSpecialChunked(boolean useMedianAndIQR) {
        Set set = critvalmapExpCrit.keySet();
        Iterator iter = set.iterator();
        //System.out.println("keys " + set.size());
        int count = 0;
        ArrayList critvals = new ArrayList();//MoreArray.initArrayListArray(genesteps_ind.length);
        while (iter.hasNext()) {
            String key = (String) iter.next();
            //System.out.println("start " + key + "\t" + critvalmapExpCrit.get(key));
            ArrayList ind = StringUtil.locateOccurtoList(key, "_");
                /*if (debug) {
                    int[] data = MoreArray.ArrayListtoInt(ind);
                    System.out.println("meanAndSDExpCritSpecial " + key + "\t" + data.length);
                    MoreArray.printArray(data);
                }*/
            //int first = (Integer) ind.get(0);
            int second = (Integer) ind.get(1);
            int val = Integer.parseInt(key.substring(second + 1));
            int x = val;//maxgcount - val;
            Double aDouble = (Double) critvalmapExpCrit.get(key);
            if (debug) {
                System.out.println("meanAndSDExpCritSpecial x " + x + "\tval " + val + "\tmaxgcount " + maxgcount +
                        "\tcount " + count + "\taDouble " + aDouble);
            }
            count++;
            try {
                critvals.add(aDouble);
            } catch (Exception e) {
                System.out.println("meanAndSDExpCritSpecial genesteps " + genesteps_ind.length +
                        "\tgene " + x);
                e.printStackTrace();
            }
        }

       /* String f = outf + "_" + curCRITlabel + "_vals.txt";
        System.out.println("meanAndSDExpCritSpecial attempting to write value file " + f);
        TabFile.write(critvals, f, "\t");*/

        double mean = Double.NaN, sd = Double.NaN;
        System.out.println("meanAndSDExpCritSpecial genesteps " + genesteps_ind.length);

        if (!useMedianAndIQR) {
            double[] vals = MoreArray.ArrayListtoDouble(critvals);
            mean = finiteSummary("mean", stat.avgABSOverSamp(vals, vals.length));
            sd = finiteSummary("standard deviation", stat.SDOverSample(vals, mean, vals.length));
        } else {
            double[] vals = MoreArray.ArrayListtoDouble(critvals);
            if (debug)
                try {
                    System.out.println("R: vals<-c(" + MoreArray.toString(vals, ",") + ")");
                } catch (Exception e) {
                    System.out.println("meanAndSDExpCritSpecial curCRITlabel " + CRIT_IND + "\t" + CRIT_MASTER_IND);
                    e.printStackTrace();
                }
            //a failed assign or summary ends the run: nothing stands in for a table value
            assignVals(vals);
            mean = summaryValue("median(vals)");
            sd = summaryValue("IQR(vals)");
        }


        double[] ret = new double[2];
        ret[0] = mean;
        ret[1] = sd;
        return ret;
    }

    /**
     * @param useMedianAndIQR
     * @return
     */
    private ArrayList meanAndSDExpCritSpecial(boolean useMedianAndIQR) {
        Set set = critvalmapExpCrit.keySet();
        Iterator iter = set.iterator();
        //System.out.println("keys " + set.size());
        int count = 0;
        ArrayList[] critvals = MoreArray.initArrayListArray(genesteps_ind.length);
        while (iter.hasNext()) {
            String key = (String) iter.next();
            //System.out.println("start " + key + "\t" + critvalmapExpCrit.get(key));
            ArrayList ind = StringUtil.locateOccurtoList(key, "_");
            /*if (debug) {
                int[] data = MoreArray.ArrayListtoInt(ind);
                System.out.println("meanAndSDExpCritSpecial " + key + "\t" + data.length);
                MoreArray.printArray(data);
            }*/
            int first = (Integer) ind.get(0);
            int second = (Integer) ind.get(1);
            int val = Integer.parseInt(key.substring(second + 1));
            int x = val;//maxgcount - val;
            Double aDouble = (Double) critvalmapExpCrit.get(key);
            if (debug) {
                System.out.println("meanAndSDExpCritSpecial x " + x + "\tval " + val + "\tmaxgcount " + maxgcount +
                        "\tcount " + count + "\taDouble " + aDouble);
            }
            count++;
            try {
                critvals[x].add(aDouble);
            } catch (Exception e) {
                System.out.println("meanAndSDExpCritSpecial genesteps " + genesteps_ind.length + "\tcritvals " +
                        critvals.length +
                        "\tgene " + x);
                e.printStackTrace();
            }
        }

        //test
        int passed = 0;
        for (int i = 0; i < critvals.length; i++) {
            //System.out.println("passed " + i + "\t" + critvals[i].size());
            if (critvals[i].size() > 0) {
                //System.out.println("critval " + i + "\t" + MoreArray.toString(MoreArray.ArrayListtoString(critvals[i]), ","));
                passed++;
            }
        }

        System.out.println("meanAndSDExpCritSpecial passed " + passed);
        ArrayList ret = new ArrayList();
        if (passed > 0) {
            //if (storeVals) {
            String f = valuesPath(curCRITlabel);
            System.out.println("meanAndSDExpCritSpecial attempting to write value file " + f);
            writeOwed("the values file", f, valuesText(critvals));
            //}

            double[] mean = new double[genesteps_ind.length];
            double[] sd = new double[genesteps_ind.length];

            System.out.println("meanAndSDExpCritSpecial genesteps " + genesteps_ind.length + "\tcritvals " +
                    critvals.length + "\tmean " + mean.length);

            for (int i = 0; i < genesteps_ind.length; i++) {
                if (debug) {
                    System.out.println("meanAndSDExpCritSpecial critvals[i] " + i + "\tsize " + critvals[i].size());
                }

                //a special criterion is sampled at the largest experiment size only
                atCell(genesteps_ind[i], expmax);
                if (!useMedianAndIQR) {
                    double[] vals = MoreArray.ArrayListtoDouble(critvals[i]);
                    mean[i] = finiteSummary("mean", stat.avgABSOverSamp(vals, vals.length));
                    sd[i] = finiteSummary("standard deviation", stat.SDOverSample(vals, mean[i], vals.length));
                } else {
                    double[] vals = MoreArray.ArrayListtoDouble(critvals[i]);
                    if (debug)
                        System.out.println("meanAndSDExpCritSpecial i " + i + "\tvals " + MoreArray.toString(vals));
                    if (debug)
                        try {
                            System.out.println("R: vals<-c(" + MoreArray.toString(vals, ",") + ")");
                        } catch (Exception e) {
                            System.out.println("meanAndSDExpCritSpecial curCRITlabel " + CRIT_IND + "\t" + CRIT_MASTER_IND);
                            e.printStackTrace();
                        }
                    //a failed assign or summary ends the run: nothing stands in for a table value
                    assignVals(vals);
                    mean[i] = summaryValue("median(vals)");
                    sd[i] = summaryValue("IQR(vals)");
                }
                if (debug)
                    System.out.println("meanAndSDExpCritSpecial median gene " + i + "\t" + mean[i] + "\tsd " + sd[i]);
            }
            noCell();

            ret.add(mean);
            ret.add(sd);
        } else {
            ret = null;
        }
        return ret;
    }


    /**
     *
     */

    private void initRandVar() {
        String[] R_args = {"--no-save"};
        System.out.println("RunMinerBack standard: starting Rengine");
        Rengine = new Rengine(R_args, false, new TextConsole());
        System.out.println("RunMinerBack standard: Rengine created, waiting for R");
        if (!Rengine.waitForR()) {
            System.out.println("RunMinerBack standard: Cannot load R");
            throw new MinerFailure(MinerFailure.EXIT_RUN_FAILED, START_UP, "R cannot be loaded", null, null, null, null);
        } else {
            System.out.println("RunMinerBack standard: R started");
        }

        String s01 = "rm(list=ls())";
        System.out.println("R: " + s01);
        System.out.println(Rexpr = Rengine.eval(s01));

        //windows specific
       /* String s01a = "memory.limit(size=60000)";
        System.out.println("R: " + s01a);
        System.out.println(Rexpr = Rengine.eval(s01a));

        String s01aa = "memory.size(max=T)";
        System.out.println("R: " + s01aa);
        System.out.println(Rexpr = Rengine.eval(s01aa));

        String s01aaa = "memory.size(max=F)";
        System.out.println("R: " + s01aaa);
        System.out.println(Rexpr = Rengine.eval(s01aaa));*/

        //R returns nothing for a call that raised an error: the two files and the data object
        //are inputs, so a failure here is a bad input
        String s02 = "source(\"" + Rcodepath + "\")";
        System.out.println("R: " + s02);
        System.out.println(Rexpr = Rengine.eval(s02));
        if (Rexpr == null)
            throw badInput("-source " + Rcodepath + ": R could not read the file" + rSays(), null);

        String s04 = "load(\"" + inputR + "\")";
        System.out.println("R: " + s04);
        System.out.println(Rexpr = Rengine.eval(s04));
        if (Rexpr == null)
            throw badInput("-inR " + inputR + ": R could not load the file" + rSays(), null);

        //The test used to compare the printed form of the result with the text data.frame,
        //which it never equals, so a data frame was not refused.
        String s04test = "class(expr_data)";
        Rexpr = Rengine.eval(s04test);
        if (Rexpr == null)
            throw badInput("-inR " + inputR + ": it holds no object named expr_data" + rSays(), null);
        String[] classes = Rexpr.asStringArray();
        String classtext = "";
        for (int a = 0; classes != null && a < classes.length; a++) {
            classtext += (a == 0 ? "" : ",") + classes[a];
            if ("data.frame".equals(classes[a])) {
                System.out.println("data object is a data.frame, should be matrix.");
                throw badInput("-inR " + inputR + ": expr_data is a data frame, and a matrix is needed", null);
            }
        }
        Rexpr = Rengine.eval("as.integer(is.matrix(expr_data))");
        int[] ismatrix = Rexpr == null ? null : Rexpr.asIntArray();
        if (ismatrix == null || ismatrix.length != 1 || ismatrix[0] != 1)
            throw badInput("-inR " + inputR + ": expr_data is not a matrix (class " + classtext + ")", null);

        /*String s9 = "library(polspline)";
        System.out.println("R: " + s9);
        System.out.println(Rexpr = Rengine.eval(s9));*/

        //String s9b = "library(lars)";
        //System.out.println("R: " + s9b);
        //System.out.println(Rexpr = Rengine.eval(s9b));

        String s9c = "library(irr)";
        System.out.println("R: " + s9c);
        System.out.println(Rexpr = Rengine.eval(s9c));

        //String s9d = "library(geepack)";
        //System.out.println("R: " + s9d);
        //System.out.println(Rexpr = Rengine.eval(s9d));

        System.out.println(Rexpr = Rengine.eval("dim(expr_data)"));
        if (inputfeat != null)
            System.out.println(Rexpr = Rengine.eval("dim(feat_data)"));
        //if (inputinter != null)
        //    System.out.println(Rexpr = Rengine.eval("dim(inter_data)"));

        rand = new Random(seed);
        String s5 = "set.seed(" + seed + ")";
        System.out.println("R: " + s5);
        System.out.println("initRSeed SEED IS SPECIFIED " + s5 + "\t" + seed);
        System.out.println(Rexpr = Rengine.eval(s5));
    }

    /**
     * @param args
     */
    public static void main(String[] args) {
        if (args.length >= 22 && args.length <= 36) {
            MakeNull rm = new MakeNull(args);
        } else {
            System.out.println("MakeNull version " + version);
            System.out.println("syntax: java DataMining.MakeNull\n" +
                    "<-source Miner.R>\n" +
                    "<-intxt input expr data txt>\n" +
                    "<-infeat OPTIONAL input feat data txt>\n" +
                    //"<-ininter OPTIONAL input interact data txt>\n" +
                    "<-inTF OPTIONAL TF target ranks>\n" +
                    "<-inR input data R>\n" +
                    "<-out outfile>\n" +
                    "<-gmin gene min>\n" +
                    "<-gmax gene max>\n" +
                    "<-emin exp min>\n" +
                    "<-emax exp max>\n" +
                    "<-nsamp num_samples>\n" +
                    "<-genes OPTIONAL gene labels>\n" +
                    "<-seed OPTIONAL random seed>\n" +
                    "<-abs OPTIONAL T, F or three values of 0 or 1 such as 0,1,0; default F>\n" +
                    "<-chunked T/F>\n" +
                    "<-frxnsign T/F>\n" +
                    "<-crits MAK bicluster coherence criterion>\n" +
                    "<-debug OPTIONAL>"
            );
            //a wrong number of arguments is a bad input: the usage text, then the failing status
            MinerFailure.exitProcess(new MinerFailure(MinerFailure.EXIT_BAD_INPUT, START_UP,
                    "MakeNull takes 22 to 36 arguments and was given " + args.length, null, null, null, null));
        }
    }
}