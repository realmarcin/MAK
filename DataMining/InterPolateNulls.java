package DataMining;

import mathy.Matrix;
import mathy.stat;
import util.MoreArray;
import util.StrictFile;
import util.StringUtil;
import util.TabFile;

import java.io.*;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Interpolate the null distribution real samples.
 * <p/>
 * It averages, for each criterion, the median tables and the scale tables that the null
 * tasks (MakeNull runs with different seeds) left in one directory, and writes the two
 * averages. A scale table is named halfIQR, or 0.5IQR when it is from before issue 40 and holds the
 * full interquartile range (NullScale). The averages keep the word, no value is changed for it, and
 * tables of both kinds are refused. It does so only when the directory holds a complete set of tasks that were made
 * alike: the checks are in doDir. Otherwise it writes nothing, prints one failure line on
 * standard error and ends with status 2. When an average cannot be written, it ends the same
 * way with status 3 (writeAll). It does not start R.
 * <p/>
 * User: marcin
 * Date: Mar 1, 2010
 * Time: 5:18:46 PM
 */
public class InterPolateNulls {

    boolean debug = false;

    String outf;

    /*The prefix of the null tasks, from -prefix, or null: a table is then taken whatever its name starts with.*/
    String task_prefix = null;
    /*The number of null tasks, from -tasks, or -1: a task that left nothing can then not be seen.*/
    int task_count = -1;
    /*The criteria whose tables are averaged, from -crits: the label of the table, then the label
    the criterion was given by (tableLabels). Null without the option: every criterion is taken.*/
    LinkedHashMap<String, String> asked = null;
    /*The tables that were read and checked, by file name. The sums are made from these.*/
    HashMap<String, double[][]> tables = new HashMap<String, double[][]>();

    final static String SYNTAX = "syntax: java DataMining.InterPolateNulls\n" +
            "<dir> <outfile prefix> <OPTIONAL debug y/n> <OPTIONAL -prefix 'prefix of the null tasks'> <OPTIONAL -tasks 'number of null tasks'> <OPTIONAL -crits 'criteria to average, as MakeNull takes them'>";
    /*the stages of the failure line*/
    final static String ARGUMENTS = "arguments", CHECK = "null tables", OUTPUT = "averaged tables";
    /*how the first line of the redraw report of a MakeNull run reads when the run had no failure*/
    final static String OUTCOME_OK = "outcome\tok";
    /*The settings of the redraw report that tasks averaged together must have and share, beside
    the digests of their input files. The report also has the criteria of the task, by which a
    report is matched to a table, and its path (chunked or not), which may differ.*/
    final static String[] COMPARED = {MakeNull.FORM_LINE, MakeNull.SAMPLES_LINE, MakeNull.GENES_LINE, MakeNull.EXPS_LINE, MakeNull.ABS_LINE, MakeNull.FRXNSIGN_LINE};
    /*The options of MakeNull that name an input file: those that every run must have, and those
    that only some criteria need (neededInputs). They are here and not in MakeNull because this
    program is also run without the R interface, which the class MakeNull needs to be loaded:
    only constants the compiler copies can be taken from it.*/
    final static String[] ALWAYS_NEEDED = {"-source", "-intxt", "-inR"}, SOMETIMES_NEEDED = {"-infeat", "-inTF", "-genes"};
    /*What standard output says about tables whose tasks did not record their settings. The
    list is that of the pull requests that changed what a table holds.*/
    final static String OLD_TABLES = "these old tables must be made again before they are averaged: from before pull request 93, tables of a criterion that R scores, " +
            "made without -chunked by a build from the source, and tables of a run in which a score failed or was undefined, or an IQR failed; tables of a TF criterion from before " +
            "pull request 115 made without a TF map; chunked ones from before pull request 147; tables of a TF criterion from before pull request 142 with a map of one TF " +
            "or a map that lacks some of the genes, and from before pull request 151 with a map of two or more TFs";
    /*the most characters of a value from a report that a message shows*/
    final static int SHOWN = 200;

    /*The word in the names of the scale tables, for each label: halfIQR or 0.5IQR.*/
    String[] words = new String[labels.length];

    double[][] rawmean, rawsd;
    double[][] rawmeanspecial, rawsdspecial;


    int[] special_crit = {0, 1, 32, 33, 34, 35};

    final static String[] labels = {
            "EXPR_INTER_MEDIAN",   //1
            "EXPR_INTER_0.5IQR",
            "EXPR_MSER_MEDIAN",       //3
            "EXPR_MSER_0.5IQR",
            "EXPR_MSE_MEDIAN",           //5
            "EXPR_MSE_0.5IQR",
            "EXPR_MSEC_MEDIAN",          //7
            "EXPR_MSEC_0.5IQR",
            "EXPR_MADR_MEDIAN",             //9
            "EXPR_MADR_0.5IQR",
            "EXPR_KENDALLR_MEDIAN",            //11
            "EXPR_KENDALLR_0.5IQR",
            "EXPR_KENDALLC_MEDIAN",                //13
            "EXPR_KENDALLC_0.5IQR",
            "EXPR_BINARYR_MEDIAN",                     //15
            "EXPR_BINARYR_0.5IQR",
            "EXPR_BINARYC_MEDIAN",                         //17
            "EXPR_BINARYC_0.5IQR",
            "EXPR_FEMR_MEDIAN",                           //19
            "EXPR_FEMR_0.5IQR",
            "EXPR_FEMC_MEDIAN",                           //21
            "EXPR_FEMC_0.5IQR",
            "EXPR_LARSRE_MEDIAN",                          //23
            "EXPR_LARSRE_0.5IQR",
            "EXPR_LARSCE_MEDIAN",                          //25
            "EXPR_LARSCE_0.5IQR",
            "EXPR_MEAN_MEDIAN",                            //27
            "EXPR_MEAN_0.5IQR",
            "EXPR_MEDCMEAN_MEDIAN",                        //29
            "EXPR_MEDCMEAN_0.5IQR",
            "EXPR_MEDRMEAN_MEDIAN",                        //31
            "EXPR_MEDRMEAN_0.5IQR",
            "EXPR_MAXTF_MEDIAN",                           //33
            "EXPR_MAXTF_0.5IQR",

            "EXPR_FEAT_MEDIAN",                           //35
            "EXPR_FEAT_0.5IQR",


            /*       "EXPR_MSE_MEAN_MEDIAN",
                   "EXPR_MSE_MEAN_0.5IQR",
                   "EXPR_MSER_MEDRMEAN_MEDIAN",
                   "EXPR_MSER_MEDRMEAN_0.5IQR",
                   "EXPR_MSEC_MEDCMEAN_MEDIAN",
                   "EXPR_MSEC_MEDCMEAN_0.5IQR",
                   "EXPR_MSER_FEMR_MEDRMEAN_MEDIAN",
                   "EXPR_MSER_FEMR_MEDRMEAN_0.5IQR",
                   "EXPR_MSEC_FEMC_MEDCMEAN_MEDIAN",
                   "EXPR_MSEC_FEMC_MEDCMEAN_0.5IQR",

                   "EXPR_MSE_KENDALLR_MEDIAN",
                   "EXPR_MSE_KENDALLR_0.5IQR",
                   "EXPR_MSER_KENDALLR_MEDIAN",
                   "EXPR_MSER_KENDALLR_0.5IQR",
                   "EXPR_MSEC_KENDALLC_MEDIAN",
                   "EXPR_MSEC_KENDALLC_0.5IQR",

                   "EXPR_MSE_KENDALLR_MEAN_MEDIAN",
                   "EXPR_MSE_KENDALLR_MEAN_0.5IQR",
                   "EXPR_MSER_KENDALLR_MEDRMEAN_MEDIAN",
                   "EXPR_MSER_KENDALLR_MEDRMEAN_0.5IQR",
                   "EXPR_MSEC_KENDALLC_MEDCMEAN_MEDIAN",
                   "EXPR_MSEC_KENDALLC_MEDCMEAN_0.5IQR",

                   "EXPR_MSE_KENDALLR_FEMR_MEDIAN",
                   "EXPR_MSE_KENDALLR_FEMR_0.5IQR",
                   "EXPR_MSE_KENDALLR_FEMC_MEDIAN",
                   "EXPR_MSE_KENDALLR_FEMC_0.5IQR",
                   "EXPR_MSER_KENDALLR_FEMR_MEDIAN",
                   "EXPR_MSER_KENDALLR_FEMR_0.5IQR",
                   "EXPR_MSEC_KENDALLC_FEMC_MEDIAN",
                   "EXPR_MSEC_KENDALLC_FEMC_0.5IQR",

                   "EXPR_MSE_KENDALLR_FEMR_MEDRMEAN_MEDIAN",
                   "EXPR_MSE_KENDALLR_FEMR_MEDRMEAN_0.5IQR",
                   "EXPR_MSE_KENDALLC_FEMC_MEDCMEAN_MEDIAN",
                   "EXPR_MSE_KENDALLC_FEMC_MEDCMEAN_0.5IQR",
                   "EXPR_MSER_KENDALLR_FEMR_MEDRMEAN_MEDIAN",
                   "EXPR_MSER_KENDALLR_FEMR_MEDRMEAN_0.5IQR",
                   "EXPR_MSEC_KENDALLC_FEMC_MEDCMEAN_MEDIAN",
                   "EXPR_MSEC_KENDALLC_FEMC_MEDCMEAN_0.5IQR",
       */
            "EXPR_CORR_MEDIAN",//79
            "EXPR_CORR_0.5IQR",//79
            "EXPR_CORC_MEDIAN",//80"
            "EXPR_CORC_0.5IQR",//80"
            /*"EXPR_CORR_MEDRMEAN_MEDIAN",//79
            "EXPR_CORR_MEDRMEAN_0.5IQR",//79
            "EXPR_CORC_MEDCMEAN_MEDIAN",//80
            "EXPR_CORC_MEDCMEAN_0.5IQR",//80*/

            /*"EXPR_MSE_CORR_MEDIAN",//81
            "EXPR_MSE_CORR_0.5IQR",//81
            "EXPR_MSE_CORC_MEDIAN",//82
            "EXPR_MSE_CORC_0.5IQR",//82
            "EXPR_MSE_CORR_MEDRMEAN_MEDIAN",//81
            "EXPR_MSE_CORR_MEDRMEAN_0.5IQR",//81
            "EXPR_MSE_CORC_MEDCMEAN_MEDIAN",//82
            "EXPR_MSE_CORC_MEDCMEAN_0.5IQR",//82
            "EXPR_MSER_CORR_MEDIAN",//83
            "EXPR_MSER_CORR_0.5IQR",//83
            "EXPR_MSEC_CORC_MEDIAN",//84
            "EXPR_MSEC_CORC_0.5IQR",//84
            "EXPR_MSER_CORR_MEDRMEAN_MEDIAN",//83
            "EXPR_MSER_CORR_MEDRMEAN_0.5IQR",//83
            "EXPR_MSEC_CORC_MEDCMEAN_MEDIAN",//84
            "EXPR_MSEC_CORC_MEDCMEAN_0.5IQR",//84
            "EXPR_MSER_CORR_KENDALLR_MEDIAN",//85
            "EXPR_MSER_CORR_KENDALLR_0.5IQR",//85
            "EXPR_MSEC_CORC_KENDALLC_MEDIAN",//86
            "EXPR_MSEC_CORC_KENDALLC_0.5IQR",//86
            "EXPR_MSER_CORR_KENDALLR_MEDRMEAN_MEDIAN",//85
            "EXPR_MSER_CORR_KENDALLR_MEDRMEAN_0.5IQR",//85
            "EXPR_MSEC_CORC_KENDALLC_MEDCMEAN_MEDIAN",//86
            "EXPR_MSEC_CORC_KENDALLC_MEDCMEAN_0.5IQR",//86
            "EXPR_CORR_KENDALLR_MEDIAN",//87
            "EXPR_CORR_KENDALLR_0.5IQR",//87
            "EXPR_CORC_KENDALLC_MEDIAN",//88
            "EXPR_CORC_KENDALLC_0.5IQR",//88
            "EXPR_CORR_KENDALLR_MEDRMEAN_MEDIAN",//87
            "EXPR_CORR_KENDALLR_MEDRMEAN_0.5IQR",//87
            "EXPR_CORC_KENDALLC_MEDCMEAN_MEDIAN",//88
            "EXPR_CORC_KENDALLC_MEDCMEAN_0.5IQR",//88
            "EXPR_MSER_CORR_KENDALLR_FEMR_MEDIAN",//89
            "EXPR_MSER_CORR_KENDALLR_FEMR_0.5IQR",//89
            "EXPR_MSEC_CORC_KENDALLC_FEMC_MEDIAN",//90
            "EXPR_MSEC_CORC_KENDALLC_FEMC_0.5IQR",//90
            "EXPR_MSER_CORR_KENDALLR_FEMR_MEDRMEAN_MEDIAN",//89
            "EXPR_MSER_CORR_KENDALLR_FEMR_MEDRMEAN_0.5IQR",//89
            "EXPR_MSEC_CORC_KENDALLC_FEMC_MEDCMEAN_MEDIAN",//90
            "EXPR_MSEC_CORC_KENDALLC_FEMC_MEDCMEAN_0.5IQR",//90*/

            "EXPR_EUCR_MEDIAN",//79
            "EXPR_EUCR_0.5IQR",//79
            "EXPR_EUCC_MEDIAN",//80
            "EXPR_EUCC_0.5IQR",//80

            "EXPR_KENDALL_MEDIAN",
            "EXPR_KENDALL_0.5IQR",
            "EXPR_BINARY_MEDIAN",
            "EXPR_BINARY_0.5IQR",
            "EXPR_FEM_MEDIAN",
            "EXPR_FEM_0.5IQR",

            "EXPR_LARS_MEDIAN",
            "EXPR_LARS_0.5IQR",

            "EXPR_COR_MEDIAN",
            "EXPR_COR_0.5IQR",

            "EXPR_EUC_MEDIAN",
            "EXPR_EUC_0.5IQR",


            "EXPR_SPEARMANR_MEDIAN",
            "EXPR_SPEARMANR_0.5IQR",
            "EXPR_SPEARMANC_MEDIAN",
            "EXPR_SPEARMANC_0.5IQR",
            "EXPR_SPEARMAN_MEDIAN",
            "EXPR_SPEARMAN_0.5IQR"

            /*"EXPR_MSE_MAXTF_MEDIAN",
            "EXPR_MSE_MAXTF_0.5IQR",
            "EXPR_MSE_MEAN_MAXTF_MEDIAN",
            "EXPR_MSE_MEAN_MAXTF_0.5IQR",
            "EXPR_MSER_MAXTF_MEDIAN",
            "EXPR_MSER_MAXTF_0.5IQR",
            "EXPR_MSER_MEDRMEAN_MAXTF_MEDIAN",
            "EXPR_MSER_MEDRMEAN_MAXTF_0.5IQR",
            "EXPR_MSEC_MAXTF_MEDIAN",
            "EXPR_MSEC_MAXTF_0.5IQR",
            "EXPR_MSEC_MEDCMEAN_MAXTF_MEDIAN",
            "EXPR_MSEC_MEDCMEAN_MAXTF_0.5IQR",
            "EXPR_MEAN_MAXTF_MEDIAN",
            "EXPR_MEAN_MAXTF_0.5IQR",
            "EXPR_MEDRMEAN_MAXTF_MEDIAN",
            "EXPR_MEDRMEAN_MAXTF_0.5IQR",
            "EXPR_MEDCMEAN_MAXTF_MEDIAN",
            "EXPR_MEDCMEAN_MAXTF_0.5IQR",*/
    };

    final static String[] critlabels = {
            "INTER", //Rauf's change made into captials
            "INTER",//1
            "MSER",
            "MSER",//3
            "MSE",
            "MSE",//5
            "MSEC",
            "MSEC",//7
            "MADR",
            "MADR",//9
            "KENDALLR",
            "KENDALLR",//11
            "KENDALLC",
            "KENDALLC",//13
            "BINARYR",
            "BINARYR",//11
            "BINARYC",
            "BINARYC",//13
            "FEMR",
            "FEMR",//15
            "FEMC",
            "FEMC",//17
            "LARSRE",
            "LARSRE",//19
            "LARSCE",
            "LARSCE",//21
            "MEAN",
            "MEAN",//23
            "MEDCMEAN",
            "MEDCMEAN",//25
            "MEDRMEAN",
            "MEDRMEAN",//27
            "MAXTF",
            "MAXTF",//29
            "FEAT", //Rauf's change made into capitals
            "FEAT",

            /*"MSE_MEAN",
            "MSE_MEAN",
            "MSER_MEDRMEAN",
            "MSER_MEDRMEAN",
            "MSEC_MEDCMEAN",
            "MSEC_MEDCMEAN",
            "MSER_FEMR_MEDRMEAN",
            "MSER_FEMR_MEDRMEAN",
            "MSEC_FEMC_MEDCMEAN",
            "MSEC_FEMC_MEDCMEAN",

            "MSE_Kendall",
            "MSE_Kendall",
            "MSER_Kendall",
            "MSER_Kendall",
            "MSEC_KendallC",
            "MSEC_KendallC",

            "MSE_KendallR_MEAN",
            "MSE_KendallR_MEAN",
            "MSER_KendallR_MEDRMEAN",
            "MSER_KendallR_MEDRMEAN",
            "MSEC_KendallC_MEDCMEAN",
            "MSEC_KendallC_MEDCMEAN",

            "MSE_KendallR_FEMR",
            "MSE_KendallR_FEMR",
            "MSE_KendallR_FEMC",
            "MSE_KendallR_FEMC",
            "MSER_KendallR_FEMR",
            "MSER_KendallR_FEMR",
            "MSEC_KendallC_FEMC",
            "MSEC_KendallC_FEMC",

            "MSE_KendallR_FEMR_MEDRMEAN",
            "MSE_KendallR_FEMR_MEDRMEAN",
            "MSE_KendallR_FEMC_MEDCMEAN",
            "MSE_KendallR_FEMC_MEDCMEAN",
            "MSER_KendallR_FEMR_MEDRMEAN",
            "MSER_KendallR_FEMR_MEDRMEAN",
            "MSEC_KendallC_FEMC_MEDCMEAN",
            "MSEC_KendallC_FEMC_MEDCMEAN",*/

            "CORR",
            "CORR",
            "CORC",
            "CORC",
            /*"CORR_MEDRMEAN",
            "CORR_MEDRMEAN",
            "CORC_MEDCMEAN",
            "CORC_MEDCMEAN",

            "MSE_CORR",
            "MSE_CORR",
            "MSE_CORC",
            "MSE_CORC",
            "MSE_CORR_MEDRMEAN",
            "MSE_CORR_MEDRMEAN",
            "MSE_CORC_MEDCMEAN",
            "MSE_CORC_MEDCMEAN",
            "MSER_CORR",
            "MSER_CORR",
            "MSEC_CORC",
            "MSEC_CORC",
            "MSER_CORR_MEDRMEAN",
            "MSER_CORR_MEDRMEAN",
            "MSEC_CORC_MEDCMEAN",
            "MSEC_CORC_MEDCMEAN",
            "MSER_KendallR_CORR",
            "MSER_KendallR_CORR",
            "MSEC_KendallC_CORC",
            "MSEC_KendallC_CORC",
            "MSER_KendallR_CORR_MEDRMEAN",
            "MSER_KendallR_CORR_MEDRMEAN",
            "MSEC_KendallC_CORC_MEDCMEAN",
            "MSEC_KendallC_CORC_MEDCMEAN",
            "KendallR_CORR",
            "KendallR_CORR",
            "KendallC_CORC",
            "KendallC_CORC",
            "KendallR_CORR_MEDRMEAN",
            "KendallR_CORR_MEDRMEAN",
            "KendallC_CORC_MEDCMEAN",
            "KendallC_CORC_MEDCMEAN",
            "MSER_KendallR_CORR_FEMR",
            "MSER_KendallR_CORR_FEMR",
            "MSEC_KendallC_CORC_FEMC",
            "MSEC_KendallC_CORC_FEMC",
            "MSER_KendallR_CORR_FEMR_MEDRMEAN",
            "MSER_KendallR_CORR_FEMR_MEDRMEAN",
            "MSEC_KendallC_CORC_FEMC_MEDCMEAN",
            "MSEC_KendallC_CORC_FEMC_MEDCMEAN",
*/
            "EUCR",
            "EUCR",
            "EUCC",
            "EUCC",

            "KENDALL",
            "KENDALL",
            "BINARY",
            "BINARY",
            "FEM",
            "FEM",

            "LARS",
            "LARS",
            "COR",
            "COR",
            "EUC",
            "EUC",

            "SPEARMANR",
            "SPEARMANR",
            "SPEARMANC",
            "SPEARMANC",
            "SPEARMAN",
            "SPEARMAN"


            /* "MSE_MAXTF",
            "MSE_MAXTF",
            "MSE_MEAN_MAXTF",
            "MSE_MEAN_MAXTF",
            "MSER_MAXTF",
            "MSER_MAXTF",
            "MSER_MEDRMEAN_MAXTF",
            "MSER_MEDRMEAN_MAXTF",
            "MSEC_MAXTF",
            "MSEC_MAXTF",
            "MSEC_MEDCMEAN_MAXTF",
            "MSEC_MEDCMEAN_MAXTF",

            "MEAN_MAXTF",
            "MEAN_MAXTF",
            "MEDRMEAN_MAXTF",
            "MEDRMEAN_MAXTF",
            "MEDCMEAN_MAXTF",
            "MEDCMEAN_MAXTF",*/
    };

    int[] gene_sample_indices = {};
    int[] exp_sample_indices = {};


    //alphabetical order of mean and sd statistics
    int meanindex = 0;
    int sdindex = 1;


    /**
     * The two forms of before, <dir> <outfile prefix> and the same with a debug flag, and
     * after them, in any order and each at most once, -prefix with the prefix of the null
     * tasks, -tasks with their number and -crits with the criteria to average, written as for
     * MakeNull. Arguments that cannot be read end the process with
     * the syntax on standard output, one failure line on standard error and status 2.
     *
     * @param args
     */
    public InterPolateNulls(String[] args) {
        //MoreArray.printArray(args);
        String wrong = readArguments(args);
        if (wrong != null) {
            System.out.println(SYNTAX);
            refuse(ARGUMENTS, wrong);
        }
        doDir(args);
        System.exit(0);
    }

    /**
     * @param args
     * @return null, or what is wrong with the arguments
     */
    private String readArguments(String[] args) {
        if (args == null)
            return "there are no arguments";
        int positional = args.length;
        for (int i = 0; i < args.length; i++) {
            if (args[i] == null)
                return "an argument is missing";
            if (i >= 2 && positional == args.length && (args[i].equals("-prefix") || args[i].equals("-tasks") || args[i].equals("-crits")))
                positional = i;
        }
        if (positional != 2 && positional != 3)
            return "the directory of the null tables and the prefix of the output files are needed, and one debug flag may follow them: " +
                    "the number of such arguments is " + positional;
        if (positional == 3)
            debug = StringUtil.isTrueorYes(args[2]);
        boolean prefix_given = false, tasks_given = false;
        for (int i = positional; i < args.length; i += 2) {
            String option = args[i];
            if (!option.equals("-prefix") && !option.equals("-tasks") && !option.equals("-crits"))
                return "the option " + option + " is not known";
            if (i + 1 >= args.length)
                return "the option " + option + " has no value";
            String value = args[i + 1];
            if (option.equals("-prefix")) {
                if (prefix_given)
                    return "the option -prefix is given twice";
                if (value.length() == 0)
                    return "the option -prefix has an empty value";
                prefix_given = true;
                task_prefix = value;
            } else if (option.equals("-crits")) {
                if (asked != null)
                    return "the option -crits is given twice";
                try {
                    asked = tableLabels(value);
                } catch (IllegalArgumentException e) {
                    return "the option -crits " + value + ": " + e.getMessage();
                }
                if (asked.size() == 0)
                    return "the option -crits names no criterion that has a null table: " + value;
            } else {
                if (tasks_given)
                    return "the option -tasks is given twice";
                tasks_given = true;
                try {
                    task_count = Integer.parseInt(value);
                } catch (NumberFormatException e) {
                    task_count = -1;
                }
                if (task_count < 1)
                    return "the option -tasks takes a whole number of at least 1: " + value;
            }
        }
        return null;
    }

    /**
     * The criteria of a run that get a null table. The labels are taken apart as MakeNull does
     * it, and the label of the table is the one AssignCrit gives, which names the tables of
     * MakeNull: MSER for MSERMAXTF. A label with nonull gets no table. Where two labels give one
     * table the later counts, because MakeNull writes its table over the other.
     *
     * @param crits the criteria as MakeNull and MAKflow take them, joined by underscores or commas
     * @return the label of each table, in upper case as in critlabels, and the label the
     *         criterion was given by, in upper case
     * @throws IllegalArgumentException for a label that is not known; the message names it
     */
    final static LinkedHashMap<String, String> tableLabels(String crits) {
        String[] given = crits.split(crits.indexOf("_") != -1 ? "_" : ",");
        //AssignCrit writes the labels of the tables into the array it is given
        AssignCrit assign = new AssignCrit((String[]) given.clone());
        LinkedHashMap<String, String> tables_of = new LinkedHashMap<String, String>();
        for (int i = 0; i < given.length; i++) {
            String label = assign.labels[i].toUpperCase();
            //the index 0 is how AssignCrit says that it does not know a label
            if (assign.CRITindex[i] == 0)
                throw new IllegalArgumentException(given[i].length() == 0 ? "an empty criterion label" : "the criterion label " + given[i] + " is not known");
            if (given[i].toLowerCase().indexOf("nonull") != -1)
                continue;
            if (MoreArray.getArrayInd(critlabels, label) == -1)
                throw new IllegalArgumentException("the criterion " + given[i] + " has no averaged table");
            tables_of.put(label, given[i].toUpperCase());
        }
        return tables_of;
    }

    /**
     * The averaged tables of null tasks that this version of MakeNull made.
     *
     * @param prefix the prefix of the output files
     * @param crits  the criteria of the run, as for tableLabels
     * @return for each criterion that gets a table the paths of its two averages
     */
    final static ArrayList<String> averagedTables(String prefix, String crits) {
        return averagedTables(prefix, crits, NullScale.HALF);
    }

    /**
     * The averaged tables a run writes. Level 5 of MAKflow asks for these before it smooths.
     *
     * @param prefix the prefix of the output files
     * @param crits  the criteria of the run, as for tableLabels
     * @param word   the word in the names of the scale tables of the null tasks, halfIQR or 0.5IQR
     * @return for each criterion that gets a table the paths of its two averages
     */
    final static ArrayList<String> averagedTables(String prefix, String crits, String word) {
        LinkedHashMap<String, String> tables_of = tableLabels(crits);
        ArrayList<String> paths = new ArrayList<String>();
        for (int j = 0; j < labels.length; j++)
            if (tables_of.containsKey(critlabels[j]))
                paths.add(averagedTable(prefix, j, word));
        return paths;
    }

    /**
     * @param prefix the prefix of the output files
     * @param j      index of a label
     * @param word   the word in the names of the scale tables
     * @return the path of the averaged table of this label
     */
    private static String averagedTable(String prefix, int j, String word) {
        return prefix + critlabels[j] + "_" + (j % 2 == 0 ? "median" : word) + "_raw.txt";
    }

    /**
     * A label as the names of tables hold it, in upper case.
     *
     * @param j    index of a label
     * @param word the word in the names of the scale tables
     * @return the label; that of a scale table with the word
     */
    private static String labelOf(int j, String word) {
        return j % 2 == 0 ? labels[j] : labels[j].substring(0, labels[j].length() - NullScale.FULL.length()) + word.toUpperCase(Locale.ROOT);
    }

    /**
     * Ends the process for an input this tool does not take, with status 2.
     *
     * @param stage
     * @param reason
     */
    private static void refuse(String stage, String reason) {
        end(new MinerFailure(MinerFailure.EXIT_BAD_INPUT, stage, reason, null, null, null, null));
    }

    /**
     * Ends the process: one failure line on standard error, in the format of every MAK failure
     * line, and the status of the failure. The line is printed and the process is ended here
     * and not through MinerFailure.exitProcess, which ends R and loads JRI for that: this tool
     * does not start R.
     *
     * @param failure
     */
    private static void end(MinerFailure failure) {
        System.out.flush();
        System.err.println(failure.line());
        System.err.flush();
        System.exit(failure.exit_code);
    }

    /**
     * @param args
     */
    private void makePseudoCountFile(String[] args) throws IOException {
        File dir = new File(args[0]);
        File[] directoryListing = dir.listFiles();
        HashMap min_vals = null;
        if (directoryListing != null) {
            for (File child : directoryListing) {
                // Do something with child
                String fname = child.getName();
                if (fname.endsWith("_vals.txt")) {
                    String criteria = fname.split("_")[-2];
                    FileInputStream fstream = new FileInputStream(dir + fname);
                    BufferedReader br = new BufferedReader(new InputStreamReader(fstream));
                    String line;
                    String min = (String) min_vals.get(criteria);
                    if (min == null) {
                        min_vals.put(criteria, "250.0");
                    }
                    int count = 0;
                    while ((line = br.readLine()) != null) {
                        String[] ls = line.split("\t");
                        for (int i = 2; i < ls.length; i++) {
                            String str_val = ls[i];
                            double val = Double.parseDouble(str_val);
                            String str_min_val = (String) min_vals.get(criteria);
                            double min_val = Double.parseDouble(str_min_val);
                            if (val < min_val) {
                                // min_val
                            }
                        }
                    }

                }
            }
        }
        outf = args[1];

        PrintWriter writer = new PrintWriter(outf + "", "UTF-8");

    }

    /**
     * Averages the tables of a directory, when the directory holds a complete set.
     * <p/>
     * Names. A file is taken as a table when its name ends in .txt, starts with the prefix of
     * the null tasks and an underscore when that prefix is given, and holds the label of a
     * table as before. Every other name is passed by and listed on standard output. With -crits
     * the tables of every other criterion are passed by too: they are not read and not compared.
     * A criterion that -crits names must have tables.
     * <p/>
     * The set. Before anything is written:
     * - the seed of every table is read from the end of its name (label, underscore, seed,
     * .txt), as MakeNull writes it;
     * - for every criterion that has a table, the seeds with a median table are the seeds
     * with a scale table, each once, and, when the number of tasks is given, they are the
     * seeds 1 to that number, the seeds MAKflow gives its tasks;
     * - the scale tables all have the same word in their names, halfIQR or 0.5IQR, over all
     * criteria that are averaged (scaleWords);
     * - the redraw reports of the tasks, which MakeNull writes into the directory beside
     * the tables whose name is that of the tables directory and "_out", each say "outcome
     * ok" on their first line; when the number of tasks is given, there is exactly one for
     * every seed from 1 to that number and none for another seed (with the prefix given, a
     * report is one of the null tasks when its name starts with the prefix, or when MakeNull
     * shortened its name and cut that prefix); when it is not given, a
     * task that left neither a table nor a report cannot be seen, and standard output says
     * so, but when there are reports, every seed with a table has one and every seed with a
     * report has a table;
     * - the tasks whose tables are averaged together, which are those of one criterion, were
     * made alike, by the settings in their redraw reports (compareSettings);
     * - every table can be read, has the rows and the numbers of cells that MakeNull writes
     * (checkLines), holds finite numbers, and has the sizes of the other tables of its
     * criterion.
     * <p/>
     * Everything that fails is collected. Standard output says what was taken and what was
     * passed by. If anything failed, nothing is written, standard output lists it, standard
     * error gets one failure line that names all of it, and the process ends with status 2. Otherwise the averages are made in the order of the
     * directory listing, as before, and written at the end.
     *
     * @param args
     */
    private void doDir(String[] args) {
        File dir = new File(args[0]);
        outf = args[1];
        if (!dir.exists())
            refuse(CHECK, "the directory of the null tables does not exist: " + args[0]);
        if (!dir.isDirectory())
            refuse(CHECK, "the directory of the null tables is not a directory: " + args[0]);
        String[] list = dir.list();
        if (list == null)
            refuse(CHECK, "the directory of the null tables cannot be read: " + args[0]);

        ArrayList<String> wrong = new ArrayList<String>();

        //the names of the tables, for each label in the order of the directory listing
        ArrayList<String>[] taken = new ArrayList[labels.length];
        ArrayList<Long>[] seeds = new ArrayList[labels.length];
        for (int j = 0; j < labels.length; j++) {
            taken[j] = new ArrayList<String>();
            seeds[j] = new ArrayList<Long>();
        }
        //the word in the name of each scale table that is taken
        HashMap<String, String> word_of = new HashMap<String, String>();
        ArrayList<String> passed = new ArrayList<String>();
        int count_taken = 0;
        //the seeds of the tables that -crits does not ask for
        TreeSet<Long> seeds_passed = new TreeSet<Long>();
        for (int i = 0; i < list.length; i++) {
            String name = list[i];
            if (!name.endsWith(".txt")) {
                passed.add(name + " (the name does not end in .txt)");
                continue;
            }
            if (task_prefix != null && !name.startsWith(task_prefix + "_")) {
                passed.add(name + " (the name does not start with " + task_prefix + "_)");
                continue;
            }
            int label = -1, other = -1, held = 0;
            String word = null, other_word = null;
            for (int j = 0; j < labels.length; j++) {
                for (String w : NullScale.WORDS) {
                    //a median table has no such word: it is looked at once
                    if (j % 2 == meanindex && w != NullScale.WORDS[0] || !takes(name, j, w))
                        continue;
                    held++;
                    if (asked != null && !asked.containsKey(critlabels[j])) {
                        other = j;
                        other_word = w;
                    } else if (label == -1) {
                        label = j;
                        word = w;
                    }
                }
            }
            if (held == 0) {
                passed.add(name + " (the name holds no table label)");
                continue;
            }
            if (label == -1) {
                passed.add(name + " (a table of " + critlabels[other] + ", which -crits does not ask for)");
                Long seed = seedAfter(name.toUpperCase(Locale.ROOT), labelOf(other, other_word), ".TXT");
                if (seed != null)
                    seeds_passed.add(seed);
                continue;
            }
            if (held > 1) {
                wrong.add("the name of " + name + " holds more than one table label");
                continue;
            }
            Long seed = seedAfter(name.toUpperCase(Locale.ROOT), labelOf(label, word), ".TXT");
            if (seed == null) {
                wrong.add("the seed of the table " + name + " cannot be read: its name does not end in " + labelOf(label, word) + ", an underscore, the seed and .txt");
                continue;
            }
            taken[label].add(name);
            seeds[label].add(seed);
            if (label % 2 == sdindex)
                word_of.put(name, word);
            count_taken++;
        }
        for (int j = 0; asked != null && j + 1 < labels.length; j += 2)
            if (asked.containsKey(critlabels[j]) && taken[j].size() == 0 && taken[j + 1].size() == 0)
                wrong.add("there is no table of " + critlabels[j] + ", which -crits asks for");
        String mixed = scaleWords(taken, word_of);
        if (mixed != null)
            wrong.add(mixed);
        if (count_taken == 0 && wrong.size() == 0)
            wrong.add("the directory holds no null table" + (task_prefix != null ? " whose name starts with " + task_prefix + "_" : ""));

        //the redraw reports of the tasks: seed, then the names of the reports with that seed
        TreeMap<Long, ArrayList<String>> reports = new TreeMap<Long, ArrayList<String>>();
        //the head of each report with outcome ok, line by line: the seed, then name and value
        TreeMap<Long, ArrayList<Map<String, String>>> heads = new TreeMap<Long, ArrayList<Map<String, String>>>();
        File report_dir = new File(dir.getPath() + "_out");
        ArrayList<String> passed_reports = new ArrayList<String>();
        String[] report_list = null;
        if (report_dir.exists()) {
            report_list = report_dir.isDirectory() ? report_dir.list() : null;
            if (report_list == null)
                wrong.add("the directory of the redraw reports cannot be read: " + report_dir.getPath());
        }
        for (int i = 0; report_list != null && i < report_list.length; i++) {
            String name = report_list[i];
            if (!name.endsWith(".txt") || name.indexOf("_redraws_") == -1) {
                passed_reports.add(name + " (not the name of a redraw report)");
                continue;
            }
            if (task_prefix != null && !name.startsWith(task_prefix + "_") && !isCutReportName(name, task_prefix + "_")) {
                passed_reports.add(name + " (the name does not start with " + task_prefix + "_)");
                continue;
            }
            Long seed = seedAfter(name, "", ".txt");
            if (seed == null) {
                wrong.add("the seed of the redraw report " + name + " cannot be read: its name does not end in an underscore, the seed and .txt");
                continue;
            }
            if (reports.get(seed) == null)
                reports.put(seed, new ArrayList<String>());
            reports.get(seed).add(name);
            String first = null;
            Map<String, String> head = new LinkedHashMap<String, String>();
            try {
                BufferedReader in = new BufferedReader(new FileReader(new File(report_dir, name)));
                try {
                    first = in.readLine();
                    //the head ends with the column names, whose first is criterion
                    for (String s = in.readLine(); s != null && !s.startsWith("criterion\t"); s = in.readLine()) {
                        //a line that lost its value counts as a line without one
                        int tab = s.indexOf('\t');
                        head.put(tab == -1 ? s : s.substring(0, tab), tab == -1 ? "" : s.substring(tab + 1));
                    }
                } finally {
                    in.close();
                }
            } catch (Throwable e) {
                wrong.add("the redraw report " + name + " cannot be read: " + MinerFailure.describe(e));
                continue;
            }
            if (!OUTCOME_OK.equals(first))
                wrong.add("the redraw report of seed " + seed + " does not say outcome ok: the first line of " + name + " is " +
                        (first == null ? "missing" : "'" + (first.length() > 60 ? first.substring(0, 60) : first).replace('\t', ' ') + "'"));
            else {
                if (heads.get(seed) == null)
                    heads.put(seed, new ArrayList<Map<String, String>>());
                heads.get(seed).add(head);
            }
        }
        if (task_count > 0) {
            TreeSet<Long> none = new TreeSet<Long>();
            for (long t = 1; t <= task_count; t++)
                if (reports.get(t) == null)
                    none.add(t);
            if (none.size() > 0)
                wrong.add("there is no redraw report for " + plural(none.size(), "task") + " " + ranges(none) + " of " + task_count +
                        " in " + report_dir.getPath());
            for (Long seed : reports.keySet()) {
                if (seed < 1 || seed > task_count)
                    wrong.add("there is a redraw report of seed " + seed + ", which is not one of the " + task_count + " tasks: " + reports.get(seed));
                else if (reports.get(seed).size() > 1)
                    wrong.add("there are " + reports.get(seed).size() + " redraw reports for task " + seed + ": " + reports.get(seed));
            }
        }

        //for every criterion that has a table: the same seeds, each once, for both of its tables
        TreeSet<Long> seeds_with_tables = new TreeSet<Long>();
        for (int j = 0; j + 1 < labels.length; j += 2) {
            if (taken[j].size() == 0 && taken[j + 1].size() == 0)
                continue;
            String crit = critlabels[j];
            TreeSet<Long> median = new TreeSet<Long>(seeds[j + meanindex]), iqr = new TreeSet<Long>(seeds[j + sdindex]);
            seeds_with_tables.addAll(median);
            seeds_with_tables.addAll(iqr);
            //with both words in the directory no single one names what is missing or there twice
            String scale = mixed == null ? words[j + sdindex] : "scale";
            for (int k = 0; k < 2; k++) {
                String kind = k == meanindex ? "median" : scale;
                for (Long seed : new TreeSet<Long>(seeds[j + k])) {
                    ArrayList<String> same = new ArrayList<String>();
                    for (int a = 0; a < seeds[j + k].size(); a++)
                        if (seeds[j + k].get(a).equals(seed))
                            same.add(taken[j + k].get(a));
                    if (same.size() > 1)
                        wrong.add("there are " + same.size() + " " + kind + " tables of " + crit + " for seed " + seed + ": " + same);
                }
            }
            TreeSet<Long> only = new TreeSet<Long>(median);
            only.removeAll(iqr);
            if (only.size() > 0)
                wrong.add("there is no " + scale + " table of " + crit + " for " + plural(only.size(), "seed") + " " + ranges(only) + ", which " +
                        (only.size() == 1 ? "has" : "have") + " a median table");
            only = new TreeSet<Long>(iqr);
            only.removeAll(median);
            if (only.size() > 0)
                wrong.add("there is no median table of " + crit + " for " + plural(only.size(), "seed") + " " + ranges(only) + ", which " +
                        (only.size() == 1 ? "has" : "have") + " a " + scale + " table");
            if (task_count > 0) {
                TreeSet<Long> all = new TreeSet<Long>(median);
                all.addAll(iqr);
                TreeSet<Long> none = new TreeSet<Long>(), beyond = new TreeSet<Long>();
                for (long t = 1; t <= task_count; t++)
                    if (!all.contains(t))
                        none.add(t);
                for (Long seed : all)
                    if (seed < 1 || seed > task_count)
                        beyond.add(seed);
                if (none.size() > 0)
                    wrong.add("there is no table of " + crit + " for " + plural(none.size(), "task") + " " + ranges(none) + " of " + task_count);
                if (beyond.size() > 0)
                    wrong.add("there are tables of " + crit + " for " + plural(beyond.size(), "seed") + " " + ranges(beyond) +
                            ", which " + (beyond.size() == 1 ? "is" : "are") + " not among the " + task_count + " tasks");
            }
        }
        //without the number of tasks: where there are reports, every seed with a table has one,
        //and every seed with a report has a table
        if (task_count <= 0 && reports.size() > 0) {
            TreeSet<Long> none = new TreeSet<Long>(seeds_with_tables);
            none.removeAll(reports.keySet());
            if (none.size() > 0)
                wrong.add("there is no redraw report for " + plural(none.size(), "seed") + " " + ranges(none) + ", which " +
                        (none.size() == 1 ? "has" : "have") + " tables, in " + report_dir.getPath() + ", where other seeds have one");
            //and the other way round: a task that ended and whose tables are not here
            TreeSet<Long> bare = new TreeSet<Long>(reports.keySet());
            bare.removeAll(seeds_with_tables);
            bare.removeAll(seeds_passed);
            if (bare.size() > 0)
                wrong.add("there is no table for " + plural(bare.size(), "seed") + " " + ranges(bare) + ", which " +
                        (bare.size() == 1 ? "has" : "have") + " a redraw report in " + report_dir.getPath());
        }

        //what the reports say about how the tasks were made; said below when nothing is wrong
        ArrayList<String> alike = compareSettings(heads, seeds, wrong);

        //every table is read once, here, and checked; the sums below are made from what was read
        for (int j = 0; j + 1 < labels.length; j += 2) {
            ArrayList<String> read_names = new ArrayList<String>();
            for (int k = 0; k < 2; k++) {
                for (int a = 0; a < taken[j + k].size(); a++) {
                    String name = taken[j + k].get(a);
                    double[][] t;
                    String[] why = new String[1];
                    try {
                        t = readTable(new File(dir, name), isSpecial(j + k), why);
                    } catch (Throwable e) {
                        wrong.add("the table " + name + " cannot be read as a table: " + MinerFailure.describe(e));
                        continue;
                    }
                    if (t == null) {
                        wrong.add("the table " + name + " " + why[0]);
                        continue;
                    }
                    String bad = checkTable(t, isSpecial(j + k));
                    if (bad != null) {
                        wrong.add("the table " + name + " " + bad);
                        continue;
                    }
                    tables.put(name, t);
                    read_names.add(name);
                }
            }
            //the sizes of the criterion are those that more than half of its tables have
            String most = null;
            int most_count = 0;
            for (int a = 0; a < read_names.size(); a++) {
                int same = 0;
                for (int b = 0; b < read_names.size(); b++)
                    if (sameSizes(tables.get(read_names.get(a)), tables.get(read_names.get(b)), isSpecial(j)))
                        same++;
                if (same > most_count) {
                    most_count = same;
                    most = read_names.get(a);
                }
            }
            if (most_count * 2 > read_names.size()) {
                //more than half of the tables have these sizes: each other table is named
                for (int a = 0; a < read_names.size(); a++)
                    if (!sameSizes(tables.get(most), tables.get(read_names.get(a)), isSpecial(j)))
                        wrong.add("the table " + read_names.get(a) + " has other sizes than most tables of " + critlabels[j] + ", such as " + most);
            } else {
                //no sizes are those of more than half: one thing, with two tables that differ
                for (int a = 0; a < read_names.size(); a++)
                    if (!sameSizes(tables.get(most), tables.get(read_names.get(a)), isSpecial(j))) {
                        wrong.add("the tables of " + critlabels[j] + " do not have the same sizes, and no sizes are those of more than half of them: " +
                                most + " and " + read_names.get(a) + " differ");
                        break;
                    }
            }
        }

        //what was taken and what was passed by: said for a directory that is refused, too
        for (int j = 0; j < labels.length; j++)
            if (taken[j].size() > 0)
                System.out.println("taken for " + (mixed == null ? labelOf(j, words[j]) : labels[j].replace(NullScale.FULL, "scale")) + ": " + taken[j].size() + " files, seeds " + ranges(new TreeSet<Long>(seeds[j])));
        System.out.println("passed by in " + dir.getPath() + ": " + passed.size() + " names");
        for (int i = 0; i < passed.size(); i++)
            System.out.println("passed by: " + passed.get(i));
        for (int i = 0; i < passed_reports.size(); i++)
            System.out.println("passed by among the reports: " + passed_reports.get(i));

        if (wrong.size() > 0) {
            String reason = wrong.size() + (wrong.size() == 1 ? " thing is" : " things are") + " wrong with the null tables in " + args[0] + ":";
            for (int i = 0; i < wrong.size(); i++) {
                System.out.println("NOT COMPLETE " + (i + 1) + ": " + wrong.get(i));
                reason += " [" + (i + 1) + "] " + wrong.get(i);
            }
            System.out.println("nothing is written");
            refuse(CHECK, reason);
        }

        if (report_list == null)
            System.out.println("redraw reports: there is no directory " + report_dir.getPath() + ", so no report was read");
        else if (reports.size() == 0)
            System.out.println("redraw reports: no redraw report was found in " + report_dir.getPath() + "; passed by " + passed_reports.size() + " names");
        else
            System.out.println("redraw reports in " + report_dir.getPath() + ": " + reports.size() + " seeds, each with outcome ok; passed by " + passed_reports.size() + " names");
        for (int i = 0; i < alike.size(); i++)
            System.out.println(alike.get(i));
        if (task_count <= 0)
            System.out.println("the number of null tasks was not given (-tasks): a task that left neither a table nor a redraw report cannot be seen");
        if (task_prefix == null)
            System.out.println("the prefix of the null tasks was not given (-prefix): a table is taken whatever its name starts with");

        int[] countfiles = new int[2];
        //the files to write, path and content, written when every average is made
        ArrayList<Object[]> owed = new ArrayList<Object[]>();

        int[][] filecount = new int[labels.length][2];
        for (int j = 0; j < labels.length; j++) {

            rawmean = null;
            rawsd = null;

            rawmeanspecial = null;
            rawsdspecial = null;

            countfiles[0] = 0;
            countfiles[1] = 0;

            System.out.println("doDir label bf " + labelOf(j, words[j]) + "\t" + j
                    + "\t" + (j % 2) + "\t" + meanindex + "\t" + sdindex);

            countfiles = doOneCrit(taken[j], countfiles, j);
            filecount[j][0] = countfiles[0];
            filecount[j][1] = countfiles[1];
            System.out.println("doDir label af " + labelOf(j, words[j]) + "\t" + j +
                    "\t'mean' files " + countfiles[0] + "\t'sd' files " + countfiles[1]
                    + "\t" + (j % 2) + "\t" + meanindex + "\t" + sdindex);

            if (rawmean != null || rawsd != null) {
                if (countfiles[0] > 0 && j % 2 == meanindex) {
                    if (debug) {
                        System.out.println("norm " + countfiles[0]);
                        MoreArray.printArray(rawmean);
                    }
                    rawmean = stat.norm(rawmean, ((double) countfiles[0]));
                    String[][] strings = MoreArray.toString(rawmean, "", "");
                    String f = averagedTable(outf, j, words[j]);
                    owed.add(new Object[]{f, strings});
                } else if (countfiles[1] > 0 && j % 2 == sdindex) {
                    rawsd = stat.norm(rawsd, ((double) countfiles[1]));
                    String[][] strings = MoreArray.toString(rawsd, "", "");
                    String f = averagedTable(outf, j, words[j]);
                    owed.add(new Object[]{f, strings});
                }
            } else if (rawmeanspecial != null || rawsdspecial != null) {
                if (countfiles[0] > 0 && j % 2 == meanindex) {
                    rawmeanspecial = stat.norm(rawmeanspecial, ((double) countfiles[0]));
                    String[][] strings = MoreArray.toString(rawmeanspecial, "", "");
                    //String[][] out = new String[1][];
                    //out[0] = strings;
                    gene_sample_indices = stat.createNaturalNumbers(1, rawmeanspecial.length);
                    //out = MoreArray.insertRow(out, MoreArray.toStringArray(gene_sample_indices), 1);
                    String f = averagedTable(outf, j, words[j]);
                    owed.add(new Object[]{f, strings});
                } else if (countfiles[1] > 0 && j % 2 == sdindex) {
                    rawsdspecial = stat.norm(rawsdspecial, ((double) countfiles[1]));
                    String[][] strings = MoreArray.toString(rawsdspecial, "", "");
                    //String[][] out = new String[1][];
                    //out[0] = strings;
                    gene_sample_indices = stat.createNaturalNumbers(1, rawsdspecial.length);
                    //out = MoreArray.insertRow(out, MoreArray.toStringArray(gene_sample_indices), 1);
                    String f = averagedTable(outf, j, words[j]);
                    owed.add(new Object[]{f, strings});
                }
            }
        }

        writeAll(owed);

        for (int j = 0; j < labels.length; j++) {
            System.out.println("summary " + labelOf(j, words[j]) + "\t" + filecount[j][0] + "\t" + filecount[j][1]);
        }
    }

    /**
     * Finds the word in the names of the scale tables that are taken, and sets it for every label.
     * There must be one word only, for a criterion and for the directory: 0.5IQR tables hold the
     * full interquartile range and halfIQR tables half of it (NullScale), so an average of both
     * would be neither, and a directory with both holds tables of two versions of MakeNull.
     *
     * @param taken   the names of the tables, for each label
     * @param word_of the word in the name of each scale table
     * @return null, or what is wrong, with the names of all scale tables of both kinds
     */
    private String scaleWords(ArrayList<String>[] taken, HashMap<String, String> word_of) {
        String said = "";
        int kinds = 0;
        String one = NullScale.HALF;
        for (String word : NullScale.WORDS) {
            ArrayList<String> names = new ArrayList<String>();
            for (int j = sdindex; j < labels.length; j += 2)
                for (String name : taken[j])
                    if (word.equals(word_of.get(name)))
                        names.add(name);
            if (names.size() == 0)
                continue;
            java.util.Collections.sort(names);
            kinds++;
            one = word;
            said += (kinds == 1 ? "" : " and ") + "those named " + word + ", which hold " + (word.equals(NullScale.FULL) ? "the full interquartile range" : "half of it") + ": " + names;
        }
        java.util.Arrays.fill(words, one);
        return kinds < 2 ? null : "there are scale tables of two kinds, which are never averaged together: " + said;
    }

    /**
     * Writes the averaged tables: all of them to temporary files, then every target is
     * checked, and only then are the files renamed (StrictFile). A failure before the first
     * rename leaves the files of an earlier run as they were. Standard output says "writing"
     * for a table that has its name, and for no other. A table that cannot be written ends the
     * process with one failure line and status 3; the line names the file and, when a rename
     * failed after others were done, the tables that are already in place.
     *
     * @param owed for each table its path and its rows
     */
    private static void writeAll(ArrayList<Object[]> owed) {
        File[] parts = new File[owed.size()];
        String path = null, done = "";
        int named = 0;
        try {
            for (int i = 0; i < parts.length; i++) {
                path = (String) owed.get(i)[0];
                parts[i] = StrictFile.writePart(tableText((String[][]) owed.get(i)[1]), path, tempPath(path));
            }
            for (int i = 0; i < parts.length; i++) {
                path = (String) owed.get(i)[0];
                StrictFile.checkTarget(path);
            }
            for (int i = 0; i < parts.length; i++) {
                path = (String) owed.get(i)[0];
                StrictFile.rename(parts[i], path);
                named++;
                done += (done.length() == 0 ? "" : ", ") + path;
                System.out.println("writing " + path);
            }
        } catch (Exception e) {
            String reason = "could not write the averaged table " + path + ": " + MinerFailure.describe(e);
            for (int i = named; i < parts.length; i++) {
                try {
                    if (parts[i] != null)
                        StrictFile.delete(parts[i]);
                } catch (IOException e2) {
                    reason += "; " + e2.getMessage();
                }
            }
            reason += named == 0 ? ". No averaged table of this run is in place" : ". Already in place: " + done;
            end(MinerFailure.output(OUTPUT, reason, e));
        }
    }

    /**
     * The text of an averaged table as DelimFile.write(String[][], file, "\t") writes it, byte
     * for byte.
     *
     * @param rows
     * @return
     */
    private static String tableText(String[][] rows) {
        String line_end = System.getProperty("line.separator");
        StringBuffer out = new StringBuffer();
        for (int i = 0; i < rows.length; i++) {
            for (int j = 0; j < rows[i].length; j++)
                out.append(j == 0 ? "" : "\t").append(rows[i][j]);
            out.append(line_end);
        }
        return out.toString();
    }

    /**
     * The temporary file of an averaged table: in the same directory, named by 32 hexadecimal
     * digits of the SHA-256 digest of the final name, and .part. The smoothing takes every file
     * of the directory whose name holds "raw", one character and "txt", and the prefix of the
     * output files may hold anything, so a temporary name must not keep the final one.
     *
     * @param path the final path
     * @return
     */
    private static String tempPath(String path) {
        File f = new File(path);
        return new File(f.getParent(), StrictFile.digest(f.getName(), 16) + StrictFile.PART).getPath();
    }

    /**
     * Compares how the tasks were made, by the settings MakeNull writes into their redraw
     * reports. A report with another outcome than ok is not looked at: it is wrong already.
     * <p/>
     * A report that has the line table_form must name the form this program knows,
     * MakeNull.TABLE_FORM: tables of another form are not averaged, also when all have the same
     * one. Nothing else of such a report is looked at.
     * <p/>
     * For each criterion that has a table, the tasks are the reports of the seeds of its tables
     * that name the criterion. Each must have a value for every setting of COMPARED, for its
     * criteria, and for the digest of every input file that the run needs: those of
     * ALWAYS_NEEDED, and those of neededInputs for the label the criterion was given by. What
     * none of them has is wrong too. All of these must be the same. The digest of another file,
     * one that the criterion does not use, may be missing from some of them: a task needs the
     * file for a criterion it has besides. Where it is there, it must be the same. The
     * criterion must have been given by one label: the table of MSERMAXTF is named MSER. With
     * -crits it must be the label given there. The seed, the criteria a task has besides, and the path are not compared.
     * <p/>
     * Each difference, and each setting without a value, is one thing that is wrong, for all
     * the criteria that share it. A seed whose reports have settings and do not name a
     * criterion it has a table of is one, too: that table is not from the run of the report.
     * <p/>
     * A report without the line table_form was written before MakeNull recorded its settings.
     * Such reports beside others that have it are one thing that is wrong. When none has it, or
     * there is no report, nothing can be compared and the tables are averaged.
     *
     * @param heads the heads of the reports with outcome ok, by seed
     * @param seeds the seeds of the tables, for each label
     * @param wrong takes what is wrong
     * @return what standard output says when nothing is wrong: the settings the tasks share, or
     *         that they could not be compared
     */
    private ArrayList<String> compareSettings(TreeMap<Long, ArrayList<Map<String, String>>> heads, ArrayList<Long>[] seeds, ArrayList<String> wrong) {
        ArrayList<String> say = new ArrayList<String>();
        TreeSet<Long> with = new TreeSet<Long>(), without = new TreeSet<Long>(), otherForm = new TreeSet<Long>();
        int reports_with = 0, reports_without = 0;
        LinkedHashMap<String, TreeSet<Long>> forms = new LinkedHashMap<String, TreeSet<Long>>();
        for (Long seed : heads.keySet())
            for (Map<String, String> head : heads.get(seed)) {
                if (head.containsKey(MakeNull.FORM_LINE)) {
                    with.add(seed);
                    reports_with++;
                } else {
                    without.add(seed);
                    reports_without++;
                }
                if (head.containsKey(MakeNull.FORM_LINE) && !knownForm(head)) {
                    otherForm.add(seed);
                    addSeed(forms, head.get(MakeNull.FORM_LINE), seed);
                }
            }
        if (reports_with == 0) {
            say.add("the settings of the null tasks could not be compared: " + (reports_without == 0 ? "there is no redraw report" :
                    "their redraw reports are from before MakeNull recorded them"));
            say.add(OLD_TABLES);
            return say;
        }
        if (reports_without > 0)
            wrong.add("some redraw reports say how their task was made and some do not: " + reports_with + (reports_with == 1 ? " does, of " : " do, of ") +
                    plural(with.size(), "seed") + " " + ranges(with) + ", and " + reports_without + (reports_without == 1 ? " does not, of " : " do not, of ") +
                    plural(without.size(), "seed") + " " + ranges(without) + ". Null tasks from before MakeNull recorded its settings cannot be averaged with later ones");
        if (forms.size() > 0)
            wrong.add("this program averages tables of the form " + MakeNull.TABLE_FORM + " only, and the redraw reports have another " + MakeNull.FORM_LINE + ": " + valuesAndSeeds(forms));

        //what is wrong, and what is shared: the text, then the criteria it holds for
        LinkedHashMap<String, String> differ = new LinkedHashMap<String, String>(), shared = new LinkedHashMap<String, String>();
        for (int j = 0; j + 1 < labels.length; j += 2) {
            TreeSet<Long> tables_of = new TreeSet<Long>(seeds[j]);
            tables_of.addAll(seeds[j + 1]);
            TreeSet<Long> unnamed = new TreeSet<Long>(), no_criteria = new TreeSet<Long>();
            ArrayList<Map<String, String>> tasks = new ArrayList<Map<String, String>>();
            ArrayList<Long> task_seeds = new ArrayList<Long>();
            for (Long seed : tables_of) {
                //a seed that has no report, or one that is wrong already, is not said to lack the criterion
                boolean named = heads.get(seed) == null || without.contains(seed) || otherForm.contains(seed);
                for (int a = 0; heads.get(seed) != null && a < heads.get(seed).size(); a++) {
                    Map<String, String> head = heads.get(seed).get(a);
                    if (!knownForm(head))
                        continue;
                    if (isEmpty(head.get(MakeNull.CRITERIA_LINE))) {
                        no_criteria.add(seed);
                        named = true;
                    } else if (givenAs(head, critlabels[j]) != null) {
                        named = true;
                        tasks.add(head);
                        task_seeds.add(seed);
                    }
                }
                if (!named)
                    unnamed.add(seed);
            }
            if (unnamed.size() > 0)
                put(differ, "for " + plural(unnamed.size(), "seed") + " " + ranges(unnamed) + ", and no redraw report of " +
                        (unnamed.size() == 1 ? "that seed" : "those seeds") + " names the criterion", critlabels[j]);
            if (no_criteria.size() > 0)
                put(differ, noValue(MakeNull.CRITERIA_LINE, no_criteria), critlabels[j]);
            //the table of MSERMAXTF is named MSER, and is not the one that -crits MSER asks for
            LinkedHashMap<String, TreeSet<Long>> other_label = new LinkedHashMap<String, TreeSet<Long>>();
            for (int a = 0; asked != null && a < tasks.size(); a++)
                if (!givenAs(tasks.get(a), critlabels[j]).equals(asked.get(critlabels[j])))
                    addSeed(other_label, givenAs(tasks.get(a), critlabels[j]), task_seeds.get(a));
            if (other_label.size() > 0)
                put(differ, "were given the criterion as " + valuesAndSeeds(other_label) + ", and -crits asks for " + asked.get(critlabels[j]), critlabels[j]);
            ArrayList<String> names = new ArrayList<String>();
            for (int a = 0; a < COMPARED.length; a++)
                names.add(COMPARED[a]);
            for (int a = 0; a < ALWAYS_NEEDED.length; a++)
                names.add(MakeNull.INPUT_DIGEST + ALWAYS_NEEDED[a]);
            for (int a = 0; a < SOMETIMES_NEEDED.length; a++)
                names.add(MakeNull.INPUT_DIGEST + SOMETIMES_NEEDED[a]);
            for (Map<String, String> head : tasks)
                for (String name : head.keySet())
                    if (name.startsWith(MakeNull.INPUT_DIGEST) && !names.contains(name))
                        names.add(name);
            names.add(MakeNull.CRITERIA_LINE);
            String all = "";
            for (String name : names) {
                //value, then the seeds with it, in the order of the seeds
                LinkedHashMap<String, TreeSet<Long>> by_value = new LinkedHashMap<String, TreeSet<Long>>();
                TreeSet<Long> no_value = new TreeSet<Long>();
                int given = 0;
                for (int a = 0; a < tasks.size(); a++) {
                    String label = givenAs(tasks.get(a), critlabels[j]);
                    String value = name.equals(MakeNull.CRITERIA_LINE) ? label : tasks.get(a).get(name);
                    //a file that the criterion does not use, and that this task was not given
                    if (value == null && mayLack(name, label))
                        continue;
                    if (isEmpty(value)) {
                        no_value.add(task_seeds.get(a));
                        continue;
                    }
                    given++;
                    addSeed(by_value, value, task_seeds.get(a));
                }
                if (no_value.size() > 0)
                    put(differ, noValue(name, no_value), critlabels[j]);
                if (by_value.size() > 1)
                    put(differ, "differ in " + (name.equals(MakeNull.CRITERIA_LINE) ? "the label the criterion was given by" : name) + ": " + valuesAndSeeds(by_value), critlabels[j]);
                else if (by_value.size() == 1 && !name.equals(MakeNull.CRITERIA_LINE)) {
                    String value = by_value.keySet().iterator().next();
                    all += (all.length() == 0 ? "" : "; ") + name + " " + shown(value);
                    //counted by task: one seed can have two reports, of which one has the file
                    if (given < tasks.size())
                        all += " (given to " + given + " of " + tasks.size() + " tasks: " + plural(by_value.get(value).size(), "seed") + " " + ranges(by_value.get(value)) + ")";
                }
            }
            if (tasks.size() > 0)
                put(shared, all, critlabels[j]);
        }
        for (String text : differ.keySet())
            wrong.add((text.startsWith("for ") ? "there are tables of " : "the null tasks of ") + differ.get(text) + " " + text);
        for (String text : shared.keySet())
            say.add("the null tasks of " + shared.get(text) + " were made with the same settings: " + text);
        return say;
    }

    /**
     * The input files that a criterion needs beside those of every run (ALWAYS_NEEDED). The
     * start-up check of MakeNull refuses a criterion that is scored without them, and
     * compareSettings a redraw report that names the criterion and has no digest of them.
     *
     * @param label the criterion as -crits gave it, in upper or lower case: a label that
     *              AssignCrit knows
     * @return options of SOMETIMES_NEEDED, in the order MakeNull checks them: the TF map and the
     *         gene labels for a label with MAXTF, alone or joined, which are those that
     *         AssignCrit gives a TF part; the feature matrix for the feature criterion
     */
    final static String[] neededInputs(String label) {
        label = label.toUpperCase();
        boolean feature = label.replace("MAXTF", "").equals("FEAT");
        if (label.indexOf("MAXTF") != -1)
            return feature ? new String[]{"-inTF", "-genes", "-infeat"} : new String[]{"-inTF", "-genes"};
        return feature ? new String[]{"-infeat"} : new String[0];
    }

    /**
     * @param head the head of a redraw report
     * @return true if it names the form of the tables that this program averages
     */
    private static boolean knownForm(Map<String, String> head) {
        return ("" + MakeNull.TABLE_FORM).equals(head.get(MakeNull.FORM_LINE));
    }

    /**
     * @param value a value from a redraw report, or null
     * @return true if there is none
     */
    private static boolean isEmpty(String value) {
        return value == null || value.trim().length() == 0;
    }

    /**
     * @param name  the name of a line of a redraw report
     * @param label the criterion as the task was given it
     * @return true if the line is the digest of a file that only some criteria need, and this
     *         one does not
     */
    private static boolean mayLack(String name, String label) {
        for (int a = 0; a < SOMETIMES_NEEDED.length; a++)
            if (name.equals(MakeNull.INPUT_DIGEST + SOMETIMES_NEEDED[a]))
                return MoreArray.getArrayInd(neededInputs(label), SOMETIMES_NEEDED[a]) == -1;
        return false;
    }

    /**
     * @param by_value takes the seed under the value
     * @param value
     * @param seed
     */
    private static void addSeed(Map<String, TreeSet<Long>> by_value, String value, Long seed) {
        if (by_value.get(value) == null)
            by_value.put(value, new TreeSet<Long>());
        by_value.get(value).add(seed);
    }

    /**
     * @param by_value the seeds of each value
     * @return each value with its seeds, for a message
     */
    private static String valuesAndSeeds(Map<String, TreeSet<Long>> by_value) {
        String text = "";
        for (String value : by_value.keySet())
            text += (text.length() == 0 ? "" : " and ") + (isEmpty(value) ? "no value" : shown(value)) + " for " + plural(by_value.get(value).size(), "seed") + " " + ranges(by_value.get(value));
        return text;
    }

    /**
     * @param name  the name of a line of a redraw report
     * @param seeds the seeds of the reports that lack it
     * @return what is wrong, to stand after the null tasks of a criterion
     */
    private static String noValue(String name, TreeSet<Long> seeds) {
        return "have no value for " + name + " in the redraw " + (seeds.size() == 1 ? "report of seed " : "reports of the seeds ") + ranges(seeds);
    }

    /**
     * @param texts takes the text, with the criterion added to those it holds for
     * @param text
     * @param crit
     */
    private static void put(Map<String, String> texts, String text, String crit) {
        texts.put(text, texts.get(text) == null ? crit : texts.get(text) + ", " + crit);
    }

    /**
     * @param head the head of a redraw report
     * @param crit a criterion, in upper case as in critlabels
     * @return the label the task was given for the criterion whose tables have that name, in
     *         upper case; null when the task has no such criterion
     */
    private static String givenAs(Map<String, String> head, String crit) {
        String criteria = head.get(MakeNull.CRITERIA_LINE);
        String[] each = criteria == null ? new String[0] : criteria.toUpperCase().split(",");
        //the last one: a run that has two criteria with one table name writes the later table over the other
        for (int a = each.length - 1; a >= 0; a--) {
            int bracket = each[a].indexOf('(');
            if ((bracket == -1 ? each[a] : each[a].substring(0, bracket)).equals(crit))
                return bracket == -1 ? each[a] : each[a].substring(bracket + 1).replace(")", "");
        }
        return null;
    }

    /**
     * @param value a value from a redraw report
     * @return the value for a message: on one line, and cut when it is very long
     */
    private static String shown(String value) {
        value = value.replace('\t', ' ');
        return value.length() > SHOWN ? value.substring(0, SHOWN) + "..." : value;
    }

    /**
     * The rule of before for the name of a table: in upper case it holds the label, and,
     * for a criterion with a table over both sizes, the name itself holds "median" for a
     * median label and the word, "0.5IQR" or "halfIQR", for the other. With the prefix of the null tasks given, the
     * part of the name after the prefix and its underscore is looked at; without it the whole
     * name, as before, so that a prefix that holds a label gets the directory refused.
     *
     * @param name
     * @param j    index of the label
     * @param word the word of a scale table to look for; not used for a median label
     * @return true if the name is that of a table with this label
     */
    private boolean takes(String name, int j, String word) {
        //with the prefix of the null tasks given, the label is looked for after the prefix and its
        //underscore: a prefix may hold the words of a label itself
        if (task_prefix != null && name.startsWith(task_prefix + "_"))
            name = name.substring(task_prefix.length() + 1);
        if (name.toUpperCase(Locale.ROOT).indexOf(labelOf(j, word)) == -1)
            return false;
        if (isSpecial(j))
            return true;
        return name.indexOf(j % 2 == meanindex ? "median" : word) != -1;
    }

    /**
     * @param j index of a label
     * @return true for a criterion whose null is a vector instead of a matrix
     */
    private boolean isSpecial(int j) {
        for (int i = 0; i < special_crit.length; i++)
            if (special_crit[i] == j)
                return true;
        return false;
    }

    /**
     * MakeNull shortens the name of a report that would be longer than a file system takes
     * (MakeNull.reportName): the criteria become their number, "criteria-" and 16 hexadecimal
     * digits, and, if that is not enough, the output prefix is cut at its end, to the most
     * whole characters with which the name has at most MakeNull.MAX_FILE_NAME bytes. Such a
     * report does not start with the prefix of the null tasks. It is taken as one of theirs
     * only when MakeNull could have cut it from an output prefix that starts with the prefix
     * of the null tasks and an underscore:
     * - the whole name is what is left of the output prefix, "_abs", the digits of the abs
     * setting, "_redraws_", the criteria in the digest form, an underscore, the seed, ".txt";
     * - what is left is a start of the prefix with its underscore, and shorter than it;
     * - the name is at the limit: with the next character of the prefix it would have more
     * than MakeNull.MAX_FILE_NAME bytes.
     * A report with the criteria in the digest form and its prefix whole, left by another
     * run whose prefix is a start of this one, is therefore not taken.
     *
     * @param name  the name of a redraw report
     * @param start the prefix of the null tasks and an underscore
     * @return true if the name is a shortened one whose output prefix was cut inside start
     */
    private static boolean isCutReportName(String name, String start) {
        Matcher m = Pattern.compile("^(.*)_abs[0-9]+_redraws_[0-9]+criteria-[0-9a-f]{16}_-?[0-9]+\\.txt$", Pattern.DOTALL).matcher(name);
        if (!m.matches())
            return false;
        String left = m.group(1);
        if (left.length() == 0 || left.length() >= start.length() || !start.startsWith(left))
            return false;
        try {
            //the character MakeNull would have kept next, had it fitted
            String next = new String(Character.toChars(start.codePointAt(left.length())));
            return name.getBytes("UTF-8").length + next.getBytes("UTF-8").length > MakeNull.MAX_FILE_NAME;
        } catch (java.io.UnsupportedEncodingException e) {
            return false;
        }
    }

    /**
     * @param name   a file name
     * @param before what stands before the underscore and the seed
     * @param ending the ending of the name
     * @return the seed at the end of the name, or null when the name does not end in
     *         before, an underscore, a whole number and the ending
     */
    private static Long seedAfter(String name, String before, String ending) {
        Matcher m = Pattern.compile(Pattern.quote(before) + "_(-?[0-9]+)" + Pattern.quote(ending) + "$").matcher(name);
        if (!m.find())
            return null;
        try {
            return Long.valueOf(m.group(1));
        } catch (NumberFormatException e) {
            return null;
        }
    }

    /**
     * Reads a table the way the sums always read it. A table over both sizes: every cell as
     * a number, the cell that is no number as NaN. A vector: the first row without its first
     * cell, the sizes, and the second row without its last cell, the values. A vector has
     * exactly two rows; a file under the label of a vector criterion with another number of
     * rows is not read as one. Before a file is read its lines are looked at (checkLines),
     * because the reader makes every row as wide as the first without a word.
     *
     * @param file
     * @param special true for a vector
     * @param why     takes, in its first place, what is wrong with a file that is no table
     * @return the table, or null when the file is no table
     */
    private static double[][] readTable(File file, boolean special, String[] why) throws IOException {
        if (!file.isFile()) {
            why[0] = "is not a regular file";
            return null;
        }
        if (!file.canRead()) {
            why[0] = "may not be read";
            return null;
        }
        if (file.length() == 0) {
            why[0] = "is an empty file";
            return null;
        }
        ArrayList<String> lines = new ArrayList<String>();
        BufferedReader in = new BufferedReader(new FileReader(file));
        try {
            for (String s = in.readLine(); s != null; s = in.readLine())
                lines.add(s);
        } finally {
            in.close();
        }
        why[0] = checkLines(lines, special);
        if (why[0] == null && !endsWithLineEnd(file))
            why[0] = "does not end with the end of a line, as every table of MakeNull does: its last number may be cut";
        if (why[0] != null)
            return null;
        String[][] g = TabFile.readtoArray(file.getPath());
        if (g == null || g.length == 0) {
            why[0] = "holds no row";
            return null;
        }
        //the reader prints an error of the disk and returns what it has
        if (g.length != lines.size()) {
            why[0] = "could not be read whole: " + g.length + " of its " + lines.size() + " rows were read";
            return null;
        }
        if (!special)
            return MoreArray.convfromString(g);
        //Two rows, no more: a table over both sizes under the label of a vector criterion, as the
        //chunked path of MakeNull wrote one before issue 76, would be read as a vector of its second row.
        if (g.length != 2) {
            why[0] = "has " + g.length + (g.length == 1 ? " row" : " rows") + " where a table under the label of a vector criterion has two, a row of sizes and a row of values";
            return null;
        }
        String[] ind = g[0];
        ind = MoreArray.removeEntry(ind, 1);
        String[] data = g[1];
        data = MoreArray.removeEntry(data, data.length);
        String[][] newdata = {ind, data};
        return MoreArray.convfromString(newdata);
    }

    /**
     * Looks at the lines of a table before it is read. DelimFile.read takes the number of cells
     * from the first line. Of a longer line it drops the rest and a shorter one it fills up,
     * both without a word, and it passes by the lines at the start of a file that begin with
     * its comment character. MakeNull writes, on both of its paths:
     * - a table over both sizes: the row of the experiment sizes after an empty cell, then for
     * each gene size a row with that size first. Every row has the same number of cells;
     * - a vector: the row of the gene sizes after an empty cell, then the values, with no size
     * before them. The row of values is one cell shorter.
     * The first cell must be empty: a row of sizes that lost it, in a file whose numbers of
     * cells fit all the same, would put every size over the wrong value.
     *
     * @param lines
     * @param special true for a vector. One with another number of rows than two is left to
     *                readTable, which says so
     * @return null, or what is wrong
     */
    private static String checkLines(ArrayList<String> lines, boolean special) {
        for (int i = 0; i < lines.size(); i++)
            if (lines.get(i).length() == 0)
                return "has an empty line, row " + (i + 1) + " of " + lines.size();
        if (lines.size() == 0 || (special && lines.size() != 2))
            return null;
        int first = countCells(lines.get(0));
        for (int i = 1; i < lines.size(); i++) {
            int cells = countCells(lines.get(i));
            if (cells != (special ? first - 1 : first))
                return "has " + cells + (cells == 1 ? " cell" : " cells") + " in row " + (i + 1) + " and " + first + " in row 1, where " +
                        (special ? "the row of values of a vector has one cell less than its row of sizes" : "every row of a table over both sizes has the same number");
        }
        if (!lines.get(0).startsWith("\t"))
            return "does not begin with an empty cell, as the row of sizes does in every table of MakeNull";
        return null;
    }

    /**
     * @param line
     * @return its number of cells, empty ones at its end included
     */
    private static int countCells(String line) {
        int cells = 1;
        for (int i = 0; i < line.length(); i++)
            if (line.charAt(i) == '\t')
                cells++;
        return cells;
    }

    /**
     * @param file a file that is not empty
     * @return true if its last character ends a line
     */
    private static boolean endsWithLineEnd(File file) throws IOException {
        RandomAccessFile in = new RandomAccessFile(file, "r");
        try {
            in.seek(in.length() - 1);
            int last = in.read();
            return last == '\n' || last == '\r';
        } finally {
            in.close();
        }
    }

    /**
     * @param t       a table as read
     * @param special true for a vector
     * @return null, or what is wrong with it: a table over both sizes has a row and a column
     *         of sizes and at least one cell; every cell that is used is a finite number.
     *         The first cell of a table over both sizes is empty and is not looked at.
     */
    private static String checkTable(double[][] t, boolean special) {
        if (t == null || t.length < 2 || t[0] == null || t[0].length < (special ? 1 : 2))
            return "does not hold a table";
        for (int a = 0; a < t.length; a++) {
            if (t[a] == null || t[a].length != t[0].length)
                return "does not hold a table: its rows differ in length";
            for (int b = 0; b < t[a].length; b++) {
                if (!special && a == 0 && b == 0)
                    continue;
                if (Double.isNaN(t[a][b]) || Double.isInfinite(t[a][b]))
                    return "holds a cell that is not a finite number, in row " + (a + 1) + ", column " + (b + 1) + " of what is read";
            }
        }
        return null;
    }

    /**
     * @param a
     * @param b
     * @param special true for a vector
     * @return true if the two tables have the same numbers of rows and columns and the same
     *         sizes in their first row and, for a table over both sizes, their first column
     */
    private static boolean sameSizes(double[][] a, double[][] b, boolean special) {
        if (a.length != b.length || a[0].length != b[0].length)
            return false;
        for (int i = special ? 0 : 1; i < a[0].length; i++)
            if (a[0][i] != b[0][i])
                return false;
        for (int i = 1; !special && i < a.length; i++)
            if (a[i][0] != b[i][0])
                return false;
        return true;
    }

    /**
     * @param n
     * @param word
     * @return the word, or "the" and its plural: "task 3" and "the tasks 3, 5-7"
     */
    private static String plural(int n, String word) {
        return n == 1 ? word : "the " + word + "s";
    }

    /**
     * @param numbers
     * @return the numbers in ascending order, runs written as first-last: 2, 5-7
     */
    private static String ranges(TreeSet<Long> numbers) {
        String s = "";
        Long from = null, last = null;
        for (Long n : numbers) {
            if (last != null && n == last + 1) {
                last = n;
                continue;
            }
            if (from != null)
                s += (s.length() == 0 ? "" : ", ") + (from.equals(last) ? "" + from : from + "-" + last);
            from = n;
            last = n;
        }
        if (from != null)
            s += (s.length() == 0 ? "" : ", ") + (from.equals(last) ? "" + from : from + "-" + last);
        return s.length() == 0 ? "none" : s;
    }

    /**
     * Adds the tables of one label, in the order given, which is the order of the directory
     * listing. The tables were read and checked in doDir.
     *
     * @param names      the names of the tables of this label
     * @param countfiles
     * @param j
     */
    private int[] doOneCrit(ArrayList<String> names, int[] countfiles, int j) {
        System.out.println("doOneCrit_start " + j + "\t" + labelOf(j, words[j]) + "\t" + names.size());
        boolean special = isSpecial(j);
        for (int i = 0; i < names.size(); i++) {
            double[][] t = tables.get(names.get(i));
            if (debug)
                System.out.println("doOneCrit file recognized " + names.get(i) + "\t" + labelOf(j, words[j]) + "\t" +
                        (j % 2) + "\t" + meanindex + "\t" + sdindex + "\t" + (special ? "special crit" : "regular crit"));
            if (j % 2 == meanindex) {
                if (!special)
                    rawmean = rawmean == null ? t : Matrix.add(rawmean, t);
                else
                    rawmeanspecial = rawmeanspecial == null ? t : Matrix.add(rawmeanspecial, t);
                countfiles[0]++;
            } else if (j % 2 == sdindex) {
                if (!special)
                    rawsd = rawsd == null ? t : Matrix.add(rawsd, t);
                else
                    rawsdspecial = rawsdspecial == null ? t : Matrix.add(rawsdspecial, t);
                countfiles[1]++;
            }
        }

        return countfiles;
    }


    /**
     * @param dir
     * @param list
     * @param countfiles
     */
    /* private int[] doPPI(File dir, String[] list, int[] countfiles) {
        double[] ppilabels = null;
        for (int i = 0; i < list.length; i++) {
            int index = list[i].indexOf(labels[0]);
            System.out.println(i + "\t" + index + "\t" + list[i]);
            if (index != -1) {
                double[][] rawppitmp = MoreArray.convfromString(TabFile.readtoArray(dir + "/" + list[i]));
                if (rawppi == null) {
                    rawppi = rawppitmp[1];
                    ppilabels = rawppitmp[0];
                } else
                    rawppi = Matrix.add(rawppi, rawppitmp[1]);
                countfiles[0]++;
            }
        }
        rawppi = stat.norm(rawppi, (double) countfiles[0]);
        TextFile.write(MoreArray.toString(ppilabels, "\t") + "\n" + MoreArray.toString(rawppi, "\t"),
                outf + "_ppi_mean_raw.txt");

        finalppi = new double[rawppi.length * step - 4];
        expandPPI(rawppi);
        outputPPI(finalppi);
        return countfiles;
    }*/


    /**
     * Runs the tool. Arguments that cannot be read, an incomplete set of tables and a table
     * that cannot be used end the process in the constructor with one failure line and
     * status 2, and an average that cannot be written with status 3. Anything else that escapes is not expected: one failure line and status 1.
     *
     * @param args
     */

    public static void main(String[] args) {
        try {
            InterPolateNulls rm = new InterPolateNulls(args);
        } catch (Throwable e) {
            //the line first, and each step by itself: a trace that cannot be printed costs neither the line nor the status
            try {
                System.err.println(new MinerFailure(MinerFailure.EXIT_RUN_FAILED, CHECK, MinerFailure.describe(e), null, null, null, e).line());
                System.err.flush();
            } catch (Throwable e2) {
                //the status still follows
            }
            try {
                e.printStackTrace(System.out);
                System.out.flush();
            } catch (Throwable e2) {
                //the status still follows
            }
            System.exit(MinerFailure.EXIT_RUN_FAILED);
        }
    }

}
