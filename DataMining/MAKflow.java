package DataMining;

import DataMining.util.ApplyCut;
import DataMining.util.ListfromDir;
import DataMining.util.MakeNRList;
import mathy.SimpleMatrix;
import util.MapArgOptions;
import util.MoreArray;
import util.StringUtil;
import util.TextFile;

import java.io.*;
import java.nio.file.Files;
import java.nio.file.StandardCopyOption;
import java.text.DateFormat;
import java.text.SimpleDateFormat;
import java.util.*;
import java.util.regex.Pattern;


/**
 * MAK workflow
 * <p/>
 * Assumes:
 * - java
 * - R
 * - R packages and JRI (through rJava)
 * <p/>
 * Developers: Marcin Joachimiak, Rauf Salamzade, Kevin Meng
 */

public class MAKflow {
    String[] valid_args = {
            "-data", "-parameters", "-partition", "-account", "-qos", "-stdout"
    };

    HashMap options;
    static String[] arg_desc = {
            "<-data real valued dataset>" +
                    "<-parameter template parameter file>" +
                    "<-partition cluster partition>" +
                    "<-account cluster account>" +
                    "<-qos template parameter file>" +
                    "<-stdout flag for stdout for individual tasks>"
    };

    static String arg_desc_str = StringUtil.replace(Arrays.toString(arg_desc), "><", ">\n<");

    static String[] labels = {
            "Compute general statistics about data matrix", //1
            "Make MakeNull task file", //2
            "Execute task file", //3
            "Summarizes samples (InterpolateNulls)", //4
            "Smooths null distributions. (smooth function in Miner.R)", //5
            "Create Starting Points (allPossibleInitial function in Miner.R)", //6
            "Create Parameter Files (CreateParamSet)", //7
            "Create RunMiner task file", //8
            "Execute task file", //9
            "Check that all tasks complete successfully. (ParamforErrMiss)", //10
            "Rerun tFasks which did not produce results successfully. (RunMiner)", //11
            "Collects trajectory endpoints. (ListfromDir)", //12
            "Filter endpoints by mean and percent of starting point. (ApplyCut)", //13
            "Bicluster list merge and reconstruction. (ListMergeMembers)", //14
            "Creates parameter files for refinement (CreateParamSet)", //15
            "Create RunMiner task file", //16
            "Execute task file", //17
            "Collects trajectory endpoints. (ListfromDir)", //18
            "Filter endpoints by mean and percent of starting point. (ApplyCut)", //19
            "Bicluster list merge and reconstruction. (ListMergeMembers)" //20
    };

    String uniqueID;

    SimpleMatrix sm;
    Parameters prm;

    boolean firstLoop = true;
    int startiter;
    int iter = 1;
    boolean refine = false;

    String R_path;
    String prm_path;
    String prm_in_path;

    double startlevel = 1;
    double stoplevel = 1;

    String geneids_file;
    String expids_file;
    String Rdata_file;

    String basepath;
    String basename;
    String filename;

    String localpath = null;

    String qos = "";

    String clusterWorkspace = null;

    String criterion = null;
    int criterion_index = 160;
    int num_criterion = 3;

    int precriterion_index = -1;
    int num_precriterion = -1;
    String precriterion = null;

    String nullprefix;
    String tab_file;

    //for nulls
    int Imin = MINER_STATIC.DEFAULT_MIN_BLOCK_SIZE;
    int Imax = 200;
    int Jmin = MINER_STATIC.DEFAULT_MIN_BLOCK_SIZE;
    //true when the parameter file names imin or jmin
    boolean Imin_named = false, Jmin_named = false;
    int Jmax = 100;
    int nsamp = 50;
    int maxnulljobs = 100;
    String absvect = "0,0,0";
    double mem_per_cpu = 2;
    double null_mem_per_cpu = 4;

    //for starting points
    int Imax_start = 100;
    int Imin_start = 10;
    int Jmax_start = 50;
    int Jmin_start = 10;
    int useAbs = 0;
    String start_method = "HCL";
    double rlestep = 0.2;
    double rlemin = 2;
    String startoutfile = "";
    String startfileprefix = "";
    int num_start_points = 0;
    String hclmetric = "correlation";
    String hcllink = "complete";

    int size_precrit_gene = -1;
    int size_precrit_exp = -1;
    double precrit_gene_perc = Double.NaN;
    double precrit_exp_perc = Double.NaN;

    String default_walltime = "4:00:00";
    String max_walltime = "72:00:00";

    String refinement_starting_points = "";
    String refinement_prefix = "";
    int num_str_pt_refine = 0;

    boolean exclude = false;

    double cutpercent = 66.0;

    //a comment in the script of level 5, which R repeats in its log
    static final String PSEUDO_NOTE = "#The setting pseudo of the parameter file has no effect any more: no constant is added to the averaged tables\n";

    //pseudo is in the parameter file; it has no effect any more (issue 221)
    boolean pseudoSet = false;
    boolean useLog = true;


    long period = 60000; // 60000 = 1 min.

    String iterationSuffix = "";

    String[] levelTimes = new String[50];
    String[] levelNames = new String[50];
    int levelIndex = 0;

    /*The components that have a null table of their own, by the names levels 3 to 5 give the tables.*/
    private final static String[] CALIBRATED = {"MSE", "MSEC", "MSER", "MADR", "FEM", "FEMC", "FEMR", "LARS", "LARSCE", "LARSRE",
            "KENDALL", "KENDALLC", "KENDALLR", "COR", "CORC", "CORR", "EUC", "EUCC", "EUCR", "SPEARMAN",
            "SPEARMANC", "SPEARMANR", "BINARY", "BINARYC", "BINARYR", "MEAN", "MEDCMEAN", "MEDRMEAN"};
    private final static List<String> MEANS = Arrays.asList("MEAN", "MEDCMEAN", "MEDRMEAN");

    String TF_file = null;
    String feat_file = null;
    String inter_file = null;

    String R_TF_data = null;
    String R_feat_data = null;
    String R_inter_data = null;

    String runmode = "BS";

    final double min_complete_percent = 0.3;

    int max_jobs = 500;
    private String exclude_path;

    String partition = null;
    String account = null;

    String[] precrit_list;
    String[] crit_list;

    boolean noNull = false;

    String frxnsign_param = "F";

    boolean stdout = true;


    /**
     * @param args
     */
    public MAKflow(String[] args) {

        init(args);
        runFlow(startlevel, stoplevel);
    }

    /**
     * @param startLevel
     * @param stopLevel
     */
    private void runFlow(double startLevel, double stopLevel) {

        double setLevel = startLevel;

        /*level1 create Rdata file */
        if (setLevel <= 1 && (stopLevel >= 1 || stopLevel == 0)) {
            long start = System.currentTimeMillis();
            System.out.println("LEVEL 1");

            String scriptbox = "level1.0/";
            String output = "level1.1/";
            String testoutput = "level1.outref/";
            createFile(scriptbox);
            File dir = createFile(output);

            System.out.println("Criterion");
            System.out.println(criterion);

            //Check to ensure that the first row of the dataset is interpretted the same in Java and in R.
            FileInputStream fstream = null;
            try {
                fstream = new FileInputStream(filename);
            } catch (FileNotFoundException e) {
                e.printStackTrace();
            }
            BufferedReader br = new BufferedReader(new InputStreamReader(fstream));
            try {
                PrintWriter writer = new PrintWriter(output + "firstRow_Java.txt", "UTF-8");
                String line;
                int line_count = 0;
                while ((line = br.readLine()) != null) {
                    if (line_count < 2) {
                        writer.println(line);
                    }
                    line_count++;
                }
                writer.close();
            } catch (IOException e) {
                e.printStackTrace();
            }

            String Rprep = "expr_data <- as.matrix(read.table(\"" + filename + "\",sep=\"\\t\",header=T,row.names=1))\n";

            if (TF_file != null) {
                Rprep += "tf_data <- as.matrix(read.table(\"" + TF_file + "\", sep=\"\\t\",header=T,row.names=1))\n";
                Rprep += "save(tf_data, file=\"" + R_TF_data + "\")\n";
            }
            if (feat_file != null) {
                Rprep += "feat_data <- as.matrix(read.table(\"" + feat_file + "\", sep=\"\\t\",header=T,row.names=1))\n";
                Rprep += "save(feat_data, file=\"" + R_feat_data + "\")\n";
            }
            if (inter_file != null) {
                Rprep += "interact_data <- as.matrix(read.table(\"" + inter_file + "\", sep=\"\\t\",header=T,row.names=1))\n";
                Rprep += "save(interact_data, file=\"" + R_inter_data + "\")\n";
            }

            Rprep += "colvar <- apply(expr_data,2,var)\n";
            Rprep += "rowvar <- apply(expr_data,1,var)\n";
            Rprep += "rowvar_zero <- which(rowvar == 0)\n";
            Rprep += "colvar_zero <- which(colvar == 0)\n";
            Rprep += "expr_data_orig <- expr_data\n";
            Rprep += "if(length(rowvar_zero) > 0) expr_data <- expr_data_orig[-rowvar_zero,]\n";
            Rprep += "if(length(colvar_zero) > 0) expr_data <- expr_data_orig[,-colvar_zero]\n";

            Rprep += "write.table(expr_data, sep=\"\\t\", file =\"" + filename + "\", col.names=NA)\n";

            // Check to ensure that the first row of the dataset is interpretted the same in Java and in R.
            Rprep += "write.table(expr_data[1,], sep=\"\\t\", file =\"" + output + "firstRow_R.txt\")\n";
            Rprep += "source(\"" + R_path + "\")\n";
            Rprep += "mode <- Mode(as.matrix(expr_data))\n";
            Rprep += "write.table(mode, sep=\"\\t\", file=\"" + output + "mode.txt\")\n";
            Rprep += "write.table(rowMeans(expr_data), sep=\"\\t\", file=\"" + output + "rowMeans.txt\")\n";
            Rprep += "write.table(colMeans(expr_data), sep=\"\\t\", file=\"" + output + "colMeans.txt\")\n";
            Rprep += "write.table(apply(expr_data,1,var), sep=\"\\t\", file=\"" + output + "rowVars.txt\")\n";
            Rprep += "write.table(apply(expr_data,2,var), sep=\"\\t\", file=\"" + output + "colVars.txt\")\n";
            Rprep += "cmean <- colMeans(expr_data)\n";
            Rprep += "colvar <- apply(expr_data,2,var)\n";
            Rprep += "rmean <- rowMeans(expr_data)\n";
            Rprep += "rowvar <- apply(expr_data,1,var)\n";

            Rprep += "write.table(rownames(expr_data), col.names = F, \"" + output + geneids_file + "\",sep=\"\\t\")\n";
            Rprep += "write.table(colnames(expr_data),col.names = F,\"" + output + expids_file + "\",sep=\"\\t\")\n";

            if (feat_file != null && TF_file != null && inter_file != null) {
                Rprep += "save(expr_data, interact_data, feat_data, tf_data, file=\"" + output + Rdata_file + "\")\n";
            } else if (feat_file != null && inter_file != null) {
                Rprep += "save(expr_data, feat_data, interact_data, file=\"" + output + Rdata_file + "\")\n";
            } else if (feat_file != null && TF_file != null) {
                Rprep += "save(expr_data, feat_data, tf_data, file=\"" + output + Rdata_file + "\")\n";
            } else if (TF_file != null && inter_file != null) {
                Rprep += "save(expr_data, interact_data, tf_data, file=\"" + output + Rdata_file + "\")\n";
            } else if (inter_file != null) {
                Rprep += "save(expr_data, interact_data, file=\"" + output + Rdata_file + "\")\n";
            } else if (TF_file != null) {
                Rprep += "save(expr_data, tf_data, file=\"" + output + Rdata_file + "\")\n";
            } else if (feat_file != null) {
                Rprep += "save(expr_data, feat_data, file=\"" + output + Rdata_file + "\")\n";
            } else {
                Rprep += "save(expr_data, file=\"" + output + Rdata_file + "\")\n";
            }

            String Rprep_script_file = scriptbox + basename + "_prep.R";
            System.out.println("WRITING " + Rprep_script_file);
            TextFile.write(Rprep, Rprep_script_file);

            String shell = null;
            shell = "R --vanilla < " + Rprep_script_file;
            if (stdout)
                shell += " &> " + output + "out.txt";

            runCmd(shell, scriptbox, "shell.sh");
            System.out.println("RUNNING R --vanilla < " + Rprep_script_file);

            String copydata = "cp " + filename + " level1.1/";
            String copyexprdata = "copy_data.sh";
            runCmd(copydata, scriptbox, copyexprdata);

            String copydata_back = "cp level1.1/" + basename + "_geneids.txt level1.1/" + basename + "_expids.txt " + localpath;
            String copydata_back_shell = "copy_data_genes_exps.sh";
            runCmd(copydata_back, scriptbox, copydata_back_shell);

            String test_file = localpath + "test_file.txt";
            TextFile.write("test", test_file);

            String getJavaVersion = "java -version &> level1.1/local_java_version.txt";
            String getJavaVersionShell = "getLocalJavaVersion.sh";
            runCmd(getJavaVersion, scriptbox, getJavaVersionShell);

            File testdirf = new File(testoutput);
            System.out.println("\"" + output + "\": " + dir.length() + ", " +
                    "\"" + testoutput + "\": " + testdirf.length());

            setLevel += 1;

            long end = System.currentTimeMillis();
            System.out.println("LEVEL 1 COMPLETED: " + (end - start) / 1000.0 + " s");
            System.out.println("" + useAbs);
            String timestamp = getTimeStamp();
            levelTimes[levelIndex] = timestamp;
            levelNames[levelIndex] = "level1";
            levelIndex++;
        }

        /*level2 MakeNull - make task file */
        if (setLevel == 2 && (stopLevel >= 2 || stopLevel == 0)) {
            System.out.println("LEVEL 2");
            long start = System.currentTimeMillis();

            String input = localpath + "level1.1/";
            String scriptbox = "level2.0/";
            String output = "level2.1/";
            String output_subdir1 = output + "files_of_interest/";
            String output_subdir3 = output + "out_files/";
            String testoutput = "level2.outref";
            createFile(scriptbox);
            File dir = createFile(output);
            createFile(output_subdir1);
            createFile(output_subdir3);


            if (criterion.indexOf("Binary") != -1) {
                frxnsign_param = "F";
            }

            if (!doesFileExist(input + basename + ".Rdata") || !doesFileExist(input + basename + "_geneids.txt")) {
                System.out.println("ERROR: The path provided for the R data file or gene header file is invalid. Please check that level 1 finished succesfully and files with the suffix *_geneids.txt and *.Rdata\nExiting now ...");
                System.out.println(input + basename + ".Rdata");
                System.out.println(input + basename + "_geneids.txt");
                System.exit(1);
            }

            String makenull_pbs = "";
            String makenull_pbs_file = basename + "_make_nulls.tasks";
            if (!noNull) {
                for (int it = 1; it <= maxnulljobs; it++) {
                    makenull_pbs += "hostname >  " + localpath + output_subdir3 + it + "_host.$HT_TASK_ID.host; " +
                            "java -Xmx" + (int) (null_mem_per_cpu * 1000.0) + "M DataMining.MakeNull  " +
                            "-source " + R_path + " " +
                            "-intxt " + localpath + filename + " " +
                            "-inR " + input + basename + ".Rdata " +
                            "-out " + localpath + output_subdir1 + nullprefix + "_" + it + " " +
                            "-gmin " + Imin + " " +
                            "-gmax " + Imax + " " +
                            "-emin " + Jmin + " " +
                            "-emax " + Jmax + " " +
                            "-nsamp " + nsamp + " " +
                            "-genes " + input + basename + "_geneids.txt " +
                            "-seed " + it + " " +
                            "-crits " + criterion + " ";
                    if (TF_file != null) {
                        makenull_pbs += "-inTF " + TF_file + " ";
                    }
                    if (feat_file != null) {
                        makenull_pbs += "-infeat " + feat_file + " ";
                    }
                    makenull_pbs += "-frxnsign " + frxnsign_param + " " + "-abs " + absvect +
                            " -debug n";

                    if (stdout)
                        makenull_pbs += " &> " + localpath + output_subdir3 + it + "_host.$HT_TASK_ID.out\n";
                    else
                        makenull_pbs += "\n";
                }

                System.out.println("WRITING " + makenull_pbs_file);
                TextFile.write(makenull_pbs, scriptbox + makenull_pbs_file);

                File testdirf = new File(testoutput);
                System.out.println("\"" + output + "\": " + dir.length() + ", " +
                        "\"" + testoutput + "\": " + testdirf.length());
            }

            setLevel += 1;
            long end = System.currentTimeMillis();
            System.out.println("LEVEL 2 COMPLETED: " + (end - start) / 1000.0 + " s");
            String timestamp = getTimeStamp();
            levelTimes[levelIndex] = timestamp;
            levelNames[levelIndex] = "level2";
            levelIndex++;
        }

        /* level3 MakeNull - run task file */
        if (setLevel == 3 && (stopLevel >= 3 || stopLevel == 0)) {
            long start = System.currentTimeMillis();
            System.out.println("LEVEL 3");
            String input = "level2.0/";
            String scriptbox = "level3.0/";
            createFile(scriptbox);

            if (!noNull) {
                if (!doesFileExist(localpath + input + basename + "_make_nulls.tasks")) {
                    System.out.println("ERROR: The path provided to the null task file " + localpath + input + basename + "_make_nulls.tasks does not exist\nExiting now...");
                    System.exit(1);
                }
                checkTaskSizes(nullprefix, localpath + input + basename + "_make_nulls.tasks");

                try {
                    run_ht_helper(localpath + input + basename + "_make_nulls.tasks", scriptbox, max_walltime, null,
                            Math.min(maxnulljobs, max_jobs), null_mem_per_cpu, false, (int) setLevel);
                } catch (IOException e) {
                    e.printStackTrace();
                }

            }

            long end = System.currentTimeMillis();
            System.out.println("LEVEL 3 COMPLETED: " + (end - start) / 1000.0 + " s");
            setLevel += 1;
            String timestamp = getTimeStamp();
            levelTimes[levelIndex] = timestamp;
            levelNames[levelIndex] = "level3";
            levelIndex++;
        }

        /* level4 InterpolateNulls*/
        if (setLevel == 4 && (stopLevel >= 4 || stopLevel == 0)) {
            System.out.println("LEVEL 4");
            long start = System.currentTimeMillis();

            String input = "level2.1/files_of_interest/";
            String scriptbox = "level4.0/";
            String output = "level4.1/";
            createFile(scriptbox);
            File dir = createFile(output);

            if (!noNull) {
                checkSizes(nullprefix, false, localpath + input);
                setAside(localpath + output, false);

                if (isDirectoryEmpty(localpath + input)) {
                    System.out.println("ERROR: The directory where null output files should be located: " + localpath + input + " is empty. Please check whether the MakeNull task file was successfully run.\nExiting now...");
                    System.exit(1);
                }

                checkOneKind(nullprefix, localpath + input);

                //the prefix, the number and the criteria of the null tasks of level 2: InterPolateNulls takes only
                //the tables of these tasks and criteria, and writes nothing unless every task left its tables and
                //a report with outcome ok. The null tasks may have been made with more criteria than this run has.
                String interpolate = "java DataMining.InterPolateNulls " + input + " " + output + nullprefix +
                        " -prefix " + nullprefix + " -tasks " + maxnulljobs + " -crits " + criterion;
                if (stdout)
                    interpolate += " &> " + output + "InterPolateNulls.out";

                String interpolate_shell = "runInterpolate.sh";

                //The shell opens the log before it starts java. If it cannot, it ends with status 1, which
                //would look like null tables that were refused, so the log is opened here first.
                String unopened = stdout ? cannotAppend(output + "InterPolateNulls.out") : null;
                if (unopened != null) {
                    System.out.println("ERROR: InterPolateNulls was not started and the averaged tables could not be written to " + localpath + output +
                            ". Its log " + localpath + output + "InterPolateNulls.out cannot be opened for writing: " + unopened +
                            ". Please check that this directory and the log can be written and that the disk is not full.\nExiting now...");
                    System.exit(1);
                }

                int interpolate_status = runCmdStatus(interpolate, scriptbox, interpolate_shell);
                if (interpolate_status != 0) {
                    //status 3: the null tables are good and their averages could not be written
                    boolean unwritten = interpolate_status == MinerFailure.EXIT_OUTPUT_FAILED;
                    System.out.println("ERROR: InterPolateNulls ended with status " + interpolate_status + (unwritten ?
                            " and the averaged tables could not be written to " + localpath + output + "." :
                            " and the null tables in " + localpath + input + " were not interpolated.") +
                            " Its output, with the line that says why, is in " +
                            localpath + (stdout ? output + "InterPolateNulls.out" : scriptbox + interpolate_shell + ".out") +
                            (stdout ? "; what the shell itself printed is in " + localpath + scriptbox + interpolate_shell + ".out" : "") +
                            (unwritten ? ". Please check that this directory can be written and that the disk is not full." :
                                    ". Please check whether every task of the MakeNull task file was successfully run.") + "\nExiting now...");
                    System.exit(1);
                }
            }
            setLevel += 1;
            long end = System.currentTimeMillis();
            System.out.println("LEVEL 4 COMPLETED: " + (end - start) / 1000.0 + " s");
            String timestamp = getTimeStamp();
            levelTimes[levelIndex] = timestamp;
            levelNames[levelIndex] = "level4";
            levelIndex++;
        }

        /* level5 smoooooth nulls */
        if (setLevel == 5 && (stopLevel >= 5 || stopLevel == 0)) {
            System.out.println("LEVEL 5");
            long start = System.currentTimeMillis();

            String input = "level4.1/";
            String scriptbox = "level5.0/";
            String output = "level5.1/";
            String testoutput = "level5.outref";
            createFile(scriptbox);
            File dir = createFile(output);

            if (!noNull) {
                //before anything is moved: these tables and the smoothed ones stay where they are for a run with their sizes
                checkSizes(nullprefix, false, localpath + input);
                //first, so that no other stop of this level leaves the smoothed tables of an earlier run for level 7
                setAside(localpath + output, true);

                if (isDirectoryEmpty(localpath + input)) {
                    System.out.println("ERROR: The directory where the raw null files should be located: " + localpath + input + " is empty. Please check whether the MakeNull task file was successfully run and whether InterpolateNulls was successful.\nExiting now...");
                    System.exit(1);
                }
                String not_averaged = checkAveraged(localpath + input);
                if (not_averaged != null) {
                    System.out.println("ERROR: Level 5 smooths the averaged tables of this run and no others, and " + localpath + input + " " + not_averaged +
                            ". Nothing was smoothed. Please run level 4 with the parameters of this run.\nExiting now...");
                    System.exit(1);
                }
                //what a smoothing that was cut off has left would be moved to level5.1 with the tables of this run
                setAside(localpath + input, true);

                String Rsmooth_script = "library(\"fields\")\n";
                System.out.println(R_path);
                Rsmooth_script += "set.seed(" + MINER_STATIC.RANDOM_SEEDS[0] + ")\n";
                Rsmooth_script += "source(\"" + R_path + "\")\n";
                Rsmooth_script += "setwd(\"" + localpath + input + "\")\n";
                Rsmooth_script += "sessionInfo()\n";
                if (pseudoSet)
                    Rsmooth_script += PSEUDO_NOTE;
                if (TF_file != null || feat_file != null || inter_file != null) {
                    Rsmooth_script += "tpsSmooth1D(\"" + nullprefix + "\"," + Imin + "," + Imax + ")\n";
                }
                Rsmooth_script += "tpsSmooth(\"" + nullprefix + "\"," + Jmin + "," + Jmax + "," + Imin + "," + Imax +
                        ", useLog=" + (useLog ? "T" : "F") + ")";
                String Rsmooth_script_file = basename + "_smooth.R";

                //as in level 4: a log that the shell cannot open would look like a smoothing that failed
                String smooth_log = localpath + output + Rsmooth_script_file + ".out";
                String unopened = stdout ? cannotAppend(smooth_log) : null;
                if (unopened != null) {
                    System.out.println("ERROR: The smoothing was not started and the smoothed tables could not be written to " + localpath + output +
                            ". Its log " + smooth_log + " cannot be opened for writing: " + unopened +
                            ". Please check that this directory and the log can be written and that the disk is not full.\nExiting now...");
                    System.exit(1);
                }

                TextFile.write(Rsmooth_script, scriptbox + Rsmooth_script_file);

                String Rsmooth_cmd = "#!/bin/bash\n" +
                        "R --vanilla <" + localpath + "level5.0/" + Rsmooth_script_file;
                if (stdout)
                    Rsmooth_cmd += " &> " + smooth_log;

                String Rsmooth_shell = "Rsmooth_shell.sh";

                System.out.println("RUNNING " + Rsmooth_script_file);
                System.out.println("bash " + localpath + scriptbox + Rsmooth_shell);

                String shell_log = localpath + scriptbox + Rsmooth_shell + ".out";
                String where = " The output of R is in " + (stdout ? smooth_log + "; what the shell itself printed is in " + shell_log : shell_log) + ".";
                int smooth_status = runCmdStatus(Rsmooth_cmd, scriptbox, Rsmooth_shell);
                if (smooth_status != 0) {
                    System.out.println("ERROR: The smoothing of the averaged tables in " + localpath + input + " ended with status " + smooth_status +
                            " and no smoothed table was moved to " + localpath + output + "." + where +
                            " Its last lines name the tables that could not be smoothed, or say why R stopped.\nExiting now...");
                    System.exit(1);
                }
                String not_smoothed = checkSmoothed(localpath + input);
                if (not_smoothed != null) {
                    System.out.println("ERROR: The smoothing ended with status 0, but " + localpath + input + " " + not_smoothed +
                            ". No smoothed table was moved to " + localpath + output + "." + where + "\nExiting now...");
                    System.exit(1);
                }

                String mv_script = "mv " + localpath + "level4.1/*full.txt " + localpath + "level5.1/";
                String mv_shell = "mv.sh";

                int mv_status = runCmdStatus(mv_script, scriptbox, mv_shell);
                if (mv_status != 0) {
                    System.out.println("ERROR: The smoothed tables could not all be moved from " + localpath + input + " to " + localpath + output +
                            ": mv ended with status " + mv_status + ". What it printed is in " + localpath + scriptbox + mv_shell +
                            ".out. Please check that both directories can be written and that the disk is not full, and run level 5 again.\nExiting now...");
                    System.exit(1);
                }

                File testdirf = new File(testoutput);
                System.out.println("\"" + output + "\": " + dir.length() + ", " +
                        "\"" + testoutput + "\": " + testdirf.length());
            }

            setLevel += 1;
            long end = System.currentTimeMillis();
            System.out.println("LEVEL 5 COMPLETED: " + (end - start) / 1000.0 + " s");
            String timestamp = getTimeStamp();
            levelTimes[levelIndex] = timestamp;
            levelNames[levelIndex] = "level5";
            levelIndex++;
        }

        /* level6 create starting points (R) */
        if (setLevel == 6 && (stopLevel >= 6 || stopLevel == 0)) {
            System.out.println("LEVEL 6");
            long start = System.currentTimeMillis();

            String input = "level1.1/";
            String scriptbox = "level6.0/";
            String outputdir = "level6.1/";
            String testoutput = "level6.outref/";

            createFile(scriptbox);
            createFile(outputdir);

            String Rstarts_script = "library(\"amap\")\n";
            Rstarts_script += "set.seed(" + MINER_STATIC.RANDOM_SEEDS[0] + ")\n";
            Rstarts_script += "setwd(\"" + localpath + "/" + input + "\")\n";
            Rstarts_script += "source(\"" + R_path + "\")\n";
            Rstarts_script += "load(\"" + Rdata_file + "\")\n";
            Rstarts_script += "set.seed(" + MINER_STATIC.RANDOM_SEEDS[0] + ")\n";
            Rstarts_script += "expr_data_row=t(apply(expr_data,1,missfxn))\n";
            Rstarts_script += "expr_data_col=apply(expr_data,2,missfxn)\n";

            if (start_method.equalsIgnoreCase("HCL")) {
                Rstarts_script += "nbs1=allpossibleInitial(expr_data_row," + Imin_start + "," + Imax_start + "," + Jmin_start + "," + Jmax_start + ",\"" + hclmetric + "\",useAbs=" + useAbs + ", isCol=1,linkmethod=\"" + hcllink + "\")\n";
                Rstarts_script += "nbs2=allpossibleInitial(expr_data_col," + Imin_start + "," + Imax_start + "," + Jmin_start + "," + Jmax_start + ",\"" + hclmetric + "\",useAbs=" + useAbs + ", isCol=0,linkmethod=\"" + hcllink + "\")\n";
                Rstarts_script += "nbsall <- c(nbs1, nbs2)\n";
            } else if (start_method.equalsIgnoreCase("RLE")) {
                int rle_useAbs = 0;

                Rstarts_script += "nbs1=allpossibleInitialRLE(expr_data_row,useAbs=" + rle_useAbs + ", isCol=1,discretize_step=" + rlestep + ",min_run_length=" + rlemin + ")\n";
                Rstarts_script += "nbs2=allpossibleInitialRLE(expr_data_col,useAbs=" + rle_useAbs + ", isCol=0,discretize_step=" + rlestep + ",min_run_length=" + rlemin + ")\n";
                Rstarts_script += "nbsall <- c(nbs1, nbs2)\n";
            }

            startoutfile = outputdir + basename + "_STARTS_abs" + useAbs + "_I" + Imin_start + "_" + Imax_start + "_J" + Jmin_start + "_" + Jmax_start + "_RC.txt";
            String startoutfile_redundant = startoutfile.substring(0, startoutfile.length() - 4) + "_redundant.txt";
            startfileprefix = basename + "_STARTS_abs" + useAbs + "_I" + Imin_start + "_" + Imax_start + "_J" + Jmin_start + "_" + Jmax_start + "_RC";
            Rstarts_script += "write.table(nbsall, file=\"" + localpath + "/" + startoutfile_redundant + "\", sep=\"\\t\", col.names=F,row.names=F)\n";

            String Rstarts_script_file = basename + "_starts.R";

            String starts_shell = "#!/bin/bash\n" +
                    "R --vanilla < " + localpath + "level6.0/" + Rstarts_script_file;
            if (stdout)
                starts_shell += " &>  " + localpath + "level6.1/" + Rstarts_script_file + ".out";

            String starts_shell_file = "Rstarts_shell.sh";
            TextFile.write(starts_shell, scriptbox + starts_shell_file);
            String Rstarts_cmd = "bash " + scriptbox + starts_shell_file;

            TextFile.write(Rstarts_script, scriptbox + Rstarts_script_file);
            System.out.println("RUNNING " + Rstarts_cmd);

            runCmd(Rstarts_cmd);

            String argument_list[] = new String[]{startoutfile_redundant, startoutfile};

            MakeNRList.main(argument_list);

            startoutfile = localpath + outputdir + basename + "_STARTS_abs" + useAbs + "_I" + Imin_start + "_" + Imax_start + "_J" + Jmin_start + "_" + Jmax_start + "_RC.txt";
            startfileprefix = basename + "_STARTS_abs" + useAbs + "_I" + Imin_start + "_" + Imax_start + "_J" + Jmin_start + "_" + Jmax_start + "_RC";

            String wcl = "";
            wcl += "wc -l " + startoutfile + " &> " + localpath + scriptbox + "wcl.txt";
            System.out.println(wcl);
            String wcl_file = "wcl.sh";
            runCmd(wcl, scriptbox, wcl_file);

            // check whether startfile has correct name and path
            try {
                String[] fileList = returnNulls(localpath + scriptbox + "wcl.txt", 1);
                this.num_start_points = Integer.parseInt((fileList[0].split("\\s+"))[0]);
                System.out.println("NUMBER OF START POINTS: " + num_start_points);
            } catch (Exception e) {
                e.printStackTrace();
            }

            setLevel += 1;

            File testdirf = new File(testoutput);
            System.out.println("\"" + outputdir + "\": " + testdirf.length() + ", " +
                    "\"" + testoutput + "\": " + testdirf.length());

            long end = System.currentTimeMillis();
            System.out.println("LEVEL 6 COMPLETED: " + (end - start) / 1000.0 + " s");
            String timestamp = getTimeStamp();
            levelTimes[levelIndex] = timestamp;
            levelNames[levelIndex] = "level6";
            levelIndex++;
        }

        for (int counter = 0; counter <= iter; counter++) {
            /* level7 create parameter files */
            System.out.println(firstLoop + " " + startiter + "\t" + counter);
            if (startiter != 0 && firstLoop) {
                counter = startiter - 1;
                System.out.println("NEW COUNTER: " + counter);
                firstLoop = false;
            }
            if (setLevel == 7 && (stopLevel >= 7 || stopLevel == 0)) {
                System.out.println("LEVEL 7");
                long start = System.currentTimeMillis();

                String input = "level6.1/";

                criterion_index = StringUtil.getFirstEqualsIndexIgnoreCase(MINER_STATIC.CRIT_LABELS, criterion);
                precriterion_index = StringUtil.getFirstEqualsIndexIgnoreCase(MINER_STATIC.CRIT_LABELS, precriterion);

                System.out.println("level 7 " + precriterion + "\t" + precriterion_index);
                System.out.println("level 7 " + criterion + "\t" + criterion_index);

                int[] row_col = new int[0];

                try {
                    row_col = setParameters(filename);
                } catch (IOException e) {
                    e.printStackTrace();
                }
                int num_row = row_col[0];
                int num_col = row_col[1];

                String[] absvectArray = absvect.split(",");
                int[] absvectIntArray = new int[absvectArray.length];
                for (int a = 0; a < absvectArray.length; a++) {
                    absvectIntArray[a] = Integer.parseInt(absvectArray[a]);
                }

                int iteration = counter + 1;
                String scriptbox = "level7_iter" + iteration + ".0/";
                String outputdir = "level7_iter" + iteration + ".1/";
                String testoutput = "level7_iter" + iteration + ".outref/";
                String subdir_1 = outputdir + "out_files/";
                String subdir_2 = outputdir + "results/";
                String subdir_3 = outputdir + "toplist_files/";

                prm.OUTPREFIX = "iter_" + counter;
                System.out.println("level 7 prm.OUTPREFIX " + prm.OUTPREFIX);
                if (exclude && counter > 0) {
                    exclude_path = localpath + "level12.1/results_" + basename + "_concat" + counter + ".vbl";
                    if (!doesFileExist(exclude_path)) {
                        System.out.println("WARNING: Exclusion is specified but the exclusion file path is broken: " + exclude_path + ".\nExiting now...");
                        //System.exit(1);
                    } else
                        prm.EXCLUDE_LIST_PATH = exclude_path;
                } else {
                    prm.EXCLUDE_LIST_PATH = "";
                }
                prm.RUN_SEQUENCE = runmode;
                prm.CRIT_TYPE_INDEX = criterion_index;
                prm.PRECRIT_TYPE_INDEX = precriterion_index;
                prm.RANDOM_SEED = MINER_STATIC.RANDOM_SEEDS[counter];
                prm.BATCH_DMETHOD = hclmetric;
                prm.BATCH_LINKMETHOD = hcllink;

                prm.OUTDIR = localpath + subdir_2;
                prm.EXPR_DATA_PATH = localpath + "/level1.1/" + filename;
                prm.FEAT_DATA_PATH = "";
                prm.INTERACT_DATA_PATH = "";
                prm.MEANINTERACT_PATH = "";
                prm.SDINTERACT_PATH = "";
                prm.R_DATA_PATH = localpath + "/level1.1/" + basename + ".Rdata";
                prm.R_METHODS_PATH = R_path;
                prm.TFTARGETMAP_PATH = "";
                prm.MAXMOVES = new int[]{500, 30};
                prm.IMAX = Imax;
                prm.IMIN = Imin;
                prm.JMAX = Jmax;
                prm.JMIN = Jmin;
                prm.NULL_IMIN = Imin;
                prm.NULL_JMIN = Jmin;
                prm.BATCH_PERC = 0.4;
                prm.PLATEAU_PERC = 0.2;
                prm.OVERRIDE_SHAVING = false;
                prm.SIZE_PRECRIT_LIST = -1;
                prm.PBATCH = 1.0;
                prm.DATA_LEN_EXPS = num_col;
                prm.DATA_LEN_GENES = num_row;

                if (size_precrit_gene != -1) {
                    prm.SIZE_PRECRIT_LIST_GENE = size_precrit_gene;
                }
                if (size_precrit_exp != -1) {
                    prm.SIZE_PRECRIT_LIST_EXP = size_precrit_exp;
                }


                if (precrit_gene_perc != -1) {
                    prm.fraction_genes_for_precritmove = precrit_gene_perc;
                }
                if (precrit_exp_perc != -1) {
                    prm.fraction_exps_for_precritmove = precrit_exp_perc;
                }


                prm.RANDOMFLOOD = false;
                prm.EXCLUDE_OVERLAP_THRESHOLD = 0.5;

                if (frxnsign_param == "T") {
                    prm.FRXN_SIGN = true;
                } else {
                    prm.FRXN_SIGN = false;
                }

                if (useAbs == 1) {
                    prm.USE_ABS = true;
                    prm.USE_ABS_AR = absvectIntArray;
                } else if (useAbs == 0) {
                    prm.USE_ABS = false;
                    prm.USE_ABS_AR = absvectIntArray;
                }
                if (criterion.toLowerCase().indexOf("Binary".toLowerCase()) != -1) {
                    prm.USE_ABS = false;
                    prm.USE_ABS_AR = absvectIntArray;
                }

                setNullPaths(prm, criterion, localpath + "level5.1/" + nullprefix, TF_file, feat_file, inter_file);
                requireFirstSizes(prm, Imin_named, Jmin_named, criterion, precriterion);

                System.out.println("writing parameters " + prm_path);
                prm.write(prm_path);

                createFile(scriptbox);
                File dir = createFile(outputdir);
                createFile(subdir_1);
                createFile(subdir_2);
                createFile(subdir_3);

                String argument[];

                if (!doesFileExist(startoutfile)) {
                    System.out.println("ERROR: The starting point biclusters file does not exist: " + startoutfile + "\nExiting now...");
                    System.exit(1);
                }

                argument = new String[]{"-param", prm_path, "-in", startoutfile, "-out", outputdir + basename,
                        "-samp", "" + (counter + 1), "-minsamp", "" + "" + counter, "-top", "y", "-silent",
                        "t", "-crits", criterion.toUpperCase()};

                if (precriterion != null) {
                    argument = new String[]{"-param", prm_path, "-in", startoutfile, "-out", outputdir + basename,
                            "-samp", "" + (counter + 1), "-minsamp", "" + "" + counter, "-top", "y", "-silent",
                            "t", "-crits", criterion.toUpperCase(), "-precrits", precriterion.toUpperCase()};
                }

                System.out.println("RUNNING: " + MoreArray.toString(argument, ","));

                CreateParamSet.main(argument);

                System.out.println("PARAMETERS CREATED!");

                setLevel += 1;

                File testdirf = new File(testoutput);
                System.out.println("\"" + outputdir + "\": " + dir.length() + ", " +
                        "\"" + testoutput + "\": " + testdirf.length());
                long end = System.currentTimeMillis();
                System.out.println("LEVEL 7 COMPLETED: " + (end - start) / 1000.0 + " s");
                String timestamp = getTimeStamp();
                levelTimes[levelIndex] = timestamp;
                levelNames[levelIndex] = "level7_iter" + (counter + 1);
                levelIndex++;
            }

            /* level8 - RunMiner - make task file */
            if (setLevel == 8 && (stopLevel >= 8 || stopLevel == 0)) {
                long start = System.currentTimeMillis();
                int iteration = counter + 1;
                String input = "level7_iter" + iteration + ".1/" + basename + "_1/";
                String scriptbox = "level8_iter" + iteration + ".0/";
                String output = "level8_iter" + iteration + ".1/";
                String subdir_1 = output + "out_files/";
                createFile(scriptbox);
                createFile(output);
                createFile(subdir_1);

                String task_file = basename + "_run_miner.tasks";


                String task_script = "";

                System.out.println("level 8 prm.OUTPREFIX " + prm.OUTPREFIX);
                for (String run : runs(localpath + input, "iter_" + counter, startoutfile, criterion, MINER_STATIC.RANDOM_SEEDS[counter], Imin, Jmin)) {
                    task_script += "hostname >  " + localpath + subdir_1 + run + "_host.$HT_TASK_ID.host; " +
                            "java  -Xmx" + (int) (mem_per_cpu * 1000.0) + "M DataMining.RunMiner ";
                    task_script += "-param " + localpath + input + run + "__parameters.txt";

                    if (stdout)
                        task_script += " &> "
                                + localpath + subdir_1 + run + "_host.$HT_TASK_ID.out\n";
                    else
                        task_script += "\n";
                }
                System.out.println("RunMiner task file written!");

                TextFile.write(task_script, scriptbox + task_file);

                long end = System.currentTimeMillis();
                System.out.println("LEVEL 8 COMPLETED: " + (end - start) / 1000.0 + " s");
                setLevel++;
                String timestamp = getTimeStamp();
                levelTimes[levelIndex] = timestamp;
                levelNames[levelIndex] = "level8_iter" + (counter + 1);
                levelIndex++;
            }

            /* level9 - RunMiner - run task file */
            if (setLevel == 9 && (stopLevel >= 9 || stopLevel == 0)) {
                long start = System.currentTimeMillis();
                System.out.println("LEVEL 9");
                int iteration = counter + 1;
                String input = "level8_iter" + iteration + ".0/"; // where the task file is
                String scriptbox = "level9_iter" + iteration + ".0/";
                createFile(scriptbox);

                if (!doesFileExist(localpath + input + basename + "_run_miner.tasks")) {
                    System.out.println("ERROR: The RunMiner task file does not exist: " + localpath + input + basename + "_run_miner.tasks" + "\nExiting now...");
                    System.exit(1);
                }

                try {
                    run_ht_helper(localpath + input + basename + "_run_miner.tasks", scriptbox, max_walltime,
                            null, max_jobs, mem_per_cpu, false, (int) setLevel);
                } catch (IOException e) {
                    e.printStackTrace();
                }

                long end = System.currentTimeMillis();
                System.out.println("LEVEL 9 COMPLETED: " + (end - start) / 1000.0 + " s");
                setLevel += 1;
                String timestamp = getTimeStamp();
                levelTimes[levelIndex] = timestamp;
                levelNames[levelIndex] = "level9";
                levelIndex++;
            }

            /* level10 - ParamforErrMiss - rerun missing */
            if (setLevel == 10 && (stopLevel >= 10 || stopLevel == 0)) {
                getTimeStamp();
                System.out.println("LEVEL 10");
                long start = System.currentTimeMillis();

                int iteration = counter + 1;
                String scriptbox = "level10_iter" + iteration + ".0/";
                String output = "level10_iter" + iteration + ".1/";
                String testoutput = "level10_iter" + iteration + ".outref/";

                String toplist_dir = output + "toplist_files/";
                String pfem_dir = output + "ParamforErrMiss/";

                createFile(scriptbox);
                createFile(output);
                File dir = createFile(toplist_dir);
                createFile(pfem_dir);

                // check that at least 90% of the starting points produced results, if otherwise, exit...
                int num_results = new File(localpath + "level7_iter" + iteration + ".1/results/").listFiles().length / 4;
                double percent_complete = finished(num_results, localpath + "level7_iter" + iteration + ".1/" + basename + "_1/", "iter_" + counter + "_" + startfileprefix + "_", criterion, MINER_STATIC.RANDOM_SEEDS[counter]);

                if (percent_complete < min_complete_percent) {
                    System.out.println("WARNING: Less than 90% of the starting points produced successful results. This indicates that there was an overall issue with running RunMiner biclustering " +
                            "and not just some technical difficulties with some of the starting points. Please check levels 8 and 9.");
                    //\nExiting now...");
                    //System.exit(1);
                }

                String pfem_script_file = basename + "_run_ParamforErrMiss.sh";

                String pfem_script = "";
                if (runmode.compareToIgnoreCase("N") != 0 &&
                        runmode.compareToIgnoreCase("BN") != 0 &&
                        runmode.compareToIgnoreCase("bN") != 0 &&
                        runmode.compareToIgnoreCase("ON") != 0 &&
                        runmode.compareToIgnoreCase("oN") != 0) {
                    pfem_script = "java -Xmx" + (int) (mem_per_cpu * 1000.0) + "M DataMining.ParamforErrMiss ";
                    pfem_script += localpath + "level7_iter" + iteration + ".1/results/ " +
                            localpath + "level7_iter" + iteration + ".1/" + basename + "_1/ " +
                            localpath + "level10_iter" + iteration + ".1/ParamforErrMiss/ " +
                            "&> " + localpath + "level10_iter" + iteration + ".1/param_for_err_miss.out";
                    System.out.println("pfem_script " + pfem_script);
                    runCmd(pfem_script, scriptbox, pfem_script_file);

                } else {
                    pfem_script = "java -Xmx" + (int) (mem_per_cpu * 1000.0) + "M DataMining.ParamforErrMissForN ";
                    pfem_script += " -results_dir " + localpath + "level7_iter" + iteration + ".1/results/ " +
                            " -param_dir " + localpath + "level7_iter" + iteration + ".1/" + basename + "_1/ " +
                            " -out_dir " + localpath + "level10_iter" + iteration + ".1/ParamforErrMiss/ " +
                            "&> " + localpath + "level10_iter" + iteration + ".1/param_for_err_miss.out";
                    System.out.println("pfem_script");
                    System.out.println(pfem_script);
                    runCmd(pfem_script, scriptbox, pfem_script_file);
                }

                String task_script_file = basename + "_run_MakeParamTasks.sh";
                String task_file = basename + "_rerun_miner.tasks";
                String task_script = "";

                task_script = "java -Xmx" + (int) (mem_per_cpu * 1000.0) + "M DataMining.util.MakeParamTasks ";
                task_script += localpath + "level10_iter" + iteration + ".1/ParamforErrMiss/ " +
                        localpath + "level10_iter" + iteration + ".0/" + task_file + " " + iteration + " " + localpath + " " + (int) mem_per_cpu +
                        " &> " + localpath + "level10_iter" + iteration + ".1/MakeParamTasks.out";
                System.out.println("task_script");
                System.out.println(task_script);
                runCmd(task_script, scriptbox, task_script_file);

                File testdir = new File(testoutput);
                System.out.println("\"" + toplist_dir + "\": " + dir.length() + ", " +
                        "\"" + testoutput + "\": " + testdir.length());
                long end = System.currentTimeMillis();
                System.out.println("LEVEL 10 COMPLETED: " + (end - start) / 1000.0 + " s");
                setLevel++;
                String timestamp = getTimeStamp();
                levelTimes[levelIndex] = timestamp;
                levelNames[levelIndex] = "level10_iter" + (counter + 1);
                levelIndex++;
            }

            /* level11 Rerun Miner */ // And move results to level 11.1
            if (setLevel == 11 && (stopLevel >= 11 || stopLevel == 0)) {
                System.out.println("LEVEL11");
                long start = System.currentTimeMillis();
                int iteration = counter + 1;

                String input = "level10_iter" + iteration + ".0/";
                String scriptbox = "level11_iter" + iteration + ".0/";
                String output = "level11_iter" + iteration + ".1/";
                String testoutput = "level12_iter" + iteration + ".outref/";

                createFile(scriptbox);
                createFile(output);

                File testlen = new File(localpath + input + basename + "_rerun_miner.tasks");
                if (!testlen.exists()) {
                    System.out.println("ERROR: The Re-RunMiner task file does not exist: " + localpath + input + basename + "_rerun_miner.tasks" + "\nExiting now...");
                    System.exit(1);
                }

                long len = fileLen(testlen);
                System.out.println("missing task len " + len);
                if (len > 0) {
                    try {
                        run_ht_helper(localpath + input + basename + "_rerun_miner.tasks", scriptbox, max_walltime,
                                null, max_jobs, mem_per_cpu, false, (int) setLevel);
                    } catch (IOException e) {
                        e.printStackTrace();
                    }
                }

                long end = System.currentTimeMillis();
                System.out.println("LEVEL 11 COMPLETED: " + (end - start) / 1000.0 + " s");
                setLevel++;
                String timestamp = getTimeStamp();
                levelTimes[levelIndex] = timestamp;
                levelNames[levelIndex] = "level11_iter" + (counter + 1);
                levelIndex++;
            }

            /* level12 ListfromDir */
            if (setLevel == 12 && (stopLevel >= 12 || stopLevel == 0)) {
                long start = System.currentTimeMillis();
                int iteration = counter + 1;
                System.out.println("LEVEL12 iteration " + iter + "\t" + iteration + "\t" + counter);
                String input = "level7_iter" + iteration + ".1/toplist_files/";
                String scriptbox = "level12.0/";
                String output = "level12.1/";
                String testoutput = "level12.outref/";

                createFile(output);
                createFile(scriptbox);

                String mv = "";
                mv += "find " + localpath + "level7_iter" + iteration + ".1/results/ -name '*toplist.txt' -exec mv {} " + localpath + "level7_iter" + iteration + ".1/toplist_files/ \\;\n";
                String mv_shell = "ssh.sh";
                runCmd(mv, scriptbox, mv_shell);

                String argument[] = new String[]{input, output + "results_" + basename + "_iter" + (counter + 1) + "_orig" + ".vbl"};
                ListfromDir.main(argument);

                String concatenate_file = "concatenate.sh";

                ListfromDir ld = new ListfromDir();
                ld.callDirect(input, output + "results_" + basename + "_iter" + (counter + 1) + ".vbl", counter + 1);

                String concatenate_script = "";

                iterationSuffix += "" + (counter + 1);

                File folder = new File(localpath + "level12.1/");
                File[] listOfFiles = folder.listFiles();

                int count = 0;
                int count_orig = 0;
                for (int i = 0; i < listOfFiles.length; i++) {
                    if (listOfFiles[i].isFile() && listOfFiles[i].getName().contains("_iter") && !(listOfFiles[i].getName().contains("_orig"))) {
                        if (count == 0) {
                            concatenate_script += "cat " + listOfFiles[i] + " > " + output + "results_" + basename + "_concat" + (counter + 1) + ".vbl\n";
                        } else {
                            concatenate_script += "sed '1d' " + listOfFiles[i] + " >> " + output + "results_" + basename + "_concat" + (counter + 1) + ".vbl\n";
                        }
                        count += 1;
                    } else if (listOfFiles[i].isFile() && listOfFiles[i].getName().contains("_iter") && listOfFiles[i].getName().contains("_orig")) {
                        if (count_orig == 0) {
                            concatenate_script += "cat " + listOfFiles[i] + " > " + output + "results_" + basename + ".vbl\n";
                        } else {
                            concatenate_script += "sed '1d' " + listOfFiles[i] + " >> " + output + "results_" + basename + ".vbl\n";
                        }
                        count_orig += 1;
                    }
                }

                runCmd(concatenate_script, scriptbox, concatenate_file);

                File testdirf = new File(testoutput);
                System.out.println("\"" + output + "\": " + testdirf.length() + ", " + "\"" + testoutput + "\": " + testdirf.length());

                long end = System.currentTimeMillis();
                System.out.println("LEVEL 12 COMPLETED: " + (end - start) / 1000.0 + " s");
                String timestamp = getTimeStamp();
                levelTimes[levelIndex] = timestamp;
                levelNames[levelIndex] = "level12";
                levelIndex++;
                setLevel++;
            }

            if (iter - counter > 1 && startLevel < 9) {
                setLevel = 7;
            }

        }

        /* level13 ApplyCut */
        if (setLevel == 13 && (stopLevel >= 13 || stopLevel == 0)) {
            System.out.println("LEVEL 13 iteration " + iter);
            long start = System.currentTimeMillis();

            String input = "level12.1/";
            String scriptbox = "level13.0/";
            String output = "level13.1/";
            String testoutput = "level13.outref/";

            createFile(scriptbox);
            File dir = createFile(output);

            String input_file = "results_" + basename + ".vbl";
            //if more than one operation
            if (iter > 1) {
                input_file = "results_" + basename + "_concat" + iter + ".vbl";
            }

            if (!doesFileExist(localpath + input + input_file)) {
                System.out.println("WARNING: The ListfromDir result file does not exist: " + localpath + input + input_file + "\nExiting now...");
                System.exit(1);
            }

            String number = "NA";
            System.out.println(localpath + input + input_file);

            /*script is generated but this step is called directly through Java below */
            String sl_sns = scriptbox + "applycut.sl";
            String selectnrset_script = "java -Xmx" + (int) (mem_per_cpu * 3000.0) + "M DataMining.util.ApplyCut " +
                    localpath + input + input_file + " " + cutpercent + "% " + number;

            TextFile.write(selectnrset_script, sl_sns);

            String argument[] = new String[]{localpath + input + input_file, cutpercent + "%", number};
            ApplyCut.main(argument);

            String move = "mv " + localpath + input + "/results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0.txt " + localpath + output;
            /*TODO harsh renaming here with loss of info to maintain expected file name later*/
            if (iter > 1) {
                move = "mv " + localpath + input + "/results_" + basename + "_concat" + iter + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0.txt " + localpath + output + "/" + "results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0.txt";
            }
            String move_file = "move.sh";
            runCmd(move, scriptbox, move_file);

            String s = localpath + output + "results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0.txt";
            if (!new File(s).exists()) {
                System.out.println("WARNING: Expected file not seen: " + s);
                // + "\nExiting.");
                //System.exit(0);
            }

            File testdirf = new File(testoutput);
            System.out.println("\"" + output + "\": " + dir.length() + ", " +
                    "\"" + testoutput + "\": " + testdirf.length());
            long end = System.currentTimeMillis();
            System.out.println("LEVEL 13 COMPLETED: " + (end - start) / 1000.0 + " s");
            setLevel++;
            String timestamp = getTimeStamp();
            levelTimes[levelIndex] = timestamp;
            levelNames[levelIndex] = "level13";
            levelIndex++;
        }

        /* level14 ListMergeMembers final */
        if (setLevel == 14 && (stopLevel >= 14 || stopLevel == 0)) {
            System.out.println("LEVEL 14");
            long start = System.currentTimeMillis();

            String input = "level13.1/";
            String scriptbox = "level14.0/";
            String output = "level14.1/";
            String testoutput = "level14.outref/";

            createFile(scriptbox);
            File dir = createFile(output);

            if (!doesFileExist(localpath + input + "results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0.txt")) {
                System.out.println("WARNING: The ApplyCut filtered result file does not exist: " + localpath + input + "results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0.txt");
                // + "\nExiting now...");
                //System.exit(1);
            }

            System.out.println("level 14 max_walltime " + max_walltime);

            String sl_sns = scriptbox + "selectnrset.sl";
            String selectnrset_script = "#!/bin/bash\n" +
                    "#SBATCH --partition=" + partition + "\n" +
                    "#SBATCH --account=" + account + "\n" +
                    "#SBATCH --ntasks=1\n" +
                    "#SBATCH --cpus-per-task=1\n" +
                    "#SBATCH --mem=" + (mem_per_cpu * 3000.0) + "M\n" +
                    "#SBATCH --time=" + max_walltime + "\n" +
                    "#SBATCH --output=MAKflow_" + setLevel + "_%j.out\n";
            if (!qos.equals(""))
                selectnrset_script += "#SBATCH --qos=" + qos + "" + "\n";

            File test = new File(localpath + input + "results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0.txt");
            if (test.exists()) {
                selectnrset_script += "java -Xmx" + (int) (mem_per_cpu * 3000.0) + "M DataMining.util.SelectNRSet " +
                        "-bic " + localpath + input + "results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0.txt" +
                        " -over 0.25 -mode score -type root -out " + localpath + output +
                        "results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0__nr_0.25_score_root.txt" +
                        " &>" + localpath + output + "SelectNRSet.out";
            } else {
                String input2 = "level12.1/";
                selectnrset_script += "java -Xmx" + (int) (mem_per_cpu * 3000.0) + "M DataMining.util.SelectNRSet " +
                        "-bic " + localpath + input2 + "results_" + basename + ".vbl" +
                        " -over 0.25 -mode score -type root -out " + localpath + output +
                        "results_" + basename + "__nr_0.25_score_root.txt" +
                        " &>" + localpath + output + "SelectNRSet.out";
            }

            TextFile.write(selectnrset_script, sl_sns);

            // Run SLURM job and wait for it to finish
            String task_shell_out = localpath + scriptbox + "out.txt";
            String selectnrset_file = "run_sns.sh";
            String run_lmm = "sbatch " + sl_sns + " &> " + task_shell_out;
            runCmd(run_lmm, scriptbox, selectnrset_file);

            String slurm_id = "";
            FileReader file_to_read = null;
            try {
                file_to_read = new FileReader(task_shell_out);
            } catch (FileNotFoundException e) {
                e.printStackTrace();
            }
            BufferedReader bf = new BufferedReader(file_to_read);

            String aLine = null;
            try {
                while ((aLine = bf.readLine()) != null) {
                    if (aLine.toLowerCase().startsWith("submitted")) {
                        slurm_id = aLine.split(" ")[3];
                    } else {
                        System.out.println("ERROR: SBATCH SUBMISSION FOR SELECTNRSET JOB FAILED");
                        System.exit(1);
                    }
                }
            } catch (IOException e) {
                e.printStackTrace();
            }
            try {
                bf.close();
            } catch (IOException e) {
                e.printStackTrace();
            }

            try {
                checkSLURMJobIsCompleted(slurm_id, scriptbox);
            } catch (IOException e) {
                e.printStackTrace();
            }

            File testdirf = new File(testoutput);
            System.out.println("\"" + output + "\": " + dir.length() + ", " +
                    "\"" + testoutput + "\": " + testdirf.length());
            long end = System.currentTimeMillis();
            System.out.println("LEVEL 14 COMPLETED: " + (end - start) / 1000.0 + " s");
            String timestamp = getTimeStamp();
            levelTimes[levelIndex] = timestamp;
            levelNames[levelIndex] = "level14";
            levelIndex++;
            printLevelTimeStamps();
            setLevel++;
        }

        // REFINEMENT ROUND
        if (!refine) {
            setLevel = 21;
        } else {
            /* level15 create parameter files */
            if (setLevel == 15 && (stopLevel >= 15 || stopLevel == 0)) {
                System.out.println("LEVEL 15");
                long start = System.currentTimeMillis();

                try {
                    criterion_index = StringUtil.getFirstEqualsIndex(MINER_STATIC.CRIT_LABELS, criterion);
                } catch (Exception e) {
                    System.out.println("The criterion combination specified is not valid. \n" +
                            "Are any feat, ppi, MAXTF, the last criteria in the combination?");
                    e.printStackTrace();
                }
                try {
                    precriterion_index = StringUtil.getFirstEqualsIndex(MINER_STATIC.CRIT_LABELS, precriterion);
                } catch (Exception e) {
                    System.out.println("The precriterion combination specified is not valid. \n" +
                            "Are any feat, ppi, MAXTF, the last criteria in the combination?");
                    e.printStackTrace();
                }

                String scriptbox = "level15.0/";
                String output = "level15.1/";
                String testoutput = "level15.outref/";
                String subdir_1 = output + "out_files/";
                String subdir_2 = output + "results/";
                String subdir_3 = output + "toplist_files/";

                int[] row_col = new int[0];

                try {
                    row_col = setParameters(filename);
                } catch (IOException e) {
                    e.printStackTrace();
                }
                int num_row = row_col[0];
                int num_col = row_col[1];


                prm.RUN_SEQUENCE = "N";

                prm.RANDOMFLOOD = false;
                prm.EXCLUDE_LIST_PATH = "";
                prm.OVERRIDE_SHAVING = true;

                prm.BATCH_DMETHOD = hclmetric;
                prm.BATCH_LINKMETHOD = hcllink;

                prm.CRIT_TYPE_INDEX = criterion_index;
                prm.PRECRIT_TYPE_INDEX = precriterion_index;
                prm.OUTPREFIX = basename + "_refine";
                prm.RANDOM_SEED = MINER_STATIC.RANDOM_SEEDS[0];
                prm.OUTDIR = localpath + subdir_2;
                prm.EXPR_DATA_PATH = localpath + basename + ".txt";
                prm.FEAT_DATA_PATH = "";
                prm.INTERACT_DATA_PATH = "";
                prm.MEANINTERACT_PATH = "";
                prm.SDINTERACT_PATH = "";
                prm.R_DATA_PATH = localpath + "/level1.1/" + basename + ".Rdata";
                prm.R_METHODS_PATH = R_path;
                prm.TFTARGETMAP_PATH = "";
                prm.MAXMOVES = new int[]{500, 30};
                prm.IMAX = Imax;
                prm.IMIN = Imin;
                prm.JMAX = Jmax;
                prm.JMIN = Jmin;
                prm.NULL_IMIN = Imin;
                prm.NULL_JMIN = Jmin;
                prm.BATCH_PERC = 0.4;
                prm.PLATEAU_PERC = 0.2;
                prm.SIZE_PRECRIT_LIST = -1;
                prm.PBATCH = 1.0;
                prm.DATA_LEN_EXPS = num_col;
                prm.DATA_LEN_GENES = num_row;
                String[] absvectArray = absvect.split(",");
                int[] absvectIntArray = new int[absvectArray.length];
                for (int a = 0; a < absvectArray.length; a++) {
                    absvectIntArray[a] = Integer.parseInt(absvectArray[a]);
                }

                if (frxnsign_param == "T")
                    prm.FRXN_SIGN = true;
                else
                    prm.FRXN_SIGN = false;

                if (useAbs == 1) {
                    prm.USE_ABS = true;
                    prm.USE_ABS_AR = absvectIntArray;
                } else if (useAbs == 0) {
                    prm.USE_ABS = false;
                    prm.USE_ABS_AR = absvectIntArray;
                } else if (criterion.indexOf("Binary") == -1) {
                    prm.USE_ABS = false;
                    prm.USE_ABS_AR = absvectIntArray;
                } else if (criterion.indexOf("Binary") != -1) {
                    prm.USE_ABS = false;
                    prm.USE_ABS_AR = absvectIntArray;
                }

                criterion_index = StringUtil.getFirstEqualsIndexIgnoreCase(MINER_STATIC.CRIT_LABELS, criterion);
                if (precriterion != null)
                    precriterion_index = StringUtil.getFirstEqualsIndexIgnoreCase(MINER_STATIC.CRIT_LABELS, precriterion);

                setNullPaths(prm, criterion, localpath + "level5.1/" + nullprefix, TF_file, feat_file, inter_file);
                requireFirstSizes(prm, Imin_named, Jmin_named, criterion, precriterion);

                prm.clean_paths();
                prm.write(prm_path);

                createFile(scriptbox);
                File dir = createFile(output);
                createFile(subdir_1);
                createFile(subdir_2);
                createFile(subdir_3);


                if (!doesFileExist(refinement_starting_points)) {
                    System.out.println("ERROR: The refinement starting point biclusters file does not exist: " + refinement_starting_points + "\nExiting now...");
                    System.exit(1);
                }

                String argument[];
                argument = new String[]{"-param", prm_path, "-in", refinement_starting_points, "-out", output + basename,
                        "-samp", "" + 1, "-minsamp", "" + 0, "-top", "y", "-silent",
                        "t", "-crits", criterion};

                if (precriterion != null) {
                    argument = new String[]{"-param", prm_path, "-in", refinement_starting_points, "-out", output + basename,
                            "-samp", "" + 1, "-minsamp", "" + 0, "-top", "y", "-silent",
                            "t", "-crits", criterion, "-precrits", precriterion};
                }

                System.out.println("RUNNING: " + MoreArray.toString(argument, ","));

                CreateParamSet.main(argument);

                System.out.println("PARAMETERS CREATED!");

                setLevel += 1;

                File testdirf = new File(testoutput);
                System.out.println("\"" + output + "\": " + dir.length() + ", " +
                        "\"" + testoutput + "\": " + testdirf.length());
                long end = System.currentTimeMillis();
                System.out.println("LEVEL 15 COMPLETED: " + (end - start) / 1000.0 + " s");
                String timestamp = getTimeStamp();
                levelTimes[levelIndex] = timestamp;
                levelNames[levelIndex] = "level15";
                levelIndex++;
            }

            /* level16 - RunMiner - make task file */
            if (setLevel == 16 && (stopLevel >= 16 || stopLevel == 0)) {
                long start = System.currentTimeMillis();
                String input = "level15.1/" + basename + "_1/";
                String scriptbox = "level16.0/";
                String output = "level16.1/";
                String subdir_1 = output + "out_files/";
                createFile(scriptbox);
                createFile(output);
                createFile(subdir_1);

                String task_file = basename + "_refine.tasks";
                String task_script = "";
                for (String run : runs(localpath + input, basename + "_refine", refinement_starting_points, criterion, MINER_STATIC.RANDOM_SEEDS[0], Imin, Jmin)) {
                    task_script += "hostname >  " + localpath + subdir_1 + run + "_host.$HT_TASK_ID.host; " +
                            "java  -Xmx" + (int) (mem_per_cpu * 1000.0) + "M DataMining.RunMiner ";
                    task_script += "-param " + localpath + input + run + "__parameters.txt";
                    if (stdout)
                        task_script += " &> " + localpath + subdir_1 + run + "_host.$HT_TASK_ID.out\n";
                    else
                        task_script += "\n";
                }
                System.out.println("RunMiner task file written!");

                TextFile.write(task_script, scriptbox + task_file);

                long end = System.currentTimeMillis();
                System.out.println("LEVEL 16 COMPLETED: " + (end - start) / 1000.0 + " s");
                setLevel++;
                String timestamp = getTimeStamp();
                levelTimes[levelIndex] = timestamp;
                levelNames[levelIndex] = "level16";
                levelIndex++;
            }

            /* level17 - RunMiner - run task file */
            if (setLevel == 17 && (stopLevel >= 17 || stopLevel == 0)) {
                long start = System.currentTimeMillis();
                System.out.println("LEVEL 17");
                String input = "level16.0/"; // where the task file is
                String scriptbox = "level17.0/";
                createFile(scriptbox);

                if (!doesFileExist(localpath + input + basename + "_refine.tasks")) {
                    System.out.println("ERROR: The refinement RunMiner file does not exist: " + localpath + input + basename + "_refine.tasks" + "\nExiting now...");
                    System.exit(1);
                }

                try {
                    run_ht_helper(localpath + input + basename + "_refine.tasks", scriptbox, max_walltime, null,
                            max_jobs, mem_per_cpu, false, (int) setLevel);
                } catch (IOException e) {
                    e.printStackTrace();
                }

                long end = System.currentTimeMillis();
                System.out.println("LEVEL 17 COMPLETED: " + (end - start) / 1000.0 + " s");
                setLevel += 1;
                String timestamp = getTimeStamp();
                levelTimes[levelIndex] = timestamp;
                levelNames[levelIndex] = "level17";
                levelIndex++;
            }

            /* level18 - Extract Results from Outfiles */
            if (setLevel == 18 && (stopLevel >= 18 || stopLevel == 0)) {
                getTimeStamp();
                System.out.println("LEVEL 18");
                long start = System.currentTimeMillis();

                String scriptbox = "level18.0/";
                String output = "level18.1/";
                String ex_out = scriptbox + "example_param/";
                String testoutput = "level18.outref/";

                String param_dir = localpath + "level15.1/" + basename + "_1/";
                String outfile_dir = localpath + "level16.1/out_files/";

                createFile(scriptbox);
                createFile(output);
                createFile(ex_out);

                String mv = "";
                mv += "find " + localpath + "level15.1/results/ -name '*toplist.txt' -exec mv {} " + localpath + "level15.1/toplist_files/ \\;\n";
                String mv_shell = "ssh.sh";
                runCmd(mv, scriptbox, mv_shell);

                copyExample(param_dir, basename + "_refine_refinement_input_", criterion, MINER_STATIC.RANDOM_SEEDS[0], localpath + ex_out);

                String result_vbl = "results_" + basename + ".vbl";
                String tmp_vbl = localpath + output + "tmp.vbl";
                String cmd = "#!/bin/bash\n#SBATCH --partition=" + partition + "\n" +
                        "#SBATCH --account=" + account + "\n" +
                        "#SBATCH --ntasks=1\n" +
                        "#SBATCH --time=" + max_walltime + "\n" +
                        "#SBATCH --output=MAKflow_" + setLevel + "_%j.out\n";
                if (!qos.equals(""))
                    cmd += "#SBATCH --qos=" + qos + "" + "\n";

                // E.g. yeast_cmonkey_refine_refinement_input_315__MSEC_KENDALLC_FEMC__AG_759820_out.txt
                String name_prefix = basename + "_refine_refinement_input_";
                String name_suffix = "__" + criterion + "__AG_" + MINER_STATIC.RANDOM_SEEDS[0] + "_out.txt";

                cmd += "java -Xmx" + (int) (mem_per_cpu * 1000.0) + "M DataMining.CollectRefinementResults -indir " + outfile_dir + " -name_prefix " + name_prefix + " -name_suffix " + name_suffix + " -outfile " + tmp_vbl + " &> " + localpath + scriptbox + "collect_partial.out";
                String run_collect_partial = "collect_partial.sl";
                TextFile.write(cmd, run_collect_partial);

                String task_shell_out = localpath + scriptbox + "out.txt";
                String cp_file = "run_cp.sh";
                String run_cp = "sbatch " + run_collect_partial + " &> " + task_shell_out;
                runCmd(run_cp, scriptbox, cp_file);

                // RUN SLURM Job and Wait for it to complete.
                String slurm_id = "";
                FileReader file_to_read = null;
                try {
                    file_to_read = new FileReader(task_shell_out);
                } catch (FileNotFoundException e) {
                    e.printStackTrace();
                }
                BufferedReader bf = new BufferedReader(file_to_read);

                String aLine = null;
                try {
                    while ((aLine = bf.readLine()) != null) {
                        if (aLine.toLowerCase().startsWith("submitted")) {
                            slurm_id = aLine.split(" ")[3];
                        } else {
                            System.out.println("ERROR: SBATCH COLLECTPARTIAL SUBMISSION FAILED");
                            System.exit(1);
                        }
                    }
                } catch (IOException e) {
                    e.printStackTrace();
                }
                try {
                    bf.close();
                } catch (IOException e) {
                    e.printStackTrace();
                }

                try {
                    checkSLURMJobIsCompleted(slurm_id, scriptbox);
                } catch (IOException e) {
                    e.printStackTrace();
                }

                String result = "";
                String[] header = new String[]{"#number", "block_area", "block_id", "move_type", "pre_criterion", "full_crit", "expr_mean_crit", "expr_mean_crit", "expr_reg_crit", "expr_kend_crit", "expr_cor_crit", "expr_euc_crit", "PPI_crit", "feat_crit", "TF_crit", "percent_orig_genes", "percent_orig_exp", "exp_mean", "trajectory_position", "FEATURE_INDICES", "move_class", "num_genes", "num_exps"};
                result += MoreArray.toString(header, "\t") + "\n";

                FileReader file_to_read_2 = null;
                try {
                    file_to_read_2 = new FileReader(tmp_vbl);
                } catch (FileNotFoundException e) {
                    e.printStackTrace();
                }
                BufferedReader bf2 = new BufferedReader(file_to_read_2);

                String aLine2 = null;
                int result_counter = 1;
                try {
                    while ((aLine2 = bf2.readLine()) != null) {
                        String[] as = aLine2.split("\t");
                        System.out.println(aLine2);
                        System.out.println(MoreArray.toString(Arrays.copyOfRange(as, 1, as.length)));
                        result += "" + result_counter + "\t" + MoreArray.toString(Arrays.copyOfRange(as, 1, as.length), "\t") + "\n";
                        result_counter++;
                    }
                } catch (IOException e) {
                    e.printStackTrace();
                }
                try {
                    bf2.close();
                } catch (IOException e) {
                    e.printStackTrace();
                }

                TextFile.write(result, output + result_vbl);

                File testdir = new File(testoutput);
                System.out.println("\"" + testdir + "\": " + testdir.length() + ", " +
                        "\"" + testoutput + "\": " + testdir.length());
                long end = System.currentTimeMillis();
                System.out.println("LEVEL 18 COMPLETED: " + (end - start) / 1000.0 + " s");
                setLevel++;
                String timestamp = getTimeStamp();
                levelTimes[levelIndex] = timestamp;
                levelNames[levelIndex] = "level18";
                levelIndex++;
            }

            /* level19 ApplyCut */
            if (setLevel == 19 && (stopLevel >= 19 || stopLevel == 0)) {
                System.out.println("LEVEL 19");
                long start = System.currentTimeMillis();

                String input = "level18.1/";
                String scriptbox = "level19.0/";
                String output = "level19.1/";
                String testoutput = "level19.outref/";

                createFile(scriptbox);
                File dir = createFile(output);

                String input_file = "results_" + basename + ".vbl";

                if (!doesFileExist(localpath + input + input_file)) {
                    System.out.println("ERROR: The ListfromDir refinement result file does not exist: " + localpath + input + input_file + "\nExiting now...");
                    System.exit(1);
                }

                String number = "NA";
                System.out.println(localpath + input + input_file);

                String sl_sns = scriptbox + "applycut.sl";
                String selectnrset_script = "";
                File test = new File(localpath + input + input_file);
                selectnrset_script += "java -Xmx" + (int) (mem_per_cpu * 3000.0) + "M DataMining.util.ApplyCut " +
                        localpath + input + input_file + " " + cutpercent + " " + number;

                TextFile.write(selectnrset_script, sl_sns);

                String argument[] = new String[]{localpath + input + input_file, cutpercent + "%", number};
                ApplyCut.main(argument);

                String move = "mv results_" + basename + "_cut_scoreperc* " + output;
                String move_file = "Move";
                runCmd(move, scriptbox, move_file);

                if (!new File(localpath + output + "results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0.txt").exists()) {
                    System.out.println("Expected file not seen. Exiting.");
                    System.exit(0);
                }

                File testdirf = new File(testoutput);
                System.out.println("\"" + output + "\": " + dir.length() + ", " +
                        "\"" + testoutput + "\": " + testdirf.length());
                long end = System.currentTimeMillis();
                System.out.println("LEVEL 19 COMPLETED: " + (end - start) / 1000.0 + " s");
                setLevel++;
                String timestamp = getTimeStamp();
                levelTimes[levelIndex] = timestamp;
                levelNames[levelIndex] = "level19";
                levelIndex++;
            }

            /* level20 ListMergeMembers final */
            if (setLevel == 20 && (stopLevel >= 20 || stopLevel == 0)) {
                System.out.println("LEVEL 20");
                long start = System.currentTimeMillis();

                String input = "level19.1/";
                String scriptbox = "level20.0/";
                String output = "level20.1/";
                String testoutput = "level20.outref/";

                createFile(scriptbox);
                File dir = createFile(output);

                copyExample(localpath + "level15.1/" + basename + "_1/", basename + "_refine_refinement_input_", criterion, MINER_STATIC.RANDOM_SEEDS[0], localpath + scriptbox + "param_example.txt");

                if (!doesFileExist(localpath + scriptbox + "param_example.txt")) {
                    System.out.println("ERROR: The example parameter file required for merging does not exist: " + localpath + scriptbox + "param_example.txt" + "\nExiting now...");
                    System.exit(1);
                }

                if (!doesFileExist(localpath + input + "results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0.txt")) {
                    System.out.println("ERROR: The ApplyCut result file does not exist: " + localpath + input + "results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0.txt" + "\nExiting now...");
                    System.exit(1);
                }

                String sl_lmm = scriptbox + "listmergemembers.sl";
                /*
                NOTE: Running LMM is hardcoded as a SLURM script.
                 */
                String listmergeMembers_script = "#!/bin/bash\n#SBATCH --partition=" + partition + "\n" +
                        "#SBATCH --account=" + account + "\n" +
                        "#SBATCH --ntasks=1\n" +
                        "#SBATCH --output=MAKflow_" + setLevel + "_%j.out\n";

                if (!qos.equals(""))
                    listmergeMembers_script += "#SBATCH --qos=" + qos + "" + "\n";

                listmergeMembers_script += "java -Xmx" + (int) (mem_per_cpu * 1000.0) + "M DataMining.ListMergeMembersPreComputed -dir " + localpath + input + "results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0.txt" +
                        " -crit " + criterion + " -param " + localpath + scriptbox + "param_example.txt" + " -ocut 0.25 -misscut 1.0 -numgene 1000 " +
                        "-complete y -live n -out " + localpath + output + "results_" + basename + "_cut_scoreperc" + cutpercent + "_exprNaN_0.0_ocut_0.25_misscut_1.0_reconstructed.txt &>" + localpath + output + "ListMergeMembers_0.25_0.out";
                TextFile.write(listmergeMembers_script, sl_lmm);

                String task_shell_out = localpath + scriptbox + "out.txt";
                String listmergeMembers_file = "run_lmm.sh";
                String run_lmm = "sbatch " + sl_lmm + " &> " + task_shell_out;
                runCmd(run_lmm, scriptbox, listmergeMembers_file);

                // RUN SLURM Job and Wait for it to complete.
                String slurm_id = "";
                FileReader file_to_read = null;
                try {
                    file_to_read = new FileReader(task_shell_out);
                } catch (FileNotFoundException e) {
                    e.printStackTrace();
                }
                BufferedReader bf = new BufferedReader(file_to_read);

                String aLine = null;
                try {
                    while ((aLine = bf.readLine()) != null) {
                        if (aLine.toLowerCase().startsWith("submitted")) {
                            slurm_id = aLine.split(" ")[3];
                        } else {
                            System.out.println("ERROR: SBATCH LISTMERGEMEMBERS SUBMISSION FAILED");
                            System.exit(1);
                        }
                    }
                } catch (IOException e) {
                    e.printStackTrace();
                }
                try {
                    bf.close();
                } catch (IOException e) {
                    e.printStackTrace();
                }

                try {
                    checkSLURMJobIsCompleted(slurm_id, scriptbox);
                } catch (IOException e) {
                    e.printStackTrace();
                }

                File testdirf = new File(testoutput);
                System.out.println("\"" + output + "\": " + dir.length() + ", " +
                        "\"" + testoutput + "\": " + testdirf.length());
                long end = System.currentTimeMillis();
                System.out.println("LEVEL 20 COMPLETED: " + (end - start) / 1000.0 + " s");
                String timestamp = getTimeStamp();
                levelTimes[levelIndex] = timestamp;
                levelNames[levelIndex] = "level20";
                levelIndex++;
                printLevelTimeStamps();
                setLevel++;
            }
        }
        System.out.println("MAKflow finished, exiting.");
        System.exit(0);
    }

    /**
     * @param args
     */
    private void init(String[] args) {
        uniqueID = getTimeStamp().replace('/', '_').replace(':', '_').replace(' ', '_');
        MoreArray.printArray(args);
        options = MapArgOptions.maptoMap(args, valid_args);
        String error_msg = "syntax: java DataMining.MAKflow\n" + arg_desc_str;

        if (options.get("-partition") != null) {
            try {
                partition = (String) options.get("-partition");
                System.out.println("init partition " + partition);
            } catch (Exception e) {
                e.printStackTrace();
            }
        }
        if (options.get("-account") != null) {
            try {
                account = (String) options.get("-account");
            } catch (Exception e) {
                e.printStackTrace();
            }
        }
        if (options.get("-qos") != null) {
            try {
                qos = (String) options.get("-qos");
            } catch (Exception e) {
                e.printStackTrace();
            }
        }

        if (options.get("-stdout") != null) {
            try {
                String s = (String) options.get("-stdout");
                stdout = StringUtil.isTrueorYes(s);
            } catch (Exception e) {
                e.printStackTrace();
            }
        }

        if (options.get("-parameters") != null) {
            try {
                String parameters_file = (String) options.get("-parameters");
                if (!doesFileExist(parameters_file)) {
                    System.out.println("ERROR: The path provided to the parameter file is invalid and no such file exists.\nExiting now ...");
                    System.exit(1);
                }
                FileReader file_to_read = new FileReader(parameters_file);
                BufferedReader bf = new BufferedReader(file_to_read);

                String aLine = null;
                int count = 0;
                while ((aLine = bf.readLine()) != null) {
                    if (!aLine.contains(" = ")) {
                        System.out.println("ERROR: In the parameter file, parameter names should be separated by the \"=\" character with their corresponding values.\nExiting now...");
                        System.exit(1);
                    }
                    if (!aLine.startsWith("#")) {
                        String[] asplit = aLine.split("=");
                        String param_key = asplit[0].trim();
                        String param_val = asplit[1].trim();
                        System.out.println(param_key);
                        System.out.println(param_val);
                        if (param_key.equalsIgnoreCase("R")) {
                            if (!doesFileExist(param_val)) {
                                System.out.println("ERROR: The path provided to the Miner.R file is invalid and no such file exists.\nExiting now ...");
                                System.exit(1);
                            }
                            R_path = param_val;
                        } else if (param_key.equalsIgnoreCase("start")) {
                            try {
                                startlevel = Double.parseDouble(param_val);
                            } catch (Exception e) {
                                System.out.println("Start level is not a number. Exiting now ...");
                                System.exit(1);
                                e.printStackTrace();
                            }
                        } else if (param_key.equalsIgnoreCase("stop")) {
                            try {
                                stoplevel = Double.parseDouble(param_val);
                            } catch (Exception e) {
                                System.out.println("Start level is not a number. Exiting now ...");
                                System.exit(1);
                                e.printStackTrace();
                            }
                        } else {
                            if (param_key.equalsIgnoreCase("data")) {
                                try {
                                    String f = param_val;

                                    if (!doesFileExist(param_val)) {
                                        System.out.println("ERROR: The path provided to the expression data matrix file is invalid and no such file exists.\nExiting now ...");
                                        System.exit(1);
                                    }

                                    basepath = "./";
                                    final int inde = f.lastIndexOf("/");
                                    if (inde != -1) {
                                        basepath = f.substring(0, inde);
                                    }
                                    filename = f;
                                    basename = f.substring(inde + 1, f.lastIndexOf("."));

                                    geneids_file = basename + "_geneids.txt";
                                    expids_file = basename + "_expids.txt";
                                    Rdata_file = basename + ".Rdata";

                                    try {
                                        // Load data matrix as SimpleMatrix in Java
                                        sm = new SimpleMatrix(f);

                                        // Check for Duplicates in Row Data and Labels
                                        // O(n) where n is number of rows and m is number of columns
                                        ArrayList<double[]> uniqueRows = new ArrayList();
                                        ArrayList<String> uniqueRowsLabels = new ArrayList();
                                        int duplicateRows = 0;
                                        int duplicateRowsLabels = 0;
                                        for (int itI = 0; itI < sm.ylabels.length; itI++) {
                                            double[] row = sm.data[itI];
                                            String rowLabel = sm.ylabels[itI];
                                            if (uniqueRows.contains(row)) {
                                                duplicateRows += 1;
                                            }
                                            if (uniqueRowsLabels.contains(rowLabel)) {
                                                duplicateRowsLabels += 1;
                                            }
                                            uniqueRows.add(row);
                                            uniqueRowsLabels.add(rowLabel);
                                        }

                                        // Check for Duplicates in Row Data and Labels
                                        // O(m*n) where n is number of rows and m is number of columns
                                        System.out.println(sm.xlabels.length + "\t" + sm.ylabels.length);
                                        System.out.println(sm.ylabels);
                                        ArrayList<double[]> uniqueCols = new ArrayList();
                                        ArrayList<String> uniqueColsLabels = new ArrayList();
                                        int duplicateCols = 0;
                                        int duplicateColsLabels = 0;
                                        for (int itJ = 0; itJ < sm.xlabels.length; itJ++) {
                                            String colLabel = sm.xlabels[itJ];
                                            double[] col = new double[sm.ylabels.length];
                                            for (int itI = 0; itI < sm.ylabels.length; itI++) {
                                                col[itI] = sm.data[itI][itJ];
                                            }
                                            if (uniqueCols.contains(col)) {
                                                duplicateCols += 1;
                                            }
                                            if (uniqueColsLabels.contains(colLabel)) {
                                                duplicateColsLabels += 1;
                                            }
                                            uniqueRows.add(col);
                                            uniqueRowsLabels.add(colLabel);
                                        }

                                        if (duplicateRowsLabels > 0) {
                                            System.out.println("ERROR: Duplicate row labels in provided data matrix.\nNow exiting...");
                                            System.exit(1);
                                        }
                                        if (duplicateColsLabels > 0) {
                                            System.out.println("ERROR: Duplicate column labels in provided data matrix.\nNow exiting...");
                                            System.exit(1);
                                        }
                                        if (duplicateRows > 0) {
                                            System.out.println("WARNING: Duplicate row data in provided data matrix.");
                                        }
                                        if (duplicateCols > 0) {
                                            System.out.println("WARNING: Duplicate column data in provided data matrix.");
                                        }


                                    } catch (Exception e) {
                                        System.out.println("No file found " + f + " or the file is not in the accepted format.\nPlease refer to the example input file we have provided.\nExiting now ...");
                                        e.printStackTrace();
                                        System.exit(1);
                                    }
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("crit")) {
                                try {
                                    String tmp_criterion = param_val;
                                    criterion_index = StringUtil.getFirstEqualsIndex(MINER_STATIC.CRIT_LABELS, tmp_criterion);
                                    num_criterion = tmp_criterion.split("_").length;
                                    criterion = "";
                                    ArrayList<String> possible_crits = new ArrayList<String>();
                                    ArrayList<String> possible_crit_combos = new ArrayList<String>();
                                    for (int i = 0; i < MINER_STATIC.CRIT_LABELS.length; i++) {
                                        String[] cs = MINER_STATIC.CRIT_LABELS[i].split("_");
                                        possible_crit_combos.add(MINER_STATIC.CRIT_LABELS[i].toUpperCase());
                                        for (int j = 0; j < cs.length; j++) {
                                            possible_crits.add(cs[j].toUpperCase());
                                        }
                                    }

                                    String[] criterion_split = tmp_criterion.split("_");
                                    String crit = "";
                                    ArrayList<String> accepted_crits = new ArrayList<String>();
                                    int length = criterion_split.length;
                                    System.out.println("init criterion_split " + length);
                                    for (int it = 0; it < length; it++) {
                                        crit = criterion_split[it];
                                        if (!possible_crits.contains(crit.toUpperCase())) {
                                            System.out.println(crit);
                                            System.out.println("ERROR: Unsupported criterion specified!\nExiting now ...");
                                            System.exit(1);
                                        }
                                        if (!crit.equalsIgnoreCase("")) {
                                            accepted_crits.add(crit.toUpperCase());
                                            if (crit.toLowerCase().indexOf("nonull") != -1)
                                                noNull = true;
                                        }
                                    }

                                    crit_list = accepted_crits.toArray(new String[0]);

                                    List<List<String>> crit_permutations = generatePerm(accepted_crits);
                                    for (List<String> crit_permutation : crit_permutations) {
                                        ArrayList<String> crit_permutation_ls = (ArrayList<String>) crit_permutation;
                                        String crit_permutation_string = StringUtil.join("_", crit_permutation_ls);
                                        crit_permutation_string = crit_permutation_string.substring(0, crit_permutation_string.length() - 1);
                                        System.out.println(crit_permutation_string);
                                        if (possible_crit_combos.contains(crit_permutation_string)) {
                                            criterion = crit_permutation_string;
                                        }
                                    }
                                    if (criterion.equalsIgnoreCase("")) {
                                        System.out.println("ERROR: Criterion is invalid. Please check the input.\nExiting now ...");
                                        System.exit(1);
                                    }
                                    System.out.println("init criterion " + criterion);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("precrit")) {
                                try {
                                    String tmp_criterion = param_val;
                                    precriterion_index = StringUtil.getFirstEqualsIndex(MINER_STATIC.CRIT_LABELS, tmp_criterion);
                                    num_precriterion = tmp_criterion.split("_").length;
                                    precriterion = null;
                                    ArrayList<String> possible_crits = new ArrayList<String>();
                                    ArrayList<String> possible_crit_combos = new ArrayList<String>();
                                    for (int i = 0; i < MINER_STATIC.CRIT_LABELS.length; i++) {
                                        String[] cs = MINER_STATIC.CRIT_LABELS[i].split("_");
                                        possible_crit_combos.add(MINER_STATIC.CRIT_LABELS[i].toUpperCase());
                                        for (int j = 0; j < cs.length; j++) {
                                            possible_crits.add(cs[j].toUpperCase());
                                        }
                                    }

                                    String[] criterion_split = tmp_criterion.split("_");
                                    String crit = "";
                                    ArrayList<String> accepted_crits = new ArrayList<String>();
                                    int length = criterion_split.length;
                                    System.out.println("init precriterion_split " + length);

                                    for (int it = 0; it < length; it++) {
                                        crit = criterion_split[it];
                                        if (!possible_crits.contains(crit.toUpperCase())) {
                                            System.out.println(crit);
                                            System.out.println("ERROR: Unsupported precriterion specified!\nExiting now ...");
                                            System.exit(1);
                                        }
                                        if (!crit.equalsIgnoreCase("")) {
                                            accepted_crits.add(crit.toUpperCase());
                                            if (crit.toLowerCase().indexOf("nonull") != -1)
                                                noNull = true;
                                        }
                                    }

                                    precrit_list = accepted_crits.toArray(new String[0]);
                                    List<List<String>> crit_permutations = generatePerm(accepted_crits);
                                    for (List<String> crit_permutation : crit_permutations) {
                                        ArrayList<String> crit_permutation_ls = (ArrayList<String>) crit_permutation;
                                        String crit_permutation_string = StringUtil.join("_", crit_permutation_ls);
                                        crit_permutation_string = crit_permutation_string.substring(0, crit_permutation_string.length() - 1);
                                        System.out.println(crit_permutation_string);
                                        if (possible_crit_combos.contains(crit_permutation_string)) {
                                            precriterion = crit_permutation_string;
                                        }
                                    }
                                    if (precriterion.equalsIgnoreCase("")) {
                                        System.out.println("ERROR: Precriterion is invalid. Please check the input.\nExiting now ...");
                                        System.exit(1);
                                    }
                                    System.out.println("init precriterion " + precriterion);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("iter")) {
                                try {
                                    iter = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("startiter")) {
                                try {
                                    startiter = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("startmethod")) {
                                try {
                                    if (param_val.equalsIgnoreCase("HCL"))
                                        start_method = param_val;
                                    else if (param_val.equalsIgnoreCase("RLE"))
                                        start_method = param_val;
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("rlestep")) {
                                try {
                                    rlestep = Double.parseDouble(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("rlemin")) {
                                try {

                                    rlemin = Double.parseDouble(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("cutperc")) {
                                try {
                                    cutpercent = Double.parseDouble(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("refine")) {
                                try {
                                    refine = StringUtil.isTrueorYes(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("localpath")) {
                                try {
                                    localpath = param_val; // will append cluster workspace path later
                                    String[] path_split = localpath.split("/");
                                    if (!(localpath.endsWith("/"))) {
                                        localpath += "/";
                                    }
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("abs")) {
                                try {
                                    absvect = param_val;
                                    if (absvect.contains("1")) {
                                        useAbs = 1;
                                    } else {
                                        useAbs = 0;
                                    }
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("frxn_sign")) {
                                try {
                                    String frxnbool = param_val;
                                    if (frxnbool.equalsIgnoreCase("True") ||
                                            frxnbool.equalsIgnoreCase("T")) {
                                        frxnsign_param = "T";
                                    } else if (frxnbool.equalsIgnoreCase("False") ||
                                            frxnbool.equalsIgnoreCase("F")) {
                                        frxnsign_param = "F";
                                    } else {
                                        System.out.println("ERROR: frxn_sign param value not recognized");
                                        System.exit(0);
                                    }
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("imin")) {
                                try {
                                    Imin = Integer.parseInt(param_val);
                                    Imin_named = true;
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("jmin")) {
                                try {
                                    Jmin = Integer.parseInt(param_val);
                                    Jmin_named = true;
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("imax")) {
                                try {
                                    Imax = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("jmax")) {
                                try {
                                    Jmax = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("iminstarts")) {
                                try {
                                    Imin_start = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("jminstarts")) {
                                try {
                                    Jmin_start = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("imaxstarts")) {
                                try {
                                    Imax_start = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("jmaxstarts")) {
                                try {
                                    Jmax_start = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("sizeprecritgene")) {
                                try {
                                    size_precrit_gene = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("sizeprecritexp")) {
                                try {
                                    size_precrit_exp = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("precritgeneperc")) {
                                try {
                                    precrit_gene_perc = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("precritexpperc")) {
                                try {
                                    precrit_exp_perc = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("maxjobs")) {
                                try {
                                    max_jobs = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("defaultwalltime")) {
                                try {
                                    default_walltime = "" + Integer.parseInt(param_val) + ":00:00";
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("maxwalltime")) {
                                try {
                                    max_walltime = "" + Integer.parseInt(param_val) + ":00:00";
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("nsamp")) {
                                try {
                                    nsamp = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("maxnulljobs")) {
                                try {
                                    maxnulljobs = Integer.parseInt(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("mempercpu")) {
                                try {
                                    mem_per_cpu = Double.parseDouble(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("nullmempercpu")) {
                                try {
                                    null_mem_per_cpu = Double.parseDouble(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("hclmetric")) {
                                String test = param_val.toLowerCase();
                                int index = StringUtil.getFirstEqualsIndex(MINER_STATIC.HCL_DMETHODS, test);
                                if (index != -1) {
                                    try {
                                        hclmetric = param_val;
                                    } catch (Exception e) {
                                        e.printStackTrace();
                                    }
                                } else {
                                    System.out.println("invalid HCL distance method given " + param_val);
                                }
                            } else if (param_key.equalsIgnoreCase("hcllink")) {
                                String test = param_val.toLowerCase();
                                int index = StringUtil.getFirstEqualsIndex(MINER_STATIC.HCL_LINKMETHODS, test);
                                if (index != -1) {
                                    try {
                                        hcllink = param_val;
                                    } catch (Exception e) {
                                        e.printStackTrace();
                                    }
                                } else {
                                    System.out.println("invalid HCL linkage method given " + param_val);
                                }
                            } else if (param_key.equalsIgnoreCase("runmode")) {
                                try {
                                    runmode = param_val;
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("pseudo")) {
                                pseudoSet = true;
                            } else if (param_key.equalsIgnoreCase("log")) {
                                try {
                                    useLog = StringUtil.isTrueorYes(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("exclude")) {
                                try {
                                    exclude = StringUtil.isTrueorYes(param_val);
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("runminer_param")) {
                                try {
                                    final String f = param_val;
                                    prm = new Parameters(f, true);
                                    prm_in_path = f;
                                    prm_path = f + "_run.txt";
                                } catch (Exception e) {
                                    System.out.println("ERROR: Path to runminer template parameter file: " + param_val + " is broken. Exiting now ...");
                                    e.printStackTrace();
                                    System.exit(1);
                                }
                            } else if (param_key.equalsIgnoreCase("feat")) {
                                try {
                                    if (!doesFileExist(param_val)) {
                                        System.out.println("ERROR: The path provided to the feat data matrix file is invalid and no such file exists.\nExiting now ...");
                                        System.exit(1);
                                    }
                                    feat_file = param_val;
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("TF")) {
                                try {
                                    if (!doesFileExist(param_val)) {
                                        System.out.println("ERROR: The path provided to the TF data matrix file is invalid and no such file exists.\nExiting now ...");
                                        System.exit(1);
                                    }
                                    TF_file = param_val;
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("inter")) {
                                try {
                                    if (!doesFileExist(param_val)) {
                                        System.out.println("ERROR: The path provided to the inter data matrix file is invalid and no such file exists.\nExiting now ...");
                                        System.exit(1);
                                    }
                                    inter_file = param_val;
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            } else if (param_key.equalsIgnoreCase("workspace")) {
                                try {
                                    clusterWorkspace = param_val;
                                } catch (Exception e) {
                                    e.printStackTrace();
                                }
                            }
                        }
                        count++;
                    }
                }
                bf.close();

            } catch (Exception e) {
                e.printStackTrace();
            }
        }

        // ensure the null bounds specified are valid and are not larger than the bounds of the input data matrix (primary data layer)
        int[] row_col = new int[0];

        try {
            if (filename != null) {
                row_col = setParameters(filename);
            } else {
                System.out.println("ERROR: No valid parameter file provided.");
                System.exit(1);
            }
        } catch (IOException e) {
            e.printStackTrace();
        }
        int num_row = row_col[0];
        int num_col = row_col[1];
        if (num_row < Imax) {
            System.out.println("WARNING: IMAX were changed from the specified values.");
            Imax = num_row;
        }
        if (num_col < Jmax) {
            System.out.println("WARNING: JMAX were changed from the specified values.");
            Jmax = num_col;
        }
        //naming of null distribution and starting point files
        nullprefix = basename + "_nulls_abs" + StringUtil.replace(absvect, ",", "") + "_g" + Imin + "_" + Imax + "_e" + Jmin + "_" + Jmax + "_n" + nsamp + "_";
        Parameters.warnSmallest(Imin, Jmin, criterion, precriterion);
        if (!noNull)
            checkTablePrefix(nullprefix, filename, criterion, startlevel, stoplevel);
        startfileprefix = basename + "_STARTS_abs" + useAbs + "_I" + Imin_start + "_" + Imax_start + "_J" + Jmin_start + "_" + Jmax_start + "_RC";

        // Set local directory path and specify path for RunMiner parameter file example.
        localpath += clusterWorkspace + '/';
        if (!doesFileExist(localpath)) {
            System.out.println("ERROR: The localpath/workspace you specified does not exist. MAK will NOT automatically make these directories.\nExiting now ...");
            System.exit(1);
        }


        // Ensure that if TF, feat, or interaction files are provided in the parameter file, that they are also specified in the criteria and visa versa.
        String lev1_outdir = "level1.1/";

        if (criterion.indexOf("MAXTF") != -1) {
            if (TF_file == null) {
                System.out.println("TF based criterion specified, but no TF rank file provided! Now exiting");
                System.exit(1);
            } else {
                R_TF_data = localpath + lev1_outdir + "TF.R";
            }
        }

        if (criterion.indexOf("FEAT") != -1) {
            if (feat_file == null) {
                System.out.println("feat based criterion specified, but no feat input file provided! Now exiting");
                System.exit(1);
            } else {
                R_feat_data = localpath + lev1_outdir + "feat.R";
            }
        }

        if (criterion.indexOf("INTER") != -1) {
            if (inter_file == null) {
                System.out.println("inter based criterion specified, but no inter input file provided! Now exiting");
                System.exit(1);
            } else {
                R_inter_data = localpath + lev1_outdir + "inter.R";
            }
        }

        if (TF_file != null) {
            if (criterion.indexOf("MAXTF") == -1) {
                System.out.println("TF rank file provided, but TF criterion not specified! Now exiting");
                System.exit(1);
            }
        }

        if (feat_file != null) {
            if (criterion.indexOf("FEAT") == -1) {
                System.out.println("feat input file provided, but feat criterion not specified! Now exiting");
                System.exit(1);
            }
        }

        if (inter_file != null) {
            if (criterion.indexOf("INTER") == -1) {
                System.out.println("inter input file provided, but inter criterion not specified! Now exiting");
                System.exit(1);
            }
        }

        // Ensure that starting point file and the number of starting points is correctly set.
        if (startlevel > 6) {
            startoutfile = localpath + "level6.1/" + basename + "_STARTS_abs" + useAbs + "_I" + Imin_start + "_" + Imax_start + "_J" + Jmin_start + "_" + Jmax_start + "_RC.txt";
            startfileprefix = basename + "_STARTS_abs" + useAbs + "_I" + Imin_start + "_" + Imax_start + "_J" + Jmin_start + "_" + Jmax_start + "_RC";

            String wcl = "";
            wcl += "wc -l " + startoutfile + " &> " + localpath + "level6.0/" + "wcl.txt";
            System.out.println(wcl);
            String wcl_file = "wcl.sh";

            if (!doesFileExist("level6.0/")) {
                System.out.println("ERROR: The directory Level6.0 was never build but the pipeline is being run from a level past level 6. Please manually build this level 6 in the workspace directory and call it \"level6.0/\".\nExiting now ...");
                System.exit(1);
            }

            runCmd(wcl, "level6.0/", wcl_file);

            // check whether startfile has correct name and path
            try {
                String[] fileList = returnNulls(localpath + "level6.0/" + "wcl.txt", 1);
                this.num_start_points = Integer.parseInt((fileList[0].split("\\s+"))[0]);
                System.out.println("NUMBER OF START POINTS: " + num_start_points);
            } catch (Exception e) {
                e.printStackTrace();
            }
        }

        // Ensure that refinement starting point file and the number of starting points is correctly set.
        if (startlevel >= 15 && stoplevel < 21 && refine) {
            num_str_pt_refine = 0;
            String lmm_results = "level14.1/";

            if (!doesFileExist(localpath + lmm_results + "refinement_input.txt")) {
                System.out.println("ERROR: The path provided to the refinement starting points file is invalid and no such file exists.\nExiting now ...");
                System.exit(1);
            }

            FileReader file_to_read = null;
            try {
                file_to_read = new FileReader(localpath + lmm_results + "refinement_input.txt");
            } catch (FileNotFoundException e) {
                e.printStackTrace();
            }
            BufferedReader bf = new BufferedReader(file_to_read);

            String aLine = null;
            int count = 0;
            try {
                while ((aLine = bf.readLine()) != null) {
                    count++;
                }
            } catch (IOException e) {
                e.printStackTrace();
            }
            num_str_pt_refine = count;
            refinement_starting_points = localpath + lmm_results + "refinement_input.txt";
            refinement_prefix = "refinement_input";
        }


        if (account == null || partition == null) {
            System.out.println("ERROR: account and/or partition parameters are null. Account: " + account + "\taerver:" + partition);
        }
    }

    /**
     * @param levelnumber
     */
    private static void printLevelLabels(int levelnumber) {
        System.out.println(labels[levelnumber]);
    }

    /**
     * Writes a command into a script, runs the script and waits for it, like runCmd, and
     * returns its exit status. What the script prints goes to the file beside it whose name
     * is that of the script and ".out".
     *
     * @param cmd
     * @param scriptbox
     * @param scriptname
     * @return the exit status of the script, or -1 when it could not be run
     */
    private int runCmdStatus(String cmd, String scriptbox, String scriptname) {

        TextFile.write(cmd, scriptbox + scriptname);
        Process p = null;

        try {
            ProcessBuilder pb = new ProcessBuilder("bash", scriptbox + scriptname);
            pb.redirectErrorStream(true);
            pb.redirectOutput(new File(scriptbox + scriptname + ".out"));
            p = pb.start();
            return p.waitFor();
        } catch (Exception ex) {
            if (p != null) p.destroy();
            System.out.println(ex);
            return -1;
        }
    }

    /**
     * @param cmd
     * @param scriptbox
     * @param scriptname
     */
    private void runCmd(String cmd, String scriptbox, String scriptname) {

        TextFile.write(cmd, scriptbox + scriptname);
        Process p = null;

        try {
            p = Runtime.getRuntime().exec("bash " + scriptbox + scriptname + " &> " + scriptbox + scriptname + ".out");
            p.waitFor();
        } catch (Exception ex) {
            if (p != null) p.destroy();
            System.out.println(ex);
        }
    }

    /**
     * @param original
     * @return
     */
    public List<List<String>> generatePerm(ArrayList<String> original) {
        if (original.size() == 0) {
            List<List<String>> result = new ArrayList<List<String>>();
            result.add(new ArrayList<String>());
            return result;
        }
        String firstElement = original.remove(0);
        List<List<String>> returnValue = new ArrayList<List<String>>();
        List<List<String>> permutations = generatePerm(original);
        for (List<String> smallerPermutated : permutations) {
            for (int index = 0; index <= smallerPermutated.size(); index++) {
                List<String> temp = new ArrayList<String>(smallerPermutated);
                temp.add(index, firstElement);
                returnValue.add(temp);
            }
        }
        return returnValue;
    }

    /**
     * @param cmd
     */
    private void runCmd(String cmd) {

        Process p = null;

        try {
            p = Runtime.getRuntime().exec(cmd);
            p.waitFor();

        } catch (Exception ex) {
            if (p != null) p.destroy();
            System.out.println(ex);
        }
    }

    /**
     * @param filesPath
     * @return
     * @throws java.io.IOException
     */
    int readLines(String filesPath) throws IOException {
        FileReader file_to_read = new FileReader(filesPath);
        BufferedReader bf = new BufferedReader(file_to_read);

        String aLine;
        int numberOfLines = 0;

        while ((aLine = bf.readLine()) != null) {
            numberOfLines++;
        }
        bf.close();
        return numberOfLines;
    }

    /**
     * @param filesPath
     * @return
     * @throws java.io.IOException
     */
    int[] setParameters(String filesPath) throws IOException {
        System.out.println(filesPath);
        if (!doesFileExist(filesPath)) {
            System.out.println("ERROR: No such file: " + filesPath);
            System.exit(1);
        }

        FileReader file_to_read = new FileReader(filesPath);
        BufferedReader bf = new BufferedReader(file_to_read);

        String aLine;
        int numberOfLines = 0;

        int num_col = 0;
        while ((aLine = bf.readLine()) != null) {
            numberOfLines++;
            num_col = aLine.split("\t").length;
        }
        bf.close();
        int[] row_col = new int[2];
        row_col[0] = numberOfLines - 1;
        row_col[1] = num_col - 1;
        return row_col;
    }

    /**
     * @param filePath
     * @param fileLength
     * @return
     * @throws java.io.IOException
     */
    String[] returnNulls(String filePath, int fileLength) throws IOException {
        FileReader fr = new FileReader(filePath);
        BufferedReader textReader = new BufferedReader(fr);

        int numberOfLines = fileLength;
        String[] textData = new String[numberOfLines];

        int i;

        for (i = 0; i < numberOfLines; i++) {
            textData[i] = textReader.readLine();
        }
        textReader.close();
        return textData;
    }


    /**
     * @param taskfile
     * @param scriptbox
     * @param walltime
     * @param constraint
     * @param ntasks
     * @param mempercpu
     * @param twoCoresPerTask
     * @throws IOException
     */
    private void run_ht_helper(String taskfile, String scriptbox, String walltime, String constraint, int ntasks,
                               double mempercpu, boolean twoCoresPerTask, int setLevel) throws IOException {
        String sl_header = "";

        sl_header += "#!/bin/bash\n" +
                "#SBATCH --partition=" + partition + "\n" +
                "#SBATCH --account=" + account + "\n";

        if (mempercpu > 11) {
            sl_header += "#SBATCH --ntasks-per-node=1\n";
            sl_header += "#SBATCH --mem=" + (int) (mempercpu * 1000.0) + "M\n";
        } else {
            sl_header += "#SBATCH --cpus-per-task=1\n";
            sl_header += "#SBATCH --mem-per-cpu=" + (int) (mempercpu * 1000.0) + "M\n";
        }
        sl_header += "#SBATCH --time=" + walltime + "\n" +
                "#SBATCH --ntasks=" + ntasks + "\n" +
                "#SBATCH --output=MAKflow_" + setLevel + "_%j.out\n";

        if (!qos.equals(""))
            sl_header += "#SBATCH --qos=" + qos + "" + "\n";
        if (constraint != null)
            sl_header += "#SBATCH --constraint=" + constraint + "\n";

        String loc_dir_1 = localpath + scriptbox + "/sl_script/";
        System.out.println(loc_dir_1);
        createFile(loc_dir_1);

        String node_task = "";
        if (twoCoresPerTask) {
            node_task = sl_header + "ht_helper.sh -v  -t " + taskfile + " -n 2";
        } else {
            node_task = sl_header + "ht_helper.sh -v  -t " + taskfile + " -n 1";
        }

        String node_task_shell = loc_dir_1 + "slurm_script.sl";
        String task_shell_out = loc_dir_1 + "slurm_script.out";
        TextFile.write(node_task, node_task_shell);

        String run_sbatch = "";
        run_sbatch += "sbatch " + node_task_shell + " > " + task_shell_out;
        String sbatch_shell = "execute_sbatch.sh";
        runCmd(run_sbatch, scriptbox, sbatch_shell);

        String slurm_id = "";
        FileReader file_to_read = new FileReader(task_shell_out);
        BufferedReader bf = new BufferedReader(file_to_read);

        String aLine = null;
        while ((aLine = bf.readLine()) != null) {
            if (aLine.toLowerCase().startsWith("submitted")) {
                slurm_id = aLine.split(" ")[3];
            } else {
                System.out.println("ERROR: SBATCH SUBMISSION FAILED");
                System.exit(1);
            }
        }
        bf.close();

        checkSLURMJobIsCompleted(slurm_id, scriptbox);
    }

    /**
     * @param slurm_id
     * @param scriptbox
     * @throws java.io.IOException
     */
    private void checkSLURMJobIsCompleted(String slurm_id, String scriptbox) throws IOException {
        String squeue_file = scriptbox + "squeue.txt";
        long lastTime = System.currentTimeMillis();
        boolean jobIsRunning = true;
        boolean priorCheckReport = true;
        while (jobIsRunning || priorCheckReport) {
            if (System.currentTimeMillis() - lastTime >= period) {
                lastTime = System.currentTimeMillis();
                String run_squeue = "";
                run_squeue += "squeue | grep '" + partition + "' | awk '{print $1}' > " + squeue_file;
                String squeue_shell = "execute_sbatch.sh";
                runCmd(run_squeue, scriptbox, squeue_shell);

                boolean tmp_flag = false;

                FileReader file_to_read = new FileReader(squeue_file);
                BufferedReader bf = new BufferedReader(file_to_read);
                String aLine = null;

                while ((aLine = bf.readLine()) != null) {
                    if (aLine.trim().equalsIgnoreCase(slurm_id)) {
                        tmp_flag = true;
                    }
                }
                bf.close();
                System.out.println("priorCheckReport " + priorCheckReport + "\tjobIsRunning " + jobIsRunning);
                System.out.println("time " + lastTime);
                priorCheckReport = jobIsRunning;
                jobIsRunning = tmp_flag;
            }
        }
    }

    long fileLen(File f) {
        long length = f.length();
        return length;
    }

    /**
     * Sets the paths of the null tables, and of the data that goes with them, in the parameters of
     * the miner runs. Levels 7 and 15 both call it, so the two cannot name different tables. A table
     * is named after its component: SPEARMAN takes SPEARMAN_median_full.txt and
     * SPEARMAN_halfIQR_full.txt (scaleTable). A nonull component gets no table. The tables of MAXTF, feat and inter
     * go with their data files, also for featnonull and internonull. The flow ends when a table is
     * missing. All paths are emptied first, but for the tables of the mean when USE_MEAN is true.
     *
     * @param prm
     * @param criterion  label of the criterion; the components are divided by "_"
     * @param tables     start of the file names of the tables, with the directory
     * @param TF_file    or null
     * @param feat_file  or null
     * @param inter_file or null
     */
    static void setNullPaths(Parameters prm, String criterion, String tables, String TF_file, String feat_file, String inter_file) {
        String[] t = {"", ""};
        prm.MEANTF_PATH = prm.SDTF_PATH = prm.TFTARGETMAP_PATH = "";
        prm.MEANFEAT_PATH = prm.SDFEAT_PATH = prm.FEAT_DATA_PATH = "";
        prm.MEANINTERACT_PATH = prm.SDINTERACT_PATH = prm.INTERACT_DATA_PATH = "";
        //the mean of a run with USE_MEAN is no word of the criterion, and the levels before make no
        //table of it, so the template names its tables and keeps them
        for (String component : CALIBRATED)
            if (!prm.USE_MEAN || !MEANS.contains(component))
                setNullPaths(prm, component, t);

        if (TF_file != null) {
            t = nullTables(tables, "MAXTF");
            prm.MEANTF_PATH = t[0];
            prm.SDTF_PATH = t[1];
            prm.TFTARGETMAP_PATH = TF_file;
        }
        if (feat_file != null) {
            t = nullTables(tables, "FEAT");
            prm.MEANFEAT_PATH = t[0];
            prm.SDFEAT_PATH = t[1];
            prm.FEAT_DATA_PATH = feat_file;
        }
        if (inter_file != null) {
            t = nullTables(tables, "INTER");
            prm.MEANINTERACT_PATH = t[0];
            prm.SDINTERACT_PATH = t[1];
            prm.INTERACT_DATA_PATH = inter_file;
        }

        String[] parts = criterion.toUpperCase().split("_");
        for (int i = 0; i < parts.length; i++) {
            //a nonull component is one word, as in MSECnonull, or two, as in SPEARMAN_nonull
            boolean nonull = i + 1 < parts.length && parts[i + 1].equals("NONULL");
            if (!nonull && Arrays.asList(CALIBRATED).contains(parts[i]))
                setNullPaths(prm, parts[i], nullTables(tables, parts[i]));
        }
        templateTables(prm, tables, criterion);
    }

    /**
     * Leaves NULL_IMIN and NULL_JMIN out of the parameters of the miner runs when one of their null tables is
     * that of the template: the mean with USE_MEAN, and in the older variants, which use this too, every
     * component that they make no path for. Such a table can start at other sizes than those of the flow, and
     * the two parameters count for all tables. The names of the tables of the flow give their sizes.
     *
     * @param prm      with the paths of the tables and IMIN and JMIN set
     * @param tables   start of the file names of the tables of the flow, with the directory
     * @param criteria the labels of the criterion and the preliminary criterion; one can be null
     */
    static void templateTables(Parameters prm, String tables, String... criteria) {
        List<String> words = new ArrayList<String>();
        for (String c : criteria)
            if (c != null)
                words.addAll(Arrays.asList(c.toUpperCase().split("_")));
        String[][] left = {{"MEAN", prm.MEANMEAN_PATH, prm.SDMEAN_PATH}, {"MEDRMEAN", prm.MEANRMEAN_PATH, prm.SDRMEAN_PATH}, {"MEDCMEAN", prm.MEANCMEAN_PATH, prm.SDCMEAN_PATH},
                {"MADR", prm.MEANMADR_PATH, prm.SDMADR_PATH},
                {"LARS", prm.MEANLARS_PATH, prm.SDLARS_PATH}, {"LARSRE", prm.MEANLARSRE_PATH, prm.SDLARSRE_PATH}, {"LARSCE", prm.MEANLARSCE_PATH, prm.SDLARSCE_PATH},
                {"COR", prm.MEANCOR_PATH, prm.SDCOR_PATH}, {"CORR", prm.MEANCORR_PATH, prm.SDCORR_PATH}, {"CORC", prm.MEANCORC_PATH, prm.SDCORC_PATH},
                {"EUC", prm.MEANEUC_PATH, prm.SDEUC_PATH}, {"EUCR", prm.MEANEUCR_PATH, prm.SDEUCR_PATH}, {"EUCC", prm.MEANEUCC_PATH, prm.SDEUCC_PATH},
                {"SPEARMAN", prm.MEANSPEAR_PATH, prm.SDSPEAR_PATH}, {"SPEARMANR", prm.MEANSPEARR_PATH, prm.SDSPEARR_PATH}, {"SPEARMANC", prm.MEANSPEARC_PATH, prm.SDSPEARC_PATH},
                {"BINARY", prm.MEANBINARY_PATH, prm.SDBINARY_PATH}, {"BINARYR", prm.MEANBINARYR_PATH, prm.SDBINARYR_PATH}, {"BINARYC", prm.MEANBINARYC_PATH, prm.SDBINARYC_PATH}};
        for (String[] component : left)
            for (int i = 1; i < 3; i++) {
                String path = component[i];
                if (path == null || path.length() == 0 || path.startsWith(tables) || !(words.contains(component[0]) || prm.USE_MEAN && MEANS.contains(component[0])))
                    continue;
                prm.NULL_IMIN = prm.NULL_JMIN = -1;
                if (NullSizes.inName(path) == null)
                    System.out.println("WARNING: the name of the null table " + path + " of the template does not give its block sizes, so a search that uses it reads it from imin = " + prm.IMIN +
                            " genes and jmin = " + prm.JMIN + " experiments on. If it starts at other sizes, please put them into its name, as in _g2_200_e2_100_");
            }
    }

    /**
     * Ends the flow when a search would read a two-way null table whose name does not give its block sizes,
     * and the parameter file of the flow leaves imin or jmin out: nothing then says where the table starts.
     * The tables that count are those that the search itself reads (ObtainNullValues.tableOf). The older
     * variants use this too. The tables with one column are never those of the template.
     *
     * @param prm      with the paths of the tables set
     * @param imin     true when the parameter file of the flow names imin
     * @param jmin     the same for jmin
     * @param criteria the labels of the criterion and, after it, the preliminary criterion, which can be null
     */
    static void requireFirstSizes(Parameters prm, boolean imin, boolean jmin, String... criteria) {
        if (imin && jmin)
            return;
        String missing = imin ? "jmin" : jmin ? "imin" : "imin and jmin";
        boolean mean = prm.USE_MEAN;
        for (String c : criteria) {
            int label = c == null ? 0 : StringUtil.getFirstEqualsIndexIgnoreCase(MINER_STATIC.CRIT_LABELS, c) + 1;
            if (label == 0)
                continue;
            Criterion crit = new Criterion(label, mean, prm.WEIGH_EXPR, prm.USE_ABS_AR, Criterion.labelHasTF(label), false);
            //a mean in the criterion counts for the preliminary one as well (Miner), and not the other way round
            mean = crit.usemean;
            for (int component = ObtainNullValues.MEAN; component <= ObtainNullValues.BINARY; component++) {
                String[] t = crit.neednull[component] ? ObtainNullValues.tableOf(prm, crit, component) : null;
                for (int i = 1; t != null && i < 5; i += 2)
                    if (t[i + 1] != null && t[i + 1].length() > 0 && NullSizes.inName(t[i + 1]) == null) {
                        System.out.println("ERROR: the name of the null table " + t[i] + " = " + t[i + 1] + " of the template does not give its block sizes, and the MAKflow parameter file does not give " + missing +
                                ", so nothing says where the table starts. Please put the sizes into its name, as in _g2_200_e2_100_, or set imin and jmin to where the table starts.\nExiting now...");
                        System.exit(1);
                    }
            }
        }
    }

    /**
     * The runs of level 8 or 16, in all four variants: the names, without "__parameters.txt", of the parameter
     * files that level 7 or 15 wrote into dir for the starts. Says in one line how many starts have none and
     * why, and ends the flow when no start has one. prefix is the OUTPREFIX of level 7 or 15.
     */
    static List<String> runs(String dir, String prefix, String starts, String criterion, int seed, int imin, int jmin) {
        List<String> runs = new ArrayList<String>();
        int size = 0, small = 0;
        //as CreateParamSet does
        imin = Parameters.smallest(imin);
        jmin = Parameters.smallest(jmin);
        try {
            ValueBlockList blocks = ValueBlockListMethods.readAny(starts);
            for (size = 0; size < blocks.size(); size++) {
                ValueBlock block = (ValueBlock) blocks.get(size);
                String run = prefix + "_" + new File(starts).getName().replaceFirst("\\.[^.]*$", "") + "_" + size + "__" + criterion.toUpperCase() + "__AG_" + seed;
                if (new File(dir + run + "__parameters.txt").exists())
                    runs.add(run);
                else if (block.genes.length < imin || block.exps.length < jmin)
                    small++;
            }
        } catch (Exception e) {
            e.printStackTrace();
        }
        int skipped = size - runs.size();
        if (skipped > 0 || size == 0)
            System.out.println((runs.isEmpty() ? "ERROR: there is nothing to search: " : "WARNING: ") + skipped + " of the " + size + " starts of " + starts + " are skipped, because they have no parameter file in " + dir + ". " +
                    small + " of them have fewer than " + imin + " genes or " + jmin + " experiments (imin and jmin)" + (small < skipped ? "; for the others, please run the level before this one again" : ""));
        if (runs.isEmpty())
            System.exit(1);
        return runs;
    }

    /** The part of the runs with a parameter file that are finished, for level 10; 0 when there is no such file. */
    static double finished(int results, String dir, String start, String criterion, int seed) {
        int made = parameterFiles(dir, start, criterion, seed).length;
        return made == 0 ? 0 : (double) results / made;
    }

    /** The names of the parameter files of this run in dir, in the order of their starts. start is the name up to the number. */
    private static String[] parameterFiles(String dir, String start, String criterion, int seed) {
        String end = "__" + criterion.toUpperCase() + "__AG_" + seed + "__parameters.txt";
        String[] made = new File(dir).list((d, name) -> name.matches(Pattern.quote(start) + "\\d{1,9}" + Pattern.quote(end)));
        if (made == null)
            return new String[0];
        Arrays.sort(made, Comparator.comparingInt(name -> Integer.parseInt(name.substring(start.length(), name.length() - end.length()))));
        return made;
    }

    /**
     * Copies the first parameter file that there is to the file to, or into it when it ends in a slash, as the
     * example of levels 14, 18 and 20. Start 0 can have none (issue 255). Copies nothing when there is no file.
     */
    static void copyExample(String dir, String start, String criterion, int seed, String to) {
        String[] made = parameterFiles(dir, start, criterion, seed);
        if (made.length > 0)
            try {
                Files.copy(new File(dir + made[0]).toPath(), new File(to.endsWith("/") ? to + made[0] : to).toPath(), StandardCopyOption.REPLACE_EXISTING);
            } catch (IOException e) {
                e.printStackTrace();
            }
    }

    /**
     * The smoothed scale table of one component: the one with halfIQR in its name, or an old one
     * with 0.5IQR where there is no new one. The older variants of MAKflow use this too. Where both
     * are in one place nothing says which belongs to the median table, so the flow ends. It also ends
     * when the name of the table does not say which scale it holds (NullScale): every miner run would
     * refuse the table.
     *
     * Where there is neither, it ends with its own message when there is one for other block sizes (checkSizes).
     *
     * @param start the path up to the label of the component
     * @return the path; that of the new name when there is neither
     */
    static String scaleTable(String start) {
        String half = start + "_" + NullScale.HALF + "_full.txt", full = start + "_" + NullScale.FULL + "_full.txt";
        boolean old = new File(full).exists();
        if (old && new File(half).exists()) {
            System.out.println("ERROR: There are two scale tables for one component: " + half + " with half the interquartile range, and " + full +
                    " with the full one. Please keep only the one that was made with the median table beside them.\nExiting now...");
            System.exit(1);
        }
        String table = old ? full : half;
        if (!new File(table).exists())
            checkSizes(start + "_", false, new File(start).getAbsoluteFile().getParent() + "/");
        else
            try {
                NullScale.isFull(table);
            } catch (IllegalArgumentException e) {
                System.out.println("ERROR: No miner run can use the scale table " + table + ", because " + e.getMessage() +
                        ". Please use a data file with neither " + NullScale.HALF + " nor " + NullScale.FULL + " in its name, and null tables named after it.\nExiting now...");
                System.exit(1);
            }
        return table;
    }

    /**
     * Ends the flow before any null run when the start of the names of the null tables, which begins
     * with the name of the data file, holds halfIQR or 0.5IQR: such a word in its name says which scale
     * a table holds. The older variants use this too. A flow that neither makes nor runs null tasks
     * (levels 2 and 3), or whose criterion is all nonull, goes on.
     *
     * @param nullprefix
     * @param data       the data file
     * @param criterion
     * @param start      the first level of the flow
     * @param stop       its last level, 0 for all
     */
    static void checkTablePrefix(String nullprefix, String data, String criterion, double start, double stop) {
        String word = NullScale.wordIn(nullprefix);
        if (word == null || start > 3 || stop != 0 && stop < 2)
            return;
        boolean calibrated = false;
        String[] parts = criterion.toLowerCase(Locale.ROOT).split("_");
        //a nonull component is one word or two, as in setNullPaths; noninvert is no component
        for (int i = 0; i < parts.length; i++)
            calibrated |= !parts[i].contains("nonull") && !parts[i].equals("noninvert") && !(i + 1 < parts.length && parts[i + 1].equals("nonull"));
        if (!calibrated)
            return;
        System.out.println("ERROR: The names of the null tables of this run would start with " + nullprefix + ", which holds " + word +
                ". This word in the name of a table says which scale the table holds. Please rename the data file " + data +
                " so that its name has neither " + NullScale.HALF + " nor " + NullScale.FULL + ".\nExiting now...");
        System.exit(1);
    }

    /**
     * Ends the flow when its directories hold null tables with half the interquartile range and others
     * with the full one. That happens when null tasks are made again in the workspace of an earlier run: the
     * new tables have another name and no longer replace the old ones. InterPolateNulls and the
     * smoothing refuse such a directory, but the older variants, which use this too, do not look at how
     * these two end, and would go on with the averages of the earlier run. Before the smoothing they
     * give the directory of the smoothed tables too: a new table would replace the median table of the
     * earlier run there, and stand beside its scale table.
     *
     * @param start only the names that start with this are looked at
     * @param dirs
     */
    static void checkOneKind(String start, String... dirs) {
        String half = null, full = null;
        for (String dir : dirs) {
            String[] names = new File(dir).list();
            if (names == null)
                continue;
            Arrays.sort(names);
            for (String name : names) {
                //as in InterPolateNulls, a file without .txt is no table, such as a copy that was put aside
                if (!name.startsWith(start) || !name.endsWith(".txt"))
                    continue;
                //the word of the table stands before the seed, raw or full at the end: another can belong to the name of the data
                String[] parts = name.split("_");
                String word = parts.length < 2 ? "" : parts[parts.length - 2];
                if (word.equals(NullScale.HALF))
                    half = dir + name;
                else if (word.equals(NullScale.FULL))
                    full = dir + name;
            }
        }
        if (half == null || full == null)
            return;
        System.out.println("ERROR: There are scale tables of two kinds in " + String.join(" and ", dirs) + ", such as " + half + " with half the interquartile range and " + full +
                " with the full one. The two kinds are never used together. Please remove the tables that are not of this run, such as those of an earlier version of MAK.\nExiting now...");
        System.exit(1);
    }

    /**
     * Ends the flow when null tables of this data and these settings are there for other block sizes, and
     * those of this run are not: those of a run before imin or jmin was changed, or from before 3 became
     * their default (issue 223). The names of the tables hold the sizes, so such tables are never taken for
     * those of this run, but the messages about missing tables do not say what to do. The older variants
     * use this too.
     *
     * @param start the start of the names of the tables of this run; a directory before it does not count
     * @param all   true when every table of the directory is used, whatever its name: one of other sizes is then
     *              enough, also when nsamp, abs or the data differ as well (issue 245)
     * @param dir   ends in a slash
     */
    static void checkSizes(String start, boolean all, String dir) {
        String prefix = new File(start).getName(), like = NullSizes.without(prefix);
        String[] names = new File(dir).list();
        if (names == null || like == null)
            return;
        Arrays.sort(names);
        String other = null;
        boolean own = false;
        for (String name : names) {
            int[] sizes = name.endsWith(".txt") ? NullSizes.inName(name) : null;
            if (sizes == null)
                continue;
            if (all ? Arrays.equals(sizes, NullSizes.inName(prefix)) : name.startsWith(prefix)) {
                if (!all)
                    return;
                own = true;
            } else if (other == null && (all || NullSizes.without(name).startsWith(like)))
                other = name;
        }
        if (other != null && own) {
            System.out.println("ERROR: This level averages every table in " + dir + ", and there are null tables of other block sizes beside those for the sizes of this run (" + prefix + "): " + other +
                    ". Please move the tables of the other sizes out of this directory.\nExiting now...");
            System.exit(1);
        }
        if (other != null)
            otherSizes("there are some", dir + other, other, prefix);
    }

    /**
     * The same for the null tasks that level 2 of an earlier run wrote: they would make tables of other sizes.
     * Only the names after -out count, because the name of the data can hold sizes too.
     *
     * @param nullprefix
     * @param tasks the file with the calls of MakeNull
     */
    static void checkTaskSizes(String nullprefix, String tasks) {
        if (NullSizes.inName(nullprefix) == null || !new File(tasks).isFile())
            return;
        String[] words = String.join("\n", TextFile.readtoArray(tasks)).split("\\s+");
        for (int i = 1; i < words.length; i++) {
            String name = new File(words[i]).getName();
            if (words[i - 1].equals("-out") && NullSizes.inName(name) != null && !Arrays.equals(NullSizes.inName(name), NullSizes.inName(nullprefix)))
                otherSizes("the null tasks are", tasks + " with " + name, name, nullprefix);
        }
    }

    private static void otherSizes(String what, String where, String name, String prefix) {
        int[] now = NullSizes.inName(prefix), s = NullSizes.inName(name);
        System.out.println("ERROR: The null tables of this run are for " + now[0] + " to " + now[1] + " genes and " + now[2] + " to " + now[3] + " experiments, and " + what + " for " +
                s[0] + " to " + s[1] + " genes and " + s[2] + " to " + s[3] + " experiments: " + where + ". Without imin and jmin in the MAKflow parameter file both are " +
                MINER_STATIC.DEFAULT_MIN_BLOCK_SIZE + "; they were 2 in earlier versions. To go on with the tables that are there, please set imin = " + s[0] + ", imax = " + s[1] +
                ", jmin = " + s[2] + " and jmax = " + s[3] + (NullSizes.without(name).startsWith(NullSizes.without(prefix)) ? "" : ", and look at nsamp, abs and the data too, because the names differ in more than the sizes") + ". For the sizes of this run, please make new null tables from level 2 on, in a workspace without the others.\nExiting now...");
        System.exit(1);
    }

    /**
     * The paths of the median and the scale of one component. Ends the flow when a file is missing.
     *
     * @param tables
     * @param component
     * @return
     */
    private static String[] nullTables(String tables, String component) {
        String[] t = {tables + component + "_median_full.txt", scaleTable(tables + component)};
        if (!new File(t[0]).exists() || !new File(t[1]).exists()) {
            System.out.println("ERROR: The paths to the null files for the " + component + " criteria are incorrect. " +
                    "Please check that these null files exist in level5.1/\nExiting now...");
            System.exit(1);
        }
        return t;
    }

    /**
     * @param prm
     * @param component one of CALIBRATED
     * @param t         the paths of the median and the scale
     */
    private static void setNullPaths(Parameters prm, String component, String[] t) {
        switch (component) {
            case "MSE":
                prm.MEANMSE_PATH = t[0];
                prm.SDMSE_PATH = t[1];
                break;
            case "MSEC":
                prm.MEANMSEC_PATH = t[0];
                prm.SDMSEC_PATH = t[1];
                break;
            case "MSER":
                prm.MEANMSER_PATH = t[0];
                prm.SDMSER_PATH = t[1];
                break;
            case "MADR":
                prm.MEANMADR_PATH = t[0];
                prm.SDMADR_PATH = t[1];
                break;
            case "FEM":
                prm.MEANFEM_PATH = t[0];
                prm.SDFEM_PATH = t[1];
                break;
            case "FEMC":
                prm.MEANFEMC_PATH = t[0];
                prm.SDFEMC_PATH = t[1];
                break;
            case "FEMR":
                prm.MEANFEMR_PATH = t[0];
                prm.SDFEMR_PATH = t[1];
                break;
            case "LARS":
                prm.MEANLARS_PATH = t[0];
                prm.SDLARS_PATH = t[1];
                break;
            case "LARSCE":
                prm.MEANLARSCE_PATH = t[0];
                prm.SDLARSCE_PATH = t[1];
                break;
            case "LARSRE":
                prm.MEANLARSRE_PATH = t[0];
                prm.SDLARSRE_PATH = t[1];
                break;
            case "KENDALL":
                prm.MEANKEND_PATH = t[0];
                prm.SDKEND_PATH = t[1];
                break;
            case "KENDALLC":
                prm.MEANKENDC_PATH = t[0];
                prm.SDKENDC_PATH = t[1];
                break;
            case "KENDALLR":
                prm.MEANKENDR_PATH = t[0];
                prm.SDKENDR_PATH = t[1];
                break;
            case "COR":
                prm.MEANCOR_PATH = t[0];
                prm.SDCOR_PATH = t[1];
                break;
            case "CORC":
                prm.MEANCORC_PATH = t[0];
                prm.SDCORC_PATH = t[1];
                break;
            case "CORR":
                prm.MEANCORR_PATH = t[0];
                prm.SDCORR_PATH = t[1];
                break;
            case "EUC":
                prm.MEANEUC_PATH = t[0];
                prm.SDEUC_PATH = t[1];
                break;
            case "EUCC":
                prm.MEANEUCC_PATH = t[0];
                prm.SDEUCC_PATH = t[1];
                break;
            case "EUCR":
                prm.MEANEUCR_PATH = t[0];
                prm.SDEUCR_PATH = t[1];
                break;
            case "SPEARMAN":
                prm.MEANSPEAR_PATH = t[0];
                prm.SDSPEAR_PATH = t[1];
                break;
            case "SPEARMANC":
                prm.MEANSPEARC_PATH = t[0];
                prm.SDSPEARC_PATH = t[1];
                break;
            case "SPEARMANR":
                prm.MEANSPEARR_PATH = t[0];
                prm.SDSPEARR_PATH = t[1];
                break;
            case "BINARY":
                prm.MEANBINARY_PATH = t[0];
                prm.SDBINARY_PATH = t[1];
                break;
            case "BINARYC":
                prm.MEANBINARYC_PATH = t[0];
                prm.SDBINARYC_PATH = t[1];
                break;
            case "BINARYR":
                prm.MEANBINARYR_PATH = t[0];
                prm.SDBINARYR_PATH = t[1];
                break;
            case "MEAN":
                prm.MEANMEAN_PATH = t[0];
                prm.SDMEAN_PATH = t[1];
                break;
            case "MEDCMEAN":
                prm.MEANCMEAN_PATH = t[0];
                prm.SDCMEAN_PATH = t[1];
                break;
            case "MEDRMEAN":
                prm.MEANRMEAN_PATH = t[0];
                prm.SDRMEAN_PATH = t[1];
                break;
            default:
                throw new IllegalArgumentException("no null table paths for " + component);
        }
    }

    boolean doesFileExist(String file) {
        File varTmpDir = new File(file);
        boolean exists = varTmpDir.exists();
        return exists;
    }

    /**
     * @param dir
     * @return true if the directory holds nothing or is not there; false for one that is there
     *         and cannot be listed, because nobody knows what it holds
     */
    boolean isDirectoryEmpty(String dir) {
        String[] contents = new File(dir).list();
        return contents == null ? !new File(dir).exists() : contents.length == 0;
    }

    /**
     * Opens a file for writing at its end and closes it. What it holds stays; a file that is not
     * there is made, empty.
     *
     * @param path
     * @return null, or why the file cannot be opened
     */
    private static String cannotAppend(String path) {
        try {
            new FileOutputStream(path, true).close();
            return null;
        } catch (IOException e) {
            return e.getMessage();
        }
    }

    /**
     * What counts as an averaged table in a directory: every name that holds "raw", any one
     * character and "txt", whatever its prefix and its ending, also of a directory or a link, but
     * none that begins with a dot. tpsSmooth and tpsSmooth1D in Miner.R took all of these before
     * #167. Now they take the tables of the prefix they are given; this stays wider, so that no
     * table of another run is left beside those of this one.
     *
     * @param dir
     * @return the names, sorted, or null when the directory cannot be listed
     */
    static String[] smoothedNames(String dir) {
        String[] list = new File(dir).list();
        if (list == null)
            return null;
        java.util.regex.Pattern taken = java.util.regex.Pattern.compile("raw.txt", java.util.regex.Pattern.DOTALL);
        ArrayList<String> names = new ArrayList<String>();
        for (int i = 0; i < list.length; i++)
            if (!list[i].startsWith(".") && taken.matcher(list[i]).find())
                names.add(list[i]);
        Collections.sort(names);
        return names.toArray(new String[0]);
    }

    /**
     * The smoothed tables of a directory, as the shell takes them with *full.txt.
     *
     * @param dir
     * @return the names, sorted, or null when the directory cannot be listed
     */
    private static String[] fullNames(String dir) {
        String[] list = new File(dir).list();
        if (list == null)
            return null;
        ArrayList<String> names = new ArrayList<String>();
        for (int i = 0; i < list.length; i++)
            if (!list[i].startsWith(".") && list[i].endsWith("full.txt"))
                names.add(list[i]);
        Collections.sort(names);
        return names.toArray(new String[0]);
    }

    /**
     * Moves the null tables that an earlier run left in a directory into a new subdirectory,
     * set_aside_ and the first free number, so that afterwards the directory holds the tables of
     * this run or none. Nothing is deleted or overwritten. If a file cannot be moved, the flow
     * ends with status 1.
     *
     * @param dir      ends in a slash
     * @param smoothed true for the smoothed tables, which level 5 moves before it smooths; false
     *                 for everything the smoothing would take as an averaged table, which level 4
     *                 moves before it averages
     */
    private void setAside(String dir, boolean smoothed) {
        String[] names = smoothed ? fullNames(dir) : smoothedNames(dir);
        if (names == null) {
            System.out.println("ERROR: The directory of the " + (smoothed ? "smoothed" : "averaged") + " null tables: " + dir + " cannot be listed, so tables of an earlier run in it cannot be set aside.\nExiting now...");
            System.exit(1);
        }
        if (names.length == 0)
            return;
        String aside = null, moved = "", now = "";
        try {
            for (int n = 1; aside == null; n++) {
                now = dir + "set_aside_" + n;
                try {
                    java.nio.file.Files.createDirectory(new File(now).toPath());
                    aside = now + "/";
                } catch (java.nio.file.FileAlreadyExistsException e) {
                    //an earlier run made it
                }
            }
            for (int i = 0; i < names.length; i++) {
                now = dir + names[i];
                java.nio.file.Files.move(new File(now).toPath(), new File(aside + names[i]).toPath());
                moved += (i == 0 ? "" : ", ") + names[i];
            }
        } catch (IOException e) {
            System.out.println("ERROR: What an earlier run left in " + dir + " could not be set aside: " + (aside == null ? "the directory " + now + " could not be made" :
                    now + " could not be moved to " + aside) + ": " + e + ". " + (moved.length() == 0 ? "Nothing was moved." : "Already moved to " + aside + ": " + moved + ".") +
                    (smoothed ? " Nothing was smoothed." : " InterPolateNulls was not started.") + "\nExiting now...");
            System.exit(1);
        }
        System.out.println("SET ASIDE: " + (smoothed ? "the smoothed tables that are left in " + dir + " from before this level 5 would stand beside those of this run, so they were moved to " :
                "level 5 would smooth what is left in " + dir + " from before this level 4, so it was moved to ") + aside + ": " + moved);
    }

    /**
     * Looks for the smoothed tables this run needs: one for each averaged table of its criteria,
     * a regular file that is not empty.
     *
     * @param dir ends in a slash
     * @return null, or what is wrong, to stand after the name of the directory
     */
    private String checkSmoothed(String dir) {
        String missing = "", unusable = "";
        for (String name : InterPolateNulls.averagedTables(nullprefix, criterion, scaleWord(dir))) {
            String full = name.substring(0, name.length() - "raw.txt".length()) + "full.txt";
            File f = new File(dir + full);
            if (!f.exists())
                missing += (missing.length() == 0 ? "" : ", ") + full;
            else if (!f.isFile() || f.length() == 0)
                unusable += (unusable.length() == 0 ? "" : ", ") + full;
        }
        String wrong = (missing.length() == 0 ? "" : "; does not hold " + missing) +
                (unusable.length() == 0 ? "" : "; holds as an empty file, or as something that is not a file, " + unusable);
        return wrong.length() == 0 ? null : wrong.substring(2);
    }

    /**
     * The word in the names of the averaged scale tables of this run. InterPolateNulls keeps the word
     * of the null tasks: 0.5IQR for old ones. With both words in the directory it is halfIQR, and
     * checkAveraged names the other tables as not of this run.
     *
     * @param dir ends in a slash
     * @return
     */
    private String scaleWord(String dir) {
        boolean half = false, full = false;
        for (String name : InterPolateNulls.averagedTables(nullprefix, criterion, NullScale.HALF))
            half |= name.endsWith("_" + NullScale.HALF + "_raw.txt") && new File(dir + name).exists();
        for (String name : InterPolateNulls.averagedTables(nullprefix, criterion, NullScale.FULL))
            full |= name.endsWith("_" + NullScale.FULL + "_raw.txt") && new File(dir + name).exists();
        return full && !half ? NullScale.FULL : NullScale.HALF;
    }

    /**
     * Compares the directory of the averaged tables with what this run needs there: both
     * averaged tables of every criterion that gets one (InterPolateNulls.averagedTables), each
     * a regular file that is not empty, and nothing else that the smoothing would take.
     *
     * @param dir ends in a slash
     * @return null, or what is wrong, to stand after the name of the directory
     */
    private String checkAveraged(String dir) {
        String[] taken = smoothedNames(dir);
        if (taken == null)
            return "cannot be listed";
        ArrayList<String> needed = InterPolateNulls.averagedTables(nullprefix, criterion, scaleWord(dir));
        String missing = "", unusable = "", others = "";
        for (String name : needed) {
            File f = new File(dir + name);
            if (!f.exists())
                missing += (missing.length() == 0 ? "" : ", ") + name;
            else if (!f.isFile() || f.length() == 0)
                unusable += (unusable.length() == 0 ? "" : ", ") + name;
        }
        for (String name : taken)
            if (!needed.contains(name))
                others += (others.length() == 0 ? "" : ", ") + name;
        String wrong = (missing.length() == 0 ? "" : "; does not hold " + missing) +
                (unusable.length() == 0 ? "" : "; holds as an empty file, or as something that is not a file, " + unusable) +
                (others.length() == 0 ? "" : "; also holds, not of this run, " + others);
        return wrong.length() == 0 ? null : wrong.substring(2);
    }

    /**
     * @return
     */
    String getTimeStamp() {
        DateFormat dateFormat = new SimpleDateFormat("yyyy/MM/dd HH:mm:ss");
        Date date = new Date();
        System.out.println(dateFormat.format(date)); //2014/08/06 15:59:48
        return dateFormat.format(date);
    }

    /**
     *
     */
    private void printLevelTimeStamps() {
        String printlist = "";
        for (int i = 0; i < levelNames.length; i++) {
            if (levelNames[i] != null && levelTimes[i] != null) {
                printlist += levelNames[i] + '\t' + levelTimes[i] + '\n';
            }
        }
        String timestampfile = localpath + "timestamp_info.txt";
        TextFile.write(printlist, timestampfile);
    }

    /**
     * @param path
     * @return
     */
    private File createFile(String path) {
        File dir = new File(path);
        boolean testdir = dir.mkdir();
        if (!testdir) {
            System.out.println("mkdir failed? " + path);
            //System.exit(0);
        }
        return dir;
    }


    /**
     * @param args
     */
    public static void main(String[] args) {
        if (args.length > 1) {
            for (int levelnumber = 0; levelnumber < labels.length; levelnumber++) {
                printLevelLabels(levelnumber);
            }
            MAKflow mjs = new MAKflow(args);
        } else {
            System.out.println("syntax: java DataMining.MAKflow\n" + arg_desc_str);
            for (int levelnumber = 0; levelnumber < labels.length; levelnumber++) {
                printLevelLabels(levelnumber);
            }
        }
    }
}