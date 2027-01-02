package DataMining;

import mathy.Matrix;
import mathy.stat;
import org.rosuda.JRI.Rengine;
import util.MoreArray;
import util.TabFile;

import java.io.File;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.Map;

import static util.MoreArray.extractColumn;

/**
 * Class to load and dynamically assign null distribution values.
 * <p/>
 * User: marcin
 * Date: Aug 21, 2010
 * Time: 3:13:44 PM
 */
public class ObtainNullValues {
    /*The components in the order of Criterion.neednull.*/
    final static int MEAN = 0, MSE = 1, REG = 2, KENDALL = 3, COR = 4, EUC = 5, SPEARMAN = 6, BINARY = 7;
    /*The components without a flag there.*/
    private final static int INTER = 8, FEAT = 9, TF = 10;
    private final static String WAY_OUT = "To score without calibration use a nonull criterion";

    private int[] genes;
    private int[] exps;

    public double[][] precrit_meanMeanNull, precrit_sdMeanNull;
    public double[][] precrit_meanMSENull, precrit_sdMSENull;
    public double[][] precrit_meanRegNull, precrit_sdRegNull;
    public double[][] precrit_meanBinaryNull, precrit_sdBinaryNull;
    public double[][] precrit_meanKendNull, precrit_sdKendNull;
    public double[][] precrit_meanCorNull, precrit_sdCorNull;
    public double[][] precrit_meanEUCNull, precrit_sdEUCNull;
    public double[][] precrit_meanSpearNull, precrit_sdSpearNull;

    public double[] nullMeanData;
    public double[] nullMSEData;
    public double[] nullRegData;
    public double[] nullBinaryData;
    public double[] nullKendData;
    public double[] nullCorData;
    public double[] nullEucData;
    public double[] nullSpearData;
    public double[] nullInteractData;
    public double[] nullFeatData;
    public double[] nullTFData;

    public double[][] meanMeanNull, sdMeanNull;
    public double[][] meanMSENull, sdMSENull;
    public double[][] meanRegNull, sdRegNull;
    public double[][] meanBinaryNull, sdBinaryNull;
    public double[][] meanKendNull, sdKendNull;
    public double[][] meanCorNull, sdCorNull;
    public double[][] meanEucNull, sdEucNull;
    public double[][] meanSpearNull, sdSpearNull;
    public double[] meanInteractNull, sdInteractNull;
    public double[] meanFeatNull, sdFeatNull;
    public double[] meanTFNull, sdTFNull;


    /*The scale tables that standard output has said are halved, by parameter and path. Some tools
    load their tables again for every level, so it is kept for the whole process.*/
    private final static HashSet<String> saidHalved = new HashSet<String>();
    /*The lines about the first sizes of the tables that standard output has, for the same reason.*/
    private final static HashSet<String> saidFirst = new HashSet<String>();

    /*The first number of genes and the first number of experiments of every table: by component, then the
    table of the median and that of the scale. A search can have larger smallest sizes (issue 222).*/
    private final int[][][] first = new int[TF + 1][2][];

    private Rengine re;
    private Parameters prm;

    boolean regNullLoaded = false;

    boolean debug = false;


    /**
     * @param r
     * @param p
     * @param d
     */
    public ObtainNullValues(Rengine r, Parameters p, boolean d) {
        re = r;
        prm = p;
        debug = d;

        double[][] t = loadColumns(INTER);
        meanInteractNull = t[0];
        sdInteractNull = t[1];
        t = loadColumns(TF);
        meanTFNull = t[0];
        sdTFNull = t[1];
        t = loadColumns(FEAT);
        meanFeatNull = t[0];
        sdFeatNull = t[1];

        System.out.println("setCriteriaNull " + prm.CRIT_TYPE_INDEX);
        setCriteriaNull();
        System.out.println("setPreCriteriaNull " + prm.PRECRIT_TYPE_INDEX);
        setPreCriteriaNull();
        setFirstSizes();
    }

    /**
     * Finds out at which block sizes each table starts (firstSizes), and says it in one line for the
     * tables that a criterion is calibrated with. Those are checked too, and the process ends when one
     * contradicts what the parameter file says of it. A table that no criterion is calibrated with never ends it.
     */
    private void setFirstSizes() {
        LinkedHashMap<String, ArrayList<String>> said = new LinkedHashMap<String, ArrayList<String>>();
        for (int component = MEAN; component <= TF; component++) {
            String[] t = pathsOf(prm.crit, component);
            for (int i = 0; i < 2; i++) {
                int[] shape = shape(component, i);
                if (t == null || shape == null) {
                    first[component][i] = new int[]{givenFirst(true), givenFirst(false)};
                    continue;
                }
                boolean used = isUsed(component);
                String[] source = new String[2];
                first[component][i] = firstSizes(t[0] + forCriterion(component), t[1 + 2 * i], t[2 + 2 * i], shape, used, source);
                if (!used)
                    continue;
                String line = first[component][i][0] + " genes (" + source[0] + ")" + (shape.length == 1 ? "" : " and " + first[component][i][1] + " experiments (" + source[1] + ")");
                if (!said.containsKey(line))
                    said.put(line, new ArrayList<String>());
                if (!said.get(line).contains(t[0]))
                    said.get(line).add(t[0]);
            }
        }
        //the tables of the preliminary criterion: no block is scored with them (issue 12)
        double[][][][] pre = {{precrit_meanMeanNull, precrit_meanMSENull, precrit_meanRegNull, precrit_meanKendNull, precrit_meanCorNull, precrit_meanEUCNull, precrit_meanSpearNull, precrit_meanBinaryNull},
                {precrit_sdMeanNull, precrit_sdMSENull, precrit_sdRegNull, precrit_sdKendNull, precrit_sdCorNull, precrit_sdEUCNull, precrit_sdSpearNull, precrit_sdBinaryNull}};
        for (int component = MEAN; component <= BINARY; component++) {
            String[] t = tableOf(prm.precrit, component);
            for (int i = 0; i < 2; i++)
                if (t != null && prm.precrit.neednull[component] && pre[i][component] != null)
                    firstSizes(t[0] + " for the preliminary criterion " + label(prm.precrit), t[1 + 2 * i], t[2 + 2 * i], shape(pre[i][component]), true, new String[2]);
        }
        String line = "";
        for (Map.Entry<String, ArrayList<String>> e : said.entrySet())
            line += (line.length() == 0 ? "the null tables start at " : "; ") + e.getKey() + ": " + String.join(", ", e.getValue());
        if (line.length() > 0 && saidFirst.add(line))
            System.out.println(line);
    }

    /**
     * The block sizes at which a table starts, each from the first of these that gives it: NULL_IMIN or
     * NULL_JMIN of the parameter file, the name of the table (NullSizes), and IMIN or JMIN as the parameter
     * file gives it, or 2 when it gives none.
     *
     * @param table  the component and its criterion, for a message
     * @param name   of the path in the parameter file
     * @param path
     * @param shape  the number of columns, for the genes, and the number of rows, for the experiments; the
     *               number of rows alone, for the genes, when the table has one column
     * @param check  true to end the process when the name contradicts the parameter file or the table
     * @param source gets in words where the two sizes come from
     * @return the first number of genes and of experiments
     */
    private int[] firstSizes(String table, String name, String path, int[] shape, boolean check, String[] source) {
        int[] named = NullSizes.inName(path), given = {prm.NULL_IMIN, prm.NULL_JMIN}, ret = new int[2];
        String[] what = {"genes", "experiments"}, null_name = {"NULL_IMIN", "NULL_JMIN"}, min_name = {"IMIN", "JMIN"}, lines = {shape.length == 1 ? "rows" : "columns", "rows"};
        for (int k = 0; k < 2; k++) {
            if (check && k < shape.length) {
                if (given[k] != -1 && given[k] < 1)
                    stop(null_name[k] + " = " + given[k] + " is no block size: it is the first number of " + what[k] + " in the null tables. Correct it, or leave it out");
                if (named != null && given[k] != -1 && given[k] != named[2 * k])
                    stop("the null table of " + table + " starts at " + named[2 * k] + " " + what[k] + " by its name, and the parameter file has " + null_name[k] + " = " + given[k] + ": " +
                            name + " = " + path + ". Leave " + null_name[k] + " out or correct it, or give the table that belongs to it");
                int want = named == null ? 0 : named[2 * k + 1] - named[2 * k] + 1;
                if (named != null && (named[2 * k] < 1 || want != shape[k]))
                    stop("the name of the null table of " + table + " says " + named[2 * k] + " to " + named[2 * k + 1] + " " + what[k] + ", which are " + want + " " + lines[k] +
                            ", and the table has " + shape[k] + ": " + name + " = " + path + ". Give the table that belongs to this name, or correct the name");
            }
            ret[k] = given[k] != -1 ? given[k] : named != null ? named[2 * k] : givenFirst(k == 0);
            source[k] = given[k] != -1 ? "from " + null_name[k] : named != null ? "from the file name" : prm.givenMin(k == 0) == -1 ? min_name[k] + " is not given" :
                    prm.givenMin(k == 0) < 1 ? min_name[k] + " = " + prm.givenMin(k == 0) + " is no block size" : "from " + min_name[k];
        }
        return ret;
    }

    /**
     * @param genes true for the genes, false for the experiments
     * @return where a table starts when nothing else says it
     */
    private int givenFirst(boolean genes) {
        int given = prm.givenMin(genes);
        return given < 1 ? MINER_STATIC.MIN_BLOCK_SIZE : given;
    }

    /**
     * For a search, before it starts: ends the process when a table that a criterion is calibrated with
     * starts above the smallest block size of the search, which could then reach blocks that have no
     * calibration. A tool that scores given blocks stops at such a block only (required).
     */
    void requireFromMin() {
        for (int component = MEAN; component <= TF; component++) {
            String[] t = pathsOf(prm.crit, component);
            for (int i = 0; i < 2; i++) {
                int[] shape = shape(component, i);
                if (t == null || shape == null || !isUsed(component))
                    continue;
                int[] min = {Parameters.smallest(prm.IMIN), Parameters.smallest(prm.JMIN)};
                for (int k = 0; k < shape.length; k++)
                    if (first[component][i][k] > min[k])
                        stop("the null table of " + t[0] + forCriterion(component) + " starts at " + first[component][i][k] + (k == 0 ? " genes" : " experiments") +
                                ", and the search can go down to " + (k == 0 ? "IMIN" : "JMIN") + " = " + min[k] + ": " + t[1 + 2 * i] + " = " + t[2 + 2 * i] + ". Set " +
                                (k == 0 ? "IMIN" : "JMIN") + " = " + first[component][i][k] + " in the parameter file, or give a null table that starts at " + min[k] + " or below");
            }
        }
    }

    /**
     * Ends the process in place, as refuse does.
     *
     * @param why
     */
    private static void stop(String why) {
        MinerFailure.exitProcess(new MinerFailure(MinerFailure.EXIT_RUN_FAILED, "loading the null tables", why + ". " + WAY_OUT, null, null, null, null));
    }

    /**
     * @param component any of the eleven
     * @return true if one of the two criteria is calibrated with it
     */
    private boolean isUsed(int component) {
        return isUsed(prm.crit, component) || isUsed(prm.precrit, component);
    }

    private boolean isUsed(Criterion c, int component) {
        //neednull is also true for what the criterion does not have
        return component < INTER ? c.neednull[component] && tableOf(c, component) != null : calibrated(c, component);
    }

    private String forCriterion(int component) {
        return isUsed(prm.crit, component) ? " for the criterion " + label(prm.crit) : " for the preliminary criterion " + label(prm.precrit);
    }

    /**
     * @param c
     * @param component any of the eleven
     * @return as tableOf and columnsOf
     */
    private String[] pathsOf(Criterion c, int component) {
        return component < INTER ? tableOf(c, component) : columnsOf(component);
    }

    /**
     * @param component any of the eleven
     * @param i         0 for the table of the median, 1 for that of the scale
     * @return the number of columns and of rows, or the number of rows alone for a table with one column; null when it is not loaded
     */
    private int[] shape(int component, int i) {
        if (component < INTER)
            return shape((i == 0 ? means() : scales())[component]);
        double[][] columns = {meanInteractNull, sdInteractNull, meanFeatNull, sdFeatNull, meanTFNull, sdTFNull};
        double[] t = columns[2 * (component - INTER) + i];
        return t == null ? null : new int[]{t.length};
    }

    private static int[] shape(double[][] t) {
        return t == null ? null : new int[]{t[0].length, t.length};
    }

    /**
     * For a run with debug output: says for each loaded table of the median when a block lies outside it.
     *
     * @param genes number of genes in the block
     * @param exps  number of experiments in the block
     */
    void sayOutside(int genes, int exps) {
        String[] names = {"meanMeanNull", "meanMSENull", "meanRegNull", "meanKendNull", "meanCorNull", "meanEucNull", "meanSpearNull", "meanBinaryNull"};
        int[] size = {genes, exps};
        for (int component = MEAN; component <= BINARY; component++) {
            int[] shape = shape(component, 0);
            for (int k = 0; shape != null && k < 2; k++) {
                int at = size[k] - first[component][0][k];
                if (at < 0 || at > shape[k] - 1)
                    System.out.println(names[component] + " Number of " + (k == 0 ? "genes " : "exps ") + (at < 0 ? "below" : "above") + " limit " + (k == 0 ? prm.GENE_SHAVE : prm.EXP_SHAVE) +
                            "\t" + at + "\tlimit " + (shape[k] - 1));
            }
        }
    }


    /**
     * For a tool that scores a criterion of its own: makes it the criterion of the parameters, in the
     * place of both criteria and of USE_MEAN of the parameter file, and loads its tables and no others.
     * A criterion that includes TF needs the TF map and the gene labels as well. They are asked for
     * here and only then, and the process ends when one is missing. The map is read once in a run.
     *
     * @param irv
     * @param p
     * @param own
     * @param gene_labels those the tool scores with, null when it has none
     * @param d
     */
    public static void loadFor(InitRandVar irv, Parameters p, Criterion own, String[] gene_labels, boolean d) {
        p.crit = own;
        p.precrit = own;
        p.USE_MEAN = own.usemean;
        if (!own.isTFCrit)
            irv.mapNotUsed(" for the criterion " + label(own) + ", because its label has no MAXTF");
        irv.onv = new ObtainNullValues(irv.Rengine, p, d);
        if (!own.isTFCrit)
            return;
        String asked = "the criterion " + label(own) + " is asked for with MAXTF, and ";
        if (irv.TFtargetmap == null) {
            try {
                irv.loadTFmap();
            } catch (Exception e) {
                MinerFailure.exitProcess(new MinerFailure(MinerFailure.EXIT_RUN_FAILED, "loading the TF map",
                        asked + "the TF map cannot be read: TFTARGETMAP_PATH = " + p.TFTARGETMAP_PATH, null, null, null, null));
            }
        }
        if (gene_labels == null)
            MinerFailure.exitProcess(new MinerFailure(MinerFailure.EXIT_RUN_FAILED, "loading the gene labels",
                    asked + "there are no gene labels to find the genes in the TF map: no " + p.EXPR_DATA_PATH.replaceFirst("\\.txt.*$", "") + "_geneids.txt that can be read", null, null, null, null));
    }

    /**
     * @param vb
     */
    public void setCurNull(ValueBlock vb, Criterion c) {
        genes = vb.genes;
        exps = vb.exps;
        set(c);
    }

    /**
     * @param g
     * @param e
     */
    public void setCurNull(int[] g, int[] e, Criterion c) {
        genes = g;
        exps = e;
        set(c);
    }

    /**
     * Looks up the pair of every component of the criterion for the size of the current block and
     * hands it to R. Every pair is looked up afresh, so the pair of an earlier block is never used.
     * A component that needs a null and has no usable pair stops here, before R is asked for a
     * score: R would hand back the raw value in the place of the calibrated one. A raw score comes
     * only from a nonull criterion.
     *
     * @param crit
     */
    public void set(Criterion crit) {

        if (debug) {
            System.out.println("set crit.requires_null " + MoreArray.toString(crit.neednull));//crit.requires_null);
            System.out.println("set crit " + crit.crit + "\t" + MINER_STATIC.CRIT_LABELS[crit.crit - 1]);
            System.out.println("set is ppi " + crit.isInteractCrit + "\t" + crit.crit + "\t" + MINER_STATIC.CRIT_LABELS[crit.crit - 1]);
            System.out.println("set is feat " + crit.isFeatureCrit + "\t" + crit.crit + "\t" + MINER_STATIC.CRIT_LABELS[crit.crit - 1]);
            System.out.println("set is TF " + crit.isTFCrit + "\t" + crit.crit + "\t" + MINER_STATIC.CRIT_LABELS[crit.crit - 1]);
            System.out.println("set is expr_COR " + crit.isMSE + "\t" + crit.isMSER + "\t" + crit.isMSEC + "\t" + crit.isMAD + "\t" + crit.KENDALLIndex);
            System.out.println("set is expr_reg " + crit.isLARS + "\t" + crit.isFEM);
        }

        if (crit.usemean) {
            nullMeanData = pair(MEAN, genes.length, exps.length);
            assign("nullMeanData", nullMeanData);
            required(crit, MEAN, nullMeanData);
        }
        if (crit.isMSE || crit.isMSER || crit.isMSEC || crit.isMAD) {
            nullMSEData = pair(MSE, genes.length, exps.length);
            assign("nullMSEData", nullMSEData);
            required(crit, MSE, nullMSEData);
        }
        if (crit.isFEM || crit.isLARS) {
            nullRegData = pair(REG, genes.length, exps.length);
            assign("nullRegData", nullRegData);
            required(crit, REG, nullRegData);
        }
        if (crit.binary_axis != -1) {
            nullBinaryData = pair(BINARY, genes.length, exps.length);
            assign("nullBinaryData", nullBinaryData);
            required(crit, BINARY, nullBinaryData);
        }
        if (crit.KENDALLIndex != -1) {
            nullKendData = pair(KENDALL, genes.length, exps.length);
            assign("nullKendData", nullKendData);
            required(crit, KENDALL, nullKendData);
        }
        if (crit.CORIndex != -1) {
            nullCorData = pair(COR, genes.length, exps.length);
            assign("nullCorData", nullCorData);
            required(crit, COR, nullCorData);
        }
        if (crit.EUCIndex != -1) {
            nullEucData = pair(EUC, genes.length, exps.length);
            assign("nullEucData", nullEucData);
            required(crit, EUC, nullEucData);
        }
        if (crit.SPEARIndex != -1) {
            nullSpearData = pair(SPEARMAN, genes.length, exps.length);
            assign("nullSpearData", nullSpearData);
            required(crit, SPEARMAN, nullSpearData);
        }

        if (crit.isInteractCrit) {
            nullInteractData = pair(INTER, meanInteractNull, sdInteractNull, genes.length);
            assign("nullInteractData", nullInteractData);
            required(crit, INTER, nullInteractData, meanInteractNull, sdInteractNull);
        }
        if (crit.isFeatureCrit) {
            nullFeatData = pair(FEAT, meanFeatNull, sdFeatNull, genes.length);
            assign("nullFeatData", nullFeatData);
            required(crit, FEAT, nullFeatData, meanFeatNull, sdFeatNull);
        }
        if (crit.isTFCrit) {
            nullTFData = pair(TF, meanTFNull, sdTFNull, genes.length);
            assign("nullTFData", nullTFData);
            required(crit, TF, nullTFData, meanTFNull, sdTFNull);
        }
    }

    /**
     * Hands a pair to R, or NULL when there is none.
     *
     * @param name
     * @param pair
     */
    private void assign(String name, double[] pair) {
        if (debug)
            System.out.println("R: " + name + (pair == null ? " <- NULL" : "<-c(" + MoreArray.toString(pair, ",") + ")"));
        boolean done = pair == null ? re.eval(name + " <- NULL") != null : re.assign(name, pair);
        if (!done)
            //R still holds the pair of the block before
            throw MinerFailure.score("could not " + (pair == null ? "clear " : "assign ") + name + " in R", null, genes, exps, null, null);
    }

    /**
     * @param crit
     * @param component
     * @param pair
     */
    private void required(Criterion crit, int component, double[] pair) {
        if (pair != null || !crit.neednull[component])
            return;
        String[] table = tableOf(crit, component);
        String name = table == null ? "MEAN" : table[0];//only the mean can be asked for without an axis
        double[][] mean = means()[component], sd = scales()[component];
        String why;
        if (mean == null || sd == null)
            why = "no null table of " + name + " is loaded" + (crit.crit == prm.crit.crit ? "" :
                    ", because a preliminary criterion is scored with the tables of the full criterion, here " + label(prm.crit));
        else
            why = "the median is " + cell(mean, first[component][0], genes.length, exps.length) + " and the scale is " + cell(sd, first[component][1], genes.length, exps.length) +
                    ", the table of the median covers " + range(mean, first[component][0]) + " and that of the scale " + range(sd, first[component][1]);
        throw MinerFailure.score("no calibration for " + name + " in the criterion " + label(crit) + " at " + genes.length + " genes and " +
                exps.length + " experiments: " + why + ". " + WAY_OUT, null, genes, exps, null, null);
    }

    /**
     * The same for the components whose tables have one column.
     *
     * @param crit
     * @param component INTER, FEAT or TF
     * @param pair
     * @param mean
     * @param sd
     */
    private void required(Criterion crit, int component, double[] pair, double[] mean, double[] sd) {
        if (pair != null || !calibrated(crit, component))
            return;
        String why = mean == null || sd == null ? "no null table of " + columnsOf(component)[0] + " is loaded" :
                "the median is " + cell(mean, first[component][0][0], genes.length) + " and the scale is " + cell(sd, first[component][1][0], genes.length) +
                        ", the table of the median covers " + range(mean, first[component][0][0]) + " and that of the scale " + range(sd, first[component][1][0]);
        throw MinerFailure.score("no calibration for " + columnsOf(component)[0] + " in the criterion " + label(crit) + " at " + genes.length +
                " genes: " + why + ". " + WAY_OUT, null, genes, exps, null, null);
    }

    /**
     * @param t
     * @param from its first number of genes
     * @return the numbers of genes a table with one column covers
     */
    private static String range(double[] t, int from) {
        return from + " to " + (from + t.length - 1) + " genes";
    }

    /**
     * @param t
     * @param from its first sizes
     * @return the block sizes a table covers
     */
    private static String range(double[][] t, int[] from) {
        return range(t[0], from[0]) + " and " + from[1] + " to " + (from[1] + t.length - 1) + " experiments";
    }

    /**
     * The median and the scale of a component for one block size, or null when either is missing.
     *
     * @param component
     * @param genes
     * @param exps
     * @return
     */
    private double[] pair(int component, int genes, int exps) {
        return usable(cell(means()[component], first[component][0], genes, exps), cell(scales()[component], first[component][1], genes, exps));
    }

    /**
     * The same for the tables with one column, which depend on the number of genes only.
     *
     * @param component INTER, FEAT or TF
     * @param mean
     * @param sd
     * @param genes
     * @return
     */
    private double[] pair(int component, double[] mean, double[] sd, int genes) {
        return usable(cell(mean, first[component][0][0], genes), cell(sd, first[component][1][0], genes));
    }

    /**
     * pcauchy needs two finite numbers and a scale above zero: with a scale of zero it is a step,
     * and with one below zero it is not a number.
     *
     * @param median
     * @param scale
     * @return
     */
    private static double[] usable(double median, double scale) {
        return Double.isFinite(median) && Double.isFinite(scale) && scale > 0 ? new double[]{median, scale} : null;
    }

    /**
     * A block above the largest size of the table takes the last row or column. A block below its first size
     * has no cell.
     *
     * @param t
     * @param from the first sizes of the table
     * @param genes
     * @param exps
     * @return
     */
    private static double cell(double[][] t, int[] from, int genes, int exps) {
        if (t == null || exps < from[1])
            return Double.NaN;
        return cell(t[Math.min(exps - from[1], t.length - 1)], from[0], genes);
    }

    /**
     * @param t
     * @param from the first number of genes of the table
     * @param genes
     * @return
     */
    private static double cell(double[] t, int from, int genes) {
        if (t == null || t.length == 0 || genes < from)
            return Double.NaN;
        return t[Math.min(genes - from, t.length - 1)];
    }

    /**
     * @return the tables of the median, in the order of Criterion.neednull
     */
    private double[][][] means() {
        return new double[][][]{meanMeanNull, meanMSENull, meanRegNull, meanKendNull, meanCorNull, meanEucNull, meanSpearNull, meanBinaryNull};
    }

    /**
     * @return the tables of the scale, in the order of Criterion.neednull
     */
    private double[][][] scales() {
        return new double[][][]{sdMeanNull, sdMSENull, sdRegNull, sdKendNull, sdCorNull, sdEucNull, sdSpearNull, sdBinaryNull};
    }

    /**
     * @param c
     * @return
     */
    private static String label(Criterion c) {
        return Criterion.label(c.crit);
    }

    /**
     * The null tables of one component of a criterion: the label of the component, and the names
     * and values of the two paths as a parameter file gives them. Null when the criterion does not
     * have the component.
     *
     * @param c
     * @param component
     * @return
     */
    private String[] tableOf(Criterion c, int component) {
        return tableOf(prm, c, component);
    }

    static String[] tableOf(Parameters prm, Criterion c, int component) {
        switch (component) {
            case MEAN:
                return !(c.usemean || prm.USE_MEAN) ? null :
                        c.isTotalCrit ? new String[]{"MEAN", "MEANMEAN_PATH", prm.MEANMEAN_PATH, "SDMEAN_PATH", prm.SDMEAN_PATH} :
                        c.isRowCrit ? new String[]{"MEDRMEAN", "MEANRMEAN_PATH", prm.MEANRMEAN_PATH, "SDRMEAN_PATH", prm.SDRMEAN_PATH} :
                        c.isColCrit ? new String[]{"MEDCMEAN", "MEANCMEAN_PATH", prm.MEANCMEAN_PATH, "SDCMEAN_PATH", prm.SDCMEAN_PATH} : null;
            case MSE:
                return c.isMSE ? new String[]{"MSE", "MEANMSE_PATH", prm.MEANMSE_PATH, "SDMSE_PATH", prm.SDMSE_PATH} :
                        c.isMSER ? new String[]{"MSER", "MEANMSER_PATH", prm.MEANMSER_PATH, "SDMSER_PATH", prm.SDMSER_PATH} :
                        c.isMSEC ? new String[]{"MSEC", "MEANMSEC_PATH", prm.MEANMSEC_PATH, "SDMSEC_PATH", prm.SDMSEC_PATH} :
                        c.isMAD ? new String[]{"MADR", "MEANMADR_PATH", prm.MEANMADR_PATH, "SDMADR_PATH", prm.SDMADR_PATH} : null;
            case REG:
                return c.isonlyFEM ? new String[]{"FEM", "MEANFEM_PATH", prm.MEANFEM_PATH, "SDFEM_PATH", prm.SDFEM_PATH} :
                        c.isFEMR ? new String[]{"FEMR", "MEANFEMR_PATH", prm.MEANFEMR_PATH, "SDFEMR_PATH", prm.SDFEMR_PATH} :
                        c.isFEMC ? new String[]{"FEMC", "MEANFEMC_PATH", prm.MEANFEMC_PATH, "SDFEMC_PATH", prm.SDFEMC_PATH} :
                        c.isonlyLARS ? new String[]{"LARS", "MEANLARS_PATH", prm.MEANLARS_PATH, "SDLARS_PATH", prm.SDLARS_PATH} :
                        c.isLARSRE ? new String[]{"LARSRE", "MEANLARSRE_PATH", prm.MEANLARSRE_PATH, "SDLARSRE_PATH", prm.SDLARSRE_PATH} :
                        c.isLARSCE ? new String[]{"LARSCE", "MEANLARSCE_PATH", prm.MEANLARSCE_PATH, "SDLARSCE_PATH", prm.SDLARSCE_PATH} : null;
            case KENDALL:
                return c.KENDALLIndex == 1 ? new String[]{"KENDALL", "MEANKEND_PATH", prm.MEANKEND_PATH, "SDKENDALL_PATH", prm.SDKEND_PATH} :
                        c.KENDALLIndex == 2 ? new String[]{"KENDALLR", "MEANKENDR_PATH", prm.MEANKENDR_PATH, "SDKENDALLR_PATH", prm.SDKENDR_PATH} :
                        c.KENDALLIndex == 3 ? new String[]{"KENDALLC", "MEANKENDC_PATH", prm.MEANKENDC_PATH, "SDKENDALLC_PATH", prm.SDKENDC_PATH} : null;
            case COR:
                return c.CORIndex == 1 ? new String[]{"COR", "MEANCOR_PATH", prm.MEANCOR_PATH, "SDCOR_PATH", prm.SDCOR_PATH} :
                        c.CORIndex == 2 ? new String[]{"CORR", "MEANCORR_PATH", prm.MEANCORR_PATH, "SDCORR_PATH", prm.SDCORR_PATH} :
                        c.CORIndex == 3 ? new String[]{"CORC", "MEANCORC_PATH", prm.MEANCORC_PATH, "SDCORC_PATH", prm.SDCORC_PATH} : null;
            case EUC:
                return c.EUCIndex == 1 ? new String[]{"EUC", "MEANEUC_PATH", prm.MEANEUC_PATH, "SDEUC_PATH", prm.SDEUC_PATH} :
                        c.EUCIndex == 2 ? new String[]{"EUCR", "MEANEUCR_PATH", prm.MEANEUCR_PATH, "SDEUCR_PATH", prm.SDEUCR_PATH} :
                        c.EUCIndex == 3 ? new String[]{"EUCC", "MEANEUCC_PATH", prm.MEANEUCC_PATH, "SDEUCC_PATH", prm.SDEUCC_PATH} : null;
            case SPEARMAN:
                return c.SPEARIndex == 1 ? new String[]{"SPEARMAN", "MEANSPEAR_PATH", prm.MEANSPEAR_PATH, "SDSPEAR_PATH", prm.SDSPEAR_PATH} :
                        c.SPEARIndex == 2 ? new String[]{"SPEARMANR", "MEANSPEARR_PATH", prm.MEANSPEARR_PATH, "SDSPEARR_PATH", prm.SDSPEARR_PATH} :
                        c.SPEARIndex == 3 ? new String[]{"SPEARMANC", "MEANSPEARC_PATH", prm.MEANSPEARC_PATH, "SDSPEARC_PATH", prm.SDSPEARC_PATH} : null;
            case BINARY:
                return c.binary_axis == 1 ? new String[]{"Binary", "MEANBINARY_PATH", prm.MEANBINARY_PATH, "SDBINARY_PATH", prm.SDBINARY_PATH} :
                        c.binary_axis == 2 ? new String[]{"BinaryR", "MEANBINARYR_PATH", prm.MEANBINARYR_PATH, "SDBINARYR_PATH", prm.SDBINARYR_PATH} :
                        c.binary_axis == 3 ? new String[]{"BinaryC", "MEANBINARYC_PATH", prm.MEANBINARYC_PATH, "SDBINARYC_PATH", prm.SDBINARYC_PATH} : null;
            default:
                return null;
        }
    }

    /**
     * Ends the process with status 1, through the one exit path: a null table that is asked for
     * could not be loaded. The process ends here, in place, because some tools catch what a
     * constructor throws and go on.
     *
     * @param c
     * @param full  the full criterion, or the preliminary one
     * @param component
     * @param name  of the path in the parameter file
     * @param path
     */
    private void refuse(Criterion c, boolean full, String component, String name, String path) {
        MinerFailure.exitProcess(new MinerFailure(MinerFailure.EXIT_RUN_FAILED, "loading the null tables",
                "the null table of " + component + " for the " + (full ? "" : "preliminary ") + "criterion " + label(c) + " cannot be loaded: " +
                        name + " = " + (path == null || path.length() == 0 ? "(not given)" : path) + (name.startsWith("SD") ? wrongName(path) : "") + ". " + WAY_OUT +
                        (component.equals("TF") ? ", and one without MAXTF to score without TF" : ""), null, null, null, null));
    }

    /**
     * Loads the tables of the full criterion. A table of a component that needs a null and cannot be
     * loaded ends the process. The table of a nonull component is loaded when there is one, and not
     * used.
     */
    public void setCriteriaNull() {
        requireColumns(prm.crit, true);
        //based on total expression criterion or interaction criterion or FEATURES
        String[] mean = tableOf(prm.crit, MEAN);
        if (mean != null && (prm.crit.neednull[MEAN] || mean[2] != null && mean[4] != null))
            loadMeanNulls(mean[2], mean[4]);

        if (prm.crit.isMSE) {
            loadExprNulls(prm.MEANMSE_PATH, prm.SDMSE_PATH);
        } else if (prm.crit.isMSER) {
            loadExprNulls(prm.MEANMSER_PATH, prm.SDMSER_PATH);
        } else if (prm.crit.isMSEC) {
            loadExprNulls(prm.MEANMSEC_PATH, prm.SDMSEC_PATH);
        } else if (prm.crit.isMAD) {
            loadExprNulls(prm.MEANMADR_PATH, prm.SDMADR_PATH);
        }

        if (prm.crit.isonlyFEM) {// && prm.MEANFEM_PATH != null) {
            loadRegNulls(prm.MEANFEM_PATH, prm.SDFEM_PATH);
        } else if (prm.crit.isFEMR) {//  && prm.MEANFEMR_PATH != null) {
            loadRegNulls(prm.MEANFEMR_PATH, prm.SDFEMR_PATH);
        } else if (prm.crit.isFEMC) {//  && prm.MEANFEMC_PATH != null) {
            loadRegNulls(prm.MEANFEMC_PATH, prm.SDFEMC_PATH);
        } else if (prm.crit.isonlyLARS) {//  && prm.MEANLARS_PATH != null) {
            loadRegNulls(prm.MEANLARS_PATH, prm.SDLARS_PATH);
        } else if (prm.crit.isLARSRE) {//  && prm.MEANLARSRE_PATH != null) {
            loadRegNulls(prm.MEANLARSRE_PATH, prm.SDLARSRE_PATH);
        } else if (prm.crit.isLARSCE) {//  && prm.MEANLARSCE_PATH != null) {
            loadRegNulls(prm.MEANLARSCE_PATH, prm.SDLARSCE_PATH);
        }


        //System.out.println("loadKendallNulls "+prm.MEANKENDC_PATH +"\t"+prm.SDKENDC_PATH);
        if (prm.crit.KENDALLIndex == 1) {
            loadKendallNulls(prm.MEANKEND_PATH, prm.SDKEND_PATH);
        } else if (prm.crit.KENDALLIndex == 2) {
            loadKendallNulls(prm.MEANKENDR_PATH, prm.SDKENDR_PATH);
        } else if (prm.crit.KENDALLIndex == 3) {
            loadKendallNulls(prm.MEANKENDC_PATH, prm.SDKENDC_PATH);
        }

        if (prm.crit.binary_axis == 1) {
            loadBinaryNulls(prm.MEANBINARY_PATH, prm.SDBINARY_PATH);
        } else if (prm.crit.binary_axis == 2) {
            loadBinaryNulls(prm.MEANBINARYR_PATH, prm.SDBINARYR_PATH);
        } else if (prm.crit.binary_axis == 3) {
            loadBinaryNulls(prm.MEANBINARYC_PATH, prm.SDBINARYC_PATH);
        }

        if (prm.crit.CORIndex == 1) {
            loadCorNulls(prm.MEANCOR_PATH, prm.SDCOR_PATH);
        } else if (prm.crit.CORIndex == 2) {
            loadCorNulls(prm.MEANCORR_PATH, prm.SDCORR_PATH);
        } else if (prm.crit.CORIndex == 3) {
            loadCorNulls(prm.MEANCORC_PATH, prm.SDCORC_PATH);
        }

        if (prm.crit.EUCIndex == 1) {
            loadEucNulls(prm.MEANEUC_PATH, prm.SDEUC_PATH);
        } else if (prm.crit.EUCIndex == 2) {
            loadEucNulls(prm.MEANEUCR_PATH, prm.SDEUCR_PATH);
        } else if (prm.crit.EUCIndex == 3) {
            loadEucNulls(prm.MEANEUCC_PATH, prm.SDEUCC_PATH);
        }

        if (prm.crit.SPEARIndex == 1) {
            loadSpearNulls(prm.MEANSPEAR_PATH, prm.SDSPEAR_PATH);
        } else if (prm.crit.SPEARIndex == 2) {
            loadSpearNulls(prm.MEANSPEARR_PATH, prm.SDSPEARR_PATH);
        } else if (prm.crit.SPEARIndex == 3) {
            loadSpearNulls(prm.MEANSPEARC_PATH, prm.SDSPEARC_PATH);
        }

        for (int i = 0; i < prm.crit.neednull.length; i++) {
            String[] t = tableOf(prm.crit, i);
            if (t == null || !prm.crit.neednull[i])
                continue;
            if (means()[i] == null)
                refuse(prm.crit, true, t[0], t[1], t[2]);
            if (scales()[i] == null)
                refuse(prm.crit, true, t[0], t[3], t[4]);
        }
    }

    /**
     * Loads the tables of the preliminary criterion, by the same rule. They are not used: a
     * preliminary criterion is scored with the tables of the full criterion (issue 12).
     */
    public void setPreCriteriaNull() {
        requireColumns(prm.precrit, false);
        for (int i = 0; i < prm.precrit.neednull.length; i++) {
            String[] t = tableOf(prm.precrit, i);
            if (t == null || !prm.precrit.neednull[i])
                continue;
            System.out.println("setPreCriteriaNull " + t[0] + "\t" + t[2] + "\t" + t[4]);
            double[][] mean = null, sd = null;
            try {
                mean = readTable(t[2]);
            } catch (Exception e) {
                refuse(prm.precrit, false, t[0], t[1], t[2]);
            }
            try {
                sd = readScale(t[3], t[4], true);
            } catch (Exception e) {
                refuse(prm.precrit, false, t[0], t[3], t[4]);
            }
            if (i == MEAN) {
                precrit_meanMeanNull = mean;
                precrit_sdMeanNull = sd;
            } else if (i == MSE) {
                precrit_meanMSENull = mean;
                precrit_sdMSENull = sd;
            } else if (i == REG) {
                precrit_meanRegNull = mean;
                precrit_sdRegNull = sd;
            } else if (i == KENDALL) {
                precrit_meanKendNull = mean;
                precrit_sdKendNull = sd;
            } else if (i == COR) {
                precrit_meanCorNull = mean;
                precrit_sdCorNull = sd;
            } else if (i == EUC) {
                precrit_meanEUCNull = mean;
                precrit_sdEUCNull = sd;
            } else if (i == SPEARMAN) {
                precrit_meanSpearNull = mean;
                precrit_sdSpearNull = sd;
            } else if (i == BINARY) {
                precrit_meanBinaryNull = mean;
                precrit_sdBinaryNull = sd;
            }
        }
    }

    /**
     * Reads a null table. A cell that is not a finite number becomes NaN, also an infinite one:
     * the filter for values above one would make a median of one out of it.
     *
     * @param path
     * @return
     * @throws IllegalArgumentException if the table has no finite number at all
     */
    private static double[][] readTable(String path) {
        if (path == null || path.length() == 0 || !new File(path).isFile())
            throw new IllegalArgumentException("no file: " + path);
        double[][] t = MoreArray.convfromString(TabFile.readtoArray(path));
        int numbers = 0;
        for (double[] row : t)
            numbers += finite(row);
        if (numbers == 0)
            throw new IllegalArgumentException("no number in " + path);
        return t;
    }

    /**
     * Reads the scale table that the full criterion has for a component. It is in use when either
     * criterion is calibrated with the component: a preliminary criterion is scored with the tables of
     * the full criterion (issue 12).
     *
     * @param component
     * @param path
     * @return
     */
    private double[][] readScale(int component, String path) {
        return readScale(tableOf(prm.crit, component)[3], path, prm.crit.neednull[component] || prm.precrit.neednull[component]);
    }

    /**
     * Reads a scale table by the rules of readTable. The name of the file says whether its values
     * have to be halved (NullScale). It is done here, on the values just read from the file, and
     * nowhere else, so a table that is read again or for two criteria is never halved twice.
     *
     * @param name of the path in the parameter file
     * @param path
     * @param used false for a table that is loaded and that no criterion is calibrated with
     * @return
     * @throws IllegalArgumentException also when the name of the file does not say what it holds
     */
    private double[][] readScale(String name, String path, boolean used) {
        double[][] t = readTable(path);
        if (isHalved(name, path, used))
            for (double[] row : t)
                halve(row);
        return t;
    }

    /**
     * The same for a table with one column.
     *
     * @param name
     * @param path
     * @param used
     * @return
     */
    private double[] readScaleColumn(String name, String path, boolean used) {
        double[] t = readColumn(path);
        if (isHalved(name, path, used))
            halve(t);
        return t;
    }

    /**
     * Says once for each parameter and file that the values are halved, when a criterion is
     * calibrated with them.
     *
     * @param name
     * @param path
     * @param used
     * @return true if the values of the file have to be halved
     */
    private boolean isHalved(String name, String path, boolean used) {
        boolean full = NullScale.isFull(path);
        if (full && used && saidHalved.add(name + "\t" + path))
            System.out.println("halved: " + name + " = " + path + " holds full interquartile ranges, as its name with " + NullScale.FULL +
                    " says, and the scale is half of them");
        return full;
    }

    /**
     * @param a
     */
    private static void halve(double[] a) {
        for (int i = 0; i < a.length; i++)
            a[i] /= 2;
    }

    /**
     * @param path of a scale table that could not be loaded
     * @return what is wrong with the name of the file, to stand after the path, or nothing
     */
    private static String wrongName(String path) {
        if (path == null || !new File(path).isFile())
            return "";
        try {
            NullScale.isFull(path);
            return "";
        } catch (IllegalArgumentException e) {
            return ", because " + e.getMessage();
        }
    }

    /**
     * Makes every value that is not finite NaN.
     *
     * @param a
     * @return how many values are finite
     */
    private static int finite(double[] a) {
        int ret = 0;
        for (int i = 0; i < a.length; i++) {
            if (Double.isFinite(a[i]))
                ret++;
            else
                a[i] = Double.NaN;
        }
        return ret;
    }

    /**
     * The three components whose tables have one column, by the number of genes: the label, and the
     * names and values of the two paths.
     *
     * @param component INTER, FEAT or TF
     * @return
     */
    private String[] columnsOf(int component) {
        return component == INTER ? new String[]{"inter", "MEANINTERACT_PATH", prm.MEANINTERACT_PATH, "SDINTERACT_PATH", prm.SDINTERACT_PATH} :
                component == FEAT ? new String[]{"feat", "MEANFEAT_PATH", prm.MEANFEAT_PATH, "SDFEAT_PATH", prm.SDFEAT_PATH} :
                        new String[]{"TF", "MEANTF_PATH", prm.MEANTF_PATH, "SDTF_PATH", prm.SDTF_PATH};
    }

    /**
     * @param c
     * @param component INTER, FEAT or TF
     * @return true if the criterion has the component and it is not nonull
     */
    private static boolean calibrated(Criterion c, int component) {
        return component == INTER ? c.isInteractCrit && !label(c).contains("internonull") :
                component == FEAT ? c.isFeatureCrit && !label(c).contains("featnonull") : c.isTFCrit;
    }

    /**
     * Loads the two tables of a component with one column, when they can be loaded. Whether one that
     * is missing ends the process is asked with the other tables of the two criteria, in
     * setCriteriaNull and setPreCriteriaNull.
     *
     * @param component INTER, FEAT or TF
     * @return the median and the scale, or null
     */
    private double[][] loadColumns(int component) {
        String[] t = columnsOf(component);
        if ((t[2] == null || t[4] == null) && !calibrated(prm.crit, component) && !calibrated(prm.precrit, component))
            return new double[2][];
        String word = component == INTER ? "Interact" : component == FEAT ? "Feat" : "TF";
        System.out.println("load" + (component == INTER ? "Inter" : word) + "Nulls " + t[2] + "\t" + t[4]);
        double[][] ret = new double[2][];
        for (int i = 0; i < 2; i++) {
            try {
                ret[i] = i == 0 ? readColumn(t[2]) : readScaleColumn(t[3], t[4], calibrated(prm.crit, component) || calibrated(prm.precrit, component));
            } catch (Exception e) {
                System.out.println("WARNING no " + (i == 0 ? "mean" : "sd") + word + "Null");
            }
        }
        if (ret[0] != null)
            ret[0] = stat.filterAboveEqual(ret[0], 1.0, 1.0, true);
        return ret;
    }

    /**
     * Ends the process when a table with one column that the criterion is calibrated with is not loaded,
     * or when the criterion includes the TF score and there is no TF map: a TF score of zero must not
     * stand in for it.
     *
     * @param c
     * @param full false for the preliminary criterion
     */
    private void requireColumns(Criterion c, boolean full) {
        if (c.isTFCrit && !prm.givesTFmap())
            MinerFailure.exitProcess(new MinerFailure(MinerFailure.EXIT_RUN_FAILED, "loading the null tables",
                    "the " + (full ? "" : "preliminary ") + "criterion " + label(c) + " is asked for with MAXTF, and there is no TF map: TFTARGETMAP_PATH = (not given). " +
                            "Give a TF map and its null tables, or use a criterion without MAXTF", null, null, null, null));
        double[][] loaded = {meanInteractNull, sdInteractNull, meanFeatNull, sdFeatNull, meanTFNull, sdTFNull};
        for (int component = INTER; component <= TF; component++)
            for (int i = 0; i < 2; i++)
                if (calibrated(c, component) && loaded[2 * (component - INTER) + i] == null) {
                    String[] t = columnsOf(component);
                    refuse(c, full, t[0], t[1 + 2 * i], t[2 + 2 * i]);
                }
    }

    /**
     * Reads a null table with one column, by the rules of readTable.
     *
     * @param path
     * @return
     * @throws IllegalArgumentException if the table has no finite number at all
     */
    private static double[] readColumn(String path) {
        if (path == null || path.length() == 0 || !new File(path).isFile())
            throw new IllegalArgumentException("no file: " + path);
        double[] t = extractColumn((String[][]) TabFile.readtoArray(path), 1);
        if (finite(t) == 0)
            throw new IllegalArgumentException("no number in " + path);
        return t;
    }

    /**
     * @param a
     * @param b
     */
    private void loadExprNulls(String a, String b) {

        System.out.println("loadExprNulls " + a + "\t" + b);
        try {
            meanMSENull = readTable(a);

            meanMSENull = Matrix.filterAboveEqual(meanMSENull, 1.0, 1.0, true);

            System.out.println("loadExprNulls mean " + meanMSENull.length + "\t" + meanMSENull[0].length);
        } catch (Exception e) {
            System.out.println("loadExprNulls mean _path failed " + a);
            //e.printStackTrace();
        }
        try {
            sdMSENull = readScale(MSE, b);
            System.out.println("loadExprNulls sd " + sdMSENull.length + "\t" + sdMSENull[0].length);
        } catch (Exception e) {
            System.out.println("loadExprNulls sd _path failed " + b);
            //e.printStackTrace();
        }
    }

    /**
     * @param a
     * @param b
     */
    private void loadRegNulls(String a, String b) {
        System.out.println("loadRegNulls " + a + "\t" + b);
        try {
            meanRegNull = readTable(a);

            meanRegNull = Matrix.filterAboveEqual(meanRegNull, 1.0, 1.0, true);

            System.out.println("loadRegNulls mean " + meanRegNull.length + "\t" + meanRegNull[0].length);
            regNullLoaded = true;
        } catch (Exception e) {
            System.out.println("loadRegNulls mean _path failed " + a);
            //e.printStackTrace();
        }
        try {
            sdRegNull = readScale(REG, b);
            System.out.println("loadRegNulls sd " + sdRegNull.length + "\t" + sdRegNull[0].length);
        } catch (Exception e) {
            System.out.println("loadRegNulls sd _path failed " + b);
            //e.printStackTrace();
        }
    }

    /**
     * @param a
     * @param b
     */
    private void loadMeanNulls(String a, String b) {
        System.out.println("loadMeanNulls " + a + "\t" + b);
        try {
            meanMeanNull = readTable(a);
            System.out.println("loadMeanNulls mean " + meanMeanNull.length + "\t" + meanMeanNull[0].length);
        } catch (Exception e) {
            System.out.println("loadMeanNulls mean nullpath failed " + a);
            //e.printStackTrace();
        }
        try {
            sdMeanNull = readScale(MEAN, b);
            System.out.println("loadMeanNulls sd " + sdMeanNull.length + "\t" + sdMeanNull[0].length);
        } catch (Exception e) {
            System.out.println("loadMeanNulls sd nullpath failed " + b);
            //e.printStackTrace();
        }
    }

    /**
     * @param a
     * @param b
     */
    private void loadKendallNulls(String a, String b) {
        System.out.println("loadKendallNulls " + a + "\t" + b);
        try {
            meanKendNull = readTable(a);

            meanKendNull = Matrix.filterAboveEqual(meanKendNull, 1.0, 1.0, true);

            System.out.println("loadKendallNulls mean " + meanKendNull.length + "\t" + meanKendNull[0].length);
        } catch (Exception e) {
            System.out.println("loadKendallNulls mean nullpath failed " + a);
            //e.printStackTrace();
        }
        try {
            sdKendNull = readScale(KENDALL, b);
            System.out.println("loadKendallNulls sd " + sdKendNull.length + "\t" + sdKendNull[0].length);
        } catch (Exception e) {
            System.out.println("loadKendallNulls sd nullpath failed " + b);
            //e.printStackTrace();
        }
        if (meanKendNull == null)
            System.out.println("loadKendallNulls NOT LOADED");
    }

    /**
     * @param a
     * @param b
     */
    private void loadBinaryNulls(String a, String b) {
        System.out.println("loadBinaryNulls " + a + "\t" + b);
        try {
            meanBinaryNull = readTable(a);

            meanBinaryNull = Matrix.filterAboveEqual(meanBinaryNull, 1.0, 1.0, true);

            System.out.println("loadBinaryNulls mean " + meanBinaryNull.length + "\t" + meanBinaryNull[0].length);
        } catch (Exception e) {
            System.out.println("loadBinaryNulls mean nullpath failed " + a);
            //e.printStackTrace();
        }
        try {
            sdBinaryNull = readScale(BINARY, b);
            System.out.println("loadBinaryNulls sd " + sdBinaryNull.length + "\t" + sdBinaryNull[0].length);
        } catch (Exception e) {
            System.out.println("loadBinaryNulls sd nullpath failed " + b);
            //e.printStackTrace();
        }
        if (meanBinaryNull == null)
            System.out.println("loadBinaryNulls NOT LOADED");
    }

    /**
     * @param a
     * @param b
     */
    private void loadCorNulls(String a, String b) {
        System.out.println("loadCorNulls " + a + "\t" + b);
        try {
            meanCorNull = readTable(a);

            meanCorNull = Matrix.filterAboveEqual(meanCorNull, 1.0, 1.0, true);

            System.out.println("loadCorNulls mean " + meanCorNull.length + "\t" + meanCorNull[0].length);
        } catch (Exception e) {
            System.out.println("loadCorNulls mean nullpath failed " + a);
            //e.printStackTrace();
        }
        try {
            sdCorNull = readScale(COR, b);
            System.out.println("loadCorNulls sd " + sdCorNull.length + "\t" + sdCorNull[0].length);
        } catch (Exception e) {
            System.out.println("loadCorNulls sd nullpath failed " + b);
            //e.printStackTrace();
        }
    }

    /**
     * @param a
     * @param b
     */
    private void loadEucNulls(String a, String b) {
        System.out.println("loadEucNulls " + a + "\t" + b);
        try {
            meanEucNull = readTable(a);

            meanEucNull = Matrix.filterAboveEqual(meanEucNull, 1.0, 1.0, true);

            System.out.println("loadEucNulls mean " + meanEucNull.length + "\t" + meanEucNull[0].length);
        } catch (Exception e) {
            System.out.println("loadEucNulls mean nullpath failed " + a);
            //e.printStackTrace();
        }
        try {
            sdEucNull = readScale(EUC, b);
            System.out.println("loadEucNulls sd " + sdEucNull.length + "\t" + sdEucNull[0].length);
        } catch (Exception e) {
            System.out.println("loadEucNulls sd nullpath failed " + b);
            //e.printStackTrace();
        }
    }

    /**
     * @param a
     * @param b
     */
    private void loadSpearNulls(String a, String b) {
        System.out.println("loadSpearNulls " + a + "\t" + b);
        try {
            meanSpearNull = readTable(a);

            meanSpearNull = Matrix.filterAboveEqual(meanSpearNull, 1.0, 1.0, true);

            System.out.println("loadSpearNulls mean " + meanSpearNull.length + "\t" + meanSpearNull[0].length);
        } catch (Exception e) {
            System.out.println("loadSpearNulls mean nullpath failed " + a);
            //e.printStackTrace();
        }
        try {
            sdSpearNull = readScale(SPEARMAN, b);
            System.out.println("loadSpearNulls sd " + sdSpearNull.length + "\t" + sdSpearNull[0].length);
        } catch (Exception e) {
            System.out.println("loadSpearNulls sd nullpath failed " + b);
            //e.printStackTrace();
        }
    }
}
