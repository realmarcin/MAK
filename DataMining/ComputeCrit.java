package DataMining;

import mathy.stat;
import org.rosuda.JRI.REXP;
import org.rosuda.JRI.RVector;
import util.MoreArray;

import java.util.ArrayList;
import java.util.Arrays;

/**
 * Class to compute the criterion value for a block.
 * <p/>
 * Created by Marcin Joachimiak
 * User: marcin
 * Date: Mar 1, 2011
 * Time: 10:19:15 PM
 */
public class ComputeCrit {

    /*The block and the R calls of the score being computed, or computed last. They are recorded
      as they are sent, so that a failure names the block and call that were actually evaluated.
      The record covers one evaluation: computeOne starts it, and it holds its own copy of the
      block. record_call is the R call in progress and is cleared as soon as its result has been
      read, so a Java exception between two R calls is not reported with a call that succeeded.
      record_calls keeps every call of the evaluation for callsFor.*/
    private static int[] record_genes = null;
    private static int[] record_exps = null;
    private static String record_calls = null;
    private static String record_call = null;
    private static boolean record_open = false;

    /**
     For current set of criteria see MINER_STATIC.CRIT_LABELS + MAXTF

     */


    /**
     * @param irv
     * @param Ic
     * @param Jc
     * @param prm
     * @param criterion
     * @param gene_labels
     * @param feat_data   =  rmb.feat_matrix.data
     * @param debug
     * @return
     * @throws Exception
     */
    public final static double[][] compute(InitRandVar irv, int[] Ic, int[] Jc,
                                           Parameters prm, Criterion criterion,
                                           String[] gene_labels, int[][] feat_data, boolean debug) {//throws Exception

        //System.out.println("compute " + debug);
        return computeOne(irv, prm, criterion, gene_labels, feat_data, debug, Ic, Jc);
    }


    /**
     * @param irv
     * @param IcJc
     * @param prm
     * @param criterion
     * @param gene_labels
     * @param feat_data
     * @param debug
     * @return
     */
    public final static ArrayList computeList(InitRandVar irv, ArrayList IcJc,
                                              Parameters prm, Criterion criterion,
                                              String[] gene_labels, int[][] feat_data, boolean debug) {//throws Exception

        ArrayList ar = new ArrayList();
        for (int z = 0; z < IcJc.size(); z++) {
            int[][] get = (int[][]) IcJc.get(z);

            ar.add(computeOne(irv, prm, criterion, gene_labels, feat_data, debug, get[0], get[1]));
        }

        return ar;
    }

    /**
     * @param irv
     * @param prm
     * @param criterion
     * @param gene_labels
     * @param feat_data
     * @param debug
     * @param ic
     * @return
     */
    private static double[][] computeOne(InitRandVar irv, Parameters prm, Criterion criterion, String[] gene_labels, int[][] feat_data, boolean debug, int[] ic, int[] jc) {
        //System.out.println("compute " + debug);
        if (debug) {
            System.out.println("R: Ic<-c(" + MoreArray.toString(ic, ",") + ")");
            System.out.println("R: Jc<-c(" + MoreArray.toString(jc, ",") + ")");
        }
        recordBlock(ic, jc);
        //a TF score of zero must not stand in for one that cannot be computed. This failure ends the
        //run: it is not the undefined TF score of one block (undefinedTF), which a search passes by
        if (criterion.isTFCrit && irv.TFtargetmap == null)
            throw MinerFailure.score("the criterion " + MINER_STATIC.CRIT_LABELS[criterion.crit - 1] +
                    " is scored with TF, and no TF map is loaded", null, ic, jc, null, null);
        //if an assign fails R still holds the previous block, so the score would be for the wrong block
        boolean retjri = irv.Rengine.assign("Ic", ic);
        if (!retjri)
            throw MinerFailure.score("could not assign Ic in R", null, ic, jc, null, null);
        boolean retjri2 = irv.Rengine.assign("Jc", jc);
        if (!retjri2)
            throw MinerFailure.score("could not assign Jc in R", null, ic, jc, null, null);

        //case for only MEAN criteria
        if ((MINER_STATIC.CRIT_LABELS[criterion.crit - 1].contains("MEDRMEAN") ||
                MINER_STATIC.CRIT_LABELS[criterion.crit - 1].contains("MEDCMEAN") ||
                MINER_STATIC.CRIT_LABELS[criterion.crit - 1].contains("MEAN"))
            //&& MINER_STATIC.CRIT_LABELS[criterion.crit - 1].indexOf("_") == -1
        ) {
            prm.USE_MEAN = true;
            if (debug)
                System.out.println("computeOne usemean bf " + prm.USE_MEAN + "\t" + criterion.usemean);
            criterion.usemean = true;
            if (debug)
                System.out.println("computeOne usemean af " + prm.USE_MEAN + "\t" + criterion.usemean);
        }

        if (debug)
            System.out.println("prm.USE_MEAN " + prm.USE_MEAN + "\t" + criterion.usemean);

        String rcall = buildCritCallTotal(criterion.neednull, criterion.usemean, 0, criterion);  //prm.USE_MEAN

        if (debug) {
            System.out.println("ComputeCrit compute " + prm.crit.crit);
            System.out.println("ComputeCrit rcall " + rcall);
        }
        irv.onv.setCurNull(ic, jc, criterion);

        if (debug) {
            //System.out.println("R: " + rcall);
            System.out.println("runCrit: " + ic.length + "\t" + jc.length + "\t" +
                    BlockMethods.IcJctoijID(ic, jc));
            System.out.println("R: " + rcall);
        }

       /* if (debug) {
            System.out.println("runCrit isFEM " + criterion.isFEM);
            if (irv.onv.nullRegData != null)
                System.out.println("runCrit nullRegData " +
                        MoreArray.toString(irv.onv.nullRegData, ","));
            System.out.println("runCrit isFeatureCrit " + criterion.isFeatureCrit);
            if (irv.onv.nullFeatData != null) {
                System.out.println("runCrit nullFeatData " +
                        MoreArray.toString(irv.onv.nullFeatData, ","));
                //System.out.println("nullFeatData " + irv.Rengine.eval("nullFeatData"));
            }
        }*/

        recordCall(rcall);
        irv.Rexpr = irv.Rengine.eval(rcall);

        //a missing or malformed result ends the run: there is no fallback score
        double[][] scores = readScores(irv, rcall, ic, jc);
        recordRead();
        double[] crits = scores[0];
        double[] critsraw = scores[1];

        //TF criterion
        if (criterion.isTFCrit) {//irv.onv.meanTFNull != null &&
            //System.out.println("computing TF");
            TFCrit.Rank tf = TFCrit.rank(ic, irv.TFtargetmap, gene_labels, debug);
            //An undefined TF score is thrown here, like every score that cannot be computed: the
            //value must not reach the text of the R call below, and no NaN is left in a slot
            //for a caller that does not test it. The failure is marked, so that a miner can
            //pass a candidate of its search by; everywhere else it ends the run.
            if (tf.undefined != null)
                throw MinerFailure.undefinedTF("the TF score of the block is undefined: " + tf.undefined, ic, jc);
            critsraw[ValueBlock_STATIC.TF_IND] = tf.value;
            String minTFwnull = "pcauchy(" + critsraw[ValueBlock_STATIC.TF_IND] + ",nullTFData[1],nullTFData[2])";
            recordCall(minTFwnull);
            irv.Rexpr = irv.Rengine.eval(minTFwnull);
            if (debug)
                System.out.println("R: " + minTFwnull);
            crits[ValueBlock_STATIC.TF_IND] = readScalar(irv, minTFwnull, ic, jc, "TF");
            recordRead();

            if (debug) {
                System.out.println("TF_data " + ValueBlock_STATIC.TF_IND);
                System.out.println(crits[ValueBlock_STATIC.TF_IND]);
            }
        }

        //System.out.println("R Hamming raw " + critsraw[ValueBlock_STATIC.feat_IND]);
        //System.out.println("R Hamming p   " + crits[ValueBlock_STATIC.feat_IND]);

        //feature criterion
        if (feat_data != null && criterion.isFeatureCrit && !expectsFeatNull(criterion)) {
            //featnonull: no feature null table is expected, so R is not asked for a p-value and
            //the raw score stands. The two vectors are handed back as the calibrated branch
            //below hands them back (issue 22, not changed here): the raw score ends up in the
            //first vector returned, where the combined score reads it.
            critsraw = computeFeat(critsraw, ic, feat_data, debug);
            double[] swap = critsraw;
            critsraw = crits;
            crits = swap;
            if (debug) {
                System.out.println("feat_data " + ValueBlock_STATIC.feat_IND + " no null");
                MoreArray.printArray(crits);
                MoreArray.printArray(critsraw);
            }
        } else if (feat_data != null && criterion.isFeatureCrit) {
            ArrayList pass = new ArrayList();
            pass.add(critsraw);
            pass.add(crits);

            double[][] data = featWithNull(irv, pass, ic, jc, feat_data, debug, true);
            critsraw = data[0];//(double[]) pass.get(0);
            crits = data[1];//(double[]) pass.get(1);

            //critsraw[ValueBlock_STATIC.feat_IND] = data[0][0];
            //crits[ValueBlock_STATIC.feat_IND] = data[0][0];

            if (debug) {
                System.out.println("feat_data " + ValueBlock_STATIC.feat_IND);
                MoreArray.printArray(data[0]);
                MoreArray.printArray(data[1]);
            }
        } else if (debug) {
            System.out.println("ComputeCrit no feat " + (feat_data == null ? "no feat data" : "feat data") +
                    "\t" + criterion.isFeatureCrit);
        }

        if (debug) {
            System.out.println("criterion w null " + criterion.crit + "\t" + MINER_STATIC.CRIT_LABELS[criterion.crit - 1]);
            MoreArray.printArray(crits);
            System.out.println("criterion wo null " + criterion.crit + "\t" + MINER_STATIC.CRIT_LABELS[criterion.crit - 1]);
            MoreArray.printArray(critsraw);
        }

        recordDone();
        double[][] ret = {crits, critsraw};
        return ret;
    }

    /**
     * Starts the record of a score: the block, before anything is sent to R.
     *
     * @param ic
     * @param jc
     */
    private static void recordBlock(int[] ic, int[] jc) {
        //copies: the caller may change its arrays later
        record_genes = ic == null ? null : (int[]) ic.clone();
        record_exps = jc == null ? null : (int[]) jc.clone();
        record_calls = null;
        record_call = null;
        record_open = true;
    }

    /**
     * Records an R call of the score in progress, as it is sent.
     *
     * @param rcall
     */
    private static void recordCall(String rcall) {
        record_call = rcall;
        record_calls = record_calls == null ? rcall : record_calls + " then " + rcall;
    }

    /**
     * The result of the R call in progress was read: no R call is in progress now.
     */
    private static void recordRead() {
        record_call = null;
    }

    /**
     * @param criterion a feature criterion
     * @return false for featnonull, the feature criterion that is scored without a null table
     */
    private static boolean expectsFeatNull(Criterion criterion) {
        return !MINER_STATIC.CRIT_LABELS[criterion.crit - 1].contains("featnonull");
    }

    /**
     * The score in progress was computed.
     */
    private static void recordDone() {
        record_open = false;
    }

    /**
     * Forgets the record. Called when a run starts, and when a failure has been described.
     */
    public final static void clearRecord() {
        record_genes = null;
        record_exps = null;
        record_calls = null;
        record_call = null;
        record_open = false;
    }

    /**
     * @return true if a score was started and has not been computed: something was thrown on the way
     */
    public final static boolean scoring() {
        return record_open;
    }

    /**
     * @return the R call in progress for the recorded score, or null if none is: none was sent
     *         yet, or the result of the last one has been read
     */
    public final static String scoringCall() {
        return record_call;
    }

    /**
     * @return gene and experiment indices of the recorded score, or null
     */
    public final static int[][] scoringBlock() {
        if (record_genes == null && record_exps == null)
            return null;
        int[][] ret = {record_genes == null ? null : (int[]) record_genes.clone(),
                record_exps == null ? null : (int[]) record_exps.clone()};
        return ret;
    }

    /**
     * The R calls that were sent for the score of a block, in order. They are returned only if
     * that block is the one scored last, so a call is never reported for another block.
     *
     * @param genes
     * @param exps
     * @return the calls, or null
     */
    public final static String callsFor(int[] genes, int[] exps) {
        if (genes == null || exps == null || !Arrays.equals(genes, record_genes) || !Arrays.equals(exps, record_exps))
            return null;
        return record_calls;
    }


    /**
     * Reads the result of Critp.final. The result is valid when R returned a plain list of two
     * plain numeric vectors, each of length NUM_CRIT. Plain means no dim attribute and no class
     * attribute: a data frame, a list with dimensions or a list with a class is not such a list,
     * and a matrix, an array or a vector with a class is not such a vector, whatever its size.
     * Names are allowed. Validity is decided by structure only: zero is a valid value, and a
     * vector of zeros from a real evaluation is returned unchanged.
     *
     * @param irv
     * @param rcall the R call as sent
     * @param ic
     * @param jc
     * @return calibrated and raw criteria
     */
    private static double[][] readScores(InitRandVar irv, String rcall, int[] ic, int[] jc) {
        final REXP result = irv.Rexpr;
        if (result == null)
            throw MinerFailure.score("R returned no result", rcall, ic, jc, lastRError(irv), null);
        if (result.getType() != REXP.XT_VECTOR)
            throw MinerFailure.score("R returned " + REXP.xtName(result.getType()) + " instead of a list of two numeric vectors",
                    rcall, ic, jc, null, null);
        if (isDataFrame(result))
            throw MinerFailure.score("R returned a data frame instead of a list of two numeric vectors", rcall, ic, jc, null, null);
        if (classes(result) != null)
            throw MinerFailure.score("R returned a list of class " + classes(result) + " instead of a plain list of two numeric vectors",
                    rcall, ic, jc, null, null);
        if (dimensions(result) != null)
            throw MinerFailure.score("R returned a list with dimensions (" + dimensions(result) + ") instead of a plain list of two numeric vectors",
                    rcall, ic, jc, null, null);
        final RVector parts = result.asVector();
        if (parts == null || parts.size() != 2)
            throw MinerFailure.score("R returned a list of " + (parts == null ? 0 : parts.size()) +
                    " elements instead of two numeric vectors", rcall, ic, jc, null, null);
        double[][] ret = new double[2][];
        for (int k = 0; k < 2; k++) {
            final REXP part = parts.at(k);
            final String name = k == 0 ? "first" : "second";
            if (!isNumeric(part))
                throw MinerFailure.score("the " + name + " element of the R result is " +
                        (part == null ? "missing" : REXP.xtName(part.getType())) + " instead of a numeric vector",
                        rcall, ic, jc, null, null);
            if (dimensions(part) != null)
                throw MinerFailure.score("the " + name + " element of the R result is a matrix or an array (" + dimensions(part) +
                        ") instead of a plain numeric vector", rcall, ic, jc, null, null);
            if (classes(part) != null)
                throw MinerFailure.score("the " + name + " element of the R result has class " + classes(part) +
                        " instead of being a plain numeric vector", rcall, ic, jc, null, null);
            final double[] vals = numericValues(part);
            if (vals == null || vals.length != ValueBlock_STATIC.NUM_CRIT)
                throw MinerFailure.score("the " + name + " element of the R result has length " +
                        (vals == null ? 0 : vals.length) + " instead of " + ValueBlock_STATIC.NUM_CRIT,
                        rcall, ic, jc, null, null);
            ret[k] = vals;
        }
        return ret;
    }

    /**
     * Reads the single p-value of the TF or the feature criterion. The result is valid when R
     * returned exactly one plain numeric value, read by JRI type. A matrix or an array is not
     * one, a 1 by 1 matrix included, and neither is a value with a class attribute. A name is
     * allowed. Validity is decided by structure only: zero is a valid value, an integer is read
     * as that number, and NaN is returned as it is.
     *
     * @param irv
     * @param rcall the R call as sent
     * @param ic
     * @param jc
     * @param what  TF or feature
     * @return
     */
    private static double readScalar(InitRandVar irv, String rcall, int[] ic, int[] jc, String what) {
        final REXP result = irv.Rexpr;
        if (result == null)
            throw MinerFailure.score("R returned no result for the " + what + " criterion", rcall, ic, jc, lastRError(irv), null);
        if (!isNumeric(result))
            throw MinerFailure.score("R returned " + REXP.xtName(result.getType()) + " instead of one numeric value for the " +
                    what + " criterion", rcall, ic, jc, null, null);
        if (dimensions(result) != null)
            throw MinerFailure.score("R returned a matrix or an array (" + dimensions(result) + ") instead of one numeric value for the " +
                    what + " criterion", rcall, ic, jc, null, null);
        if (classes(result) != null)
            throw MinerFailure.score("R returned a value of class " + classes(result) + " instead of one plain numeric value for the " +
                    what + " criterion", rcall, ic, jc, null, null);
        final double[] vals = numericValues(result);
        if (vals == null || vals.length != 1)
            throw MinerFailure.score("R returned " + (vals == null ? 0 : vals.length) + " values instead of one for the " +
                    what + " criterion", rcall, ic, jc, null, null);
        return vals[0];
    }

    /**
     * @param x
     * @return true if x is an R double or integer vector
     */
    private static boolean isNumeric(REXP x) {
        return x != null && (x.getType() == REXP.XT_ARRAY_DOUBLE || x.getType() == REXP.XT_ARRAY_INT);
    }

    /**
     * @param x a result from R
     * @return its dimensions as text when it carries a dim attribute, as a matrix and an array
     *         do, or null for a plain vector
     */
    private static String dimensions(REXP x) {
        final REXP dim = x.getAttribute("dim");
        if (dim == null)
            return null;
        final int[] d = dim.asIntArray();
        if (d == null)
            return "dim";
        StringBuffer sb = new StringBuffer("dim ");
        for (int i = 0; i < d.length; i++)
            sb.append(i == 0 ? "" : " x ").append(d[i]);
        return sb.toString();
    }

    /**
     * @param x a result from R
     * @return the names in its class attribute, separated by commas, or null when it has no
     *         class attribute. The implicit class of a plain vector or list is not an attribute.
     */
    private static String classes(REXP x) {
        final REXP cls = x.getAttribute("class");
        if (cls == null)
            return null;
        final String[] names = cls.asStringArray();
        if (names == null || names.length == 0)
            return "(unnamed)";
        StringBuffer sb = new StringBuffer();
        for (int i = 0; i < names.length; i++)
            sb.append(i == 0 ? "" : ",").append(names[i]);
        return sb.toString();
    }

    /**
     * @param x a result from R
     * @return true if its class is data.frame
     */
    private static boolean isDataFrame(REXP x) {
        final REXP cls = x.getAttribute("class");
        final String[] names = cls == null ? null : cls.asStringArray();
        for (int i = 0; names != null && i < names.length; i++)
            if ("data.frame".equals(names[i]))
                return true;
        return false;
    }

    /**
     * @param x an R double or integer vector
     * @return its values, NA_integer_ as NaN
     */
    private static double[] numericValues(REXP x) {
        if (x.getType() == REXP.XT_ARRAY_DOUBLE)
            return x.asDoubleArray();
        final int[] ints = x.asIntArray();
        if (ints == null)
            return null;
        double[] vals = new double[ints.length];
        for (int i = 0; i < ints.length; i++)
            vals[i] = ints[i] == Integer.MIN_VALUE ? Double.NaN : ints[i];//NA_integer_
        return vals;
    }

    /**
     * R's last error message, asked for only after an evaluation returned nothing.
     *
     * @param irv
     * @return the message, or null
     */
    private static String lastRError(InitRandVar irv) {
        try {
            final REXP msg = irv.Rengine.eval("geterrmessage()");
            return msg == null ? null : msg.asString();
        } catch (Exception e) {
            return null;
        }
    }

    /**
     * @param data
     * @return
     */
    public final static double[][] computeFeatWithNull(InitRandVar irv, ArrayList data, int[] Ic, int[][] feat_data, boolean debug) {
        return computeFeatWithNull(irv, data, Ic, null, feat_data, debug);
    }

    /**
     * @param data
     * @param Jc   experiments of the block, reported if the read fails
     * @return
     */
    public final static double[][] computeFeatWithNull(InitRandVar irv, ArrayList data, int[] Ic, int[] Jc, int[][] feat_data, boolean debug) {
        //a direct call never writes to the record, whatever state an earlier evaluation left it in
        return featWithNull(irv, data, Ic, Jc, feat_data, debug, false);
    }

    /**
     * @param data
     * @param Jc     experiments of the block, reported if the read fails
     * @param record true only for the call from computeOne: the pcauchy call then joins the
     *               record of the evaluation computeOne started
     * @return
     */
    private static double[][] featWithNull(InitRandVar irv, ArrayList data, int[] Ic, int[] Jc, int[][] feat_data, boolean debug, boolean record) {

        double[] critsraw = (double[]) data.get(0);
        double[] crits = (double[]) data.get(1);

        int[][] passdata = ValueBlockPre.getDataCore(Ic, feat_data);
        //invert Hamming distance
        double h = 1.0 / (stat.meanPairHamming(passdata) + 1.0);
        //System.out.println("Java Hamming raw " + h);
        critsraw[ValueBlock_STATIC.feat_IND] = h;//TFCrit.getTF8merRank(Ic, irv.TFtargetmap, gene_labels, debug);
        String s = "pcauchy(" + critsraw[ValueBlock_STATIC.feat_IND] + ",nullFeatData[1],nullFeatData[2])";
        if (record)
            recordCall(s);
        irv.Rexpr = irv.Rengine.eval(s);
        if (debug)
            System.out.println("R: " + s);
        double hp = readScalar(irv, s, Ic, Jc, "feature");
        if (record)
            recordRead();
        //System.out.println("Java Hamming p   " + hp);
        crits[ValueBlock_STATIC.feat_IND] = hp;


        double[][] ret = {crits, critsraw};
        return ret;
    }


    /**
     * @param critsraw
     * @return
     */
    public final static double[] computeFeat(double[] critsraw, int[] Ic, int[][] feat_data, boolean debug) {

        int[][] passdata = ValueBlockPre.getDataCore(Ic, feat_data);
        //invert Hamming distance
        double h = 1.0 / (stat.meanPairHamming(passdata) + 1.0);
        //System.out.println("Java Hamming raw " + h);
        critsraw[ValueBlock_STATIC.feat_IND] = h;//TFCrit.getTF8merRank(Ic, irv.TFtargetmap, gene_labels, debug);

        return critsraw;
    }

    /**
     * @param usenull
     * @param usemean
     * @param meanonly
     * @param thiscrit
     * @return
     */
    public final static String buildCritCallTotal(boolean[] usenull, boolean usemean,
                                                  int meanonly, Criterion thiscrit) {//int[] addindex, int geneorexp,
        //System.out.println("buildCritCallTotal " + MINER_STATIC.CRIT_LABELS[set - 1] + "\t" + set);
        //String s1 = "";
        //if (addindex != null && addindex.length > 0)
        //    s1 = MoreArray.toString(addindex, ",");

        String neednull_bool = "c(";
        for (int i = 0; i < usenull.length; i++) {
            neednull_bool += usenull[i] ? "TRUE" : "FALSE";
            if (i < usenull.length - 1)
                neednull_bool += ",";
        }
        neednull_bool += ")";

        String s = null;
        try {
            s = "Critp.final(" +
                    "Ic," +
                    "Jc," +
                    //"addindex=c(" + s1 + ")," +
                    //"geneorexp=" + geneorexp + "," +
                    //"expr_data," +
                    //"interact_data," +
                    "nullMeanData," +
                    "nullMSEData," +
                    "nullRegData," +
                    "nullBinaryData," +
                    "nullKendData," +
                    "nullCorData," +
                    "nullEucData," +
                    "nullSpearData," +
                    "nullInteractData," +
                    //"nullFeatData," +
                    //"feat_data," +
                    //"useNull=" + (usenull ? "TRUE" : "FALSE") + "," +
                    "useNull=" + neednull_bool + "," +
                    "ECindex=" + thiscrit.expr_mean_crit + "," +
                    "ERegindex=" + thiscrit.expr_reg_crit + "," +
                    "KendARCind=" + (thiscrit.KENDALLIndex) + "," +
                    "Corindex=" + thiscrit.CORIndex + "," +
                    "Eucindex=" + thiscrit.EUCIndex + "," +
                    "Spearindex=" + thiscrit.SPEARIndex + "," +
                    "UseExprMean=" + (meanonly == 1 || usemean ? "TRUE" : "FALSE") + "," +//|| thiscrit.expr_mean_axis != -1
                    "MeanARCind=" + (meanonly == 1 || usemean ? thiscrit.expr_mean_axis : -1) + "," +//usemean ?
                    "ARCind=" + thiscrit.expr_mse_axis + "," +
                    "RegARCind=" + thiscrit.expr_reg_axis + "," +
                    "BinaryARCind=" + thiscrit.binary_axis + "," +
                    "InterI=" + (thiscrit.isInteractCrit ? "TRUE" : "FALSE") + "," +
                    //"FeatI=" + (thiscrit.isFeatureCrit ? "TRUE" : "FALSE") + "," +
                    "Invert=" + thiscrit.isNoninvert + "," +
                    "meanOnly=" + meanonly + "," +
                    "useAbs=c(" + MoreArray.toString(thiscrit.useAbs, ",") + ")," +
                    "frxnsign=" + (thiscrit.useFrxnSign ? "T" : "F") + ")";
        } catch (Exception e) {
            //The process ends here, in place, through the one exit path: the trace on standard
            //output, one failure line on standard error, R ended, status 1. The stage is given
            //here, because the exit path would say "outside the search".
            e.printStackTrace(System.out);
            MinerFailure.exitProcess(new MinerFailure(MinerFailure.EXIT_RUN_FAILED, "building the R call",
                    "the R call of the criterion could not be built: " + MinerFailure.describe(e), null, null, null, e));
        }
        return s;
    }
}
