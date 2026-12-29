package DataMining;

import mathy.SimpleMatrix;
import mathy.stat;
import util.MoreArray;
import util.StringUtil;

import java.util.ArrayList;

/**
 * The TF criterion of a block of genes, from a map of TF ranks.
 * <p/>
 * Neither method ends the process, and neither returns a number that stands in for a score
 * that could not be computed. What cannot be looked up is thrown; a score that cannot be
 * computed is undefined, which rank() says with its reason and getTF8merRank with NaN.
 * <p/>
 * User: marcin
 * Date: Oct 20, 2010
 * Time: 4:49:50 PM
 */
public class TFCrit {

    public final static int MAX_NUM_TF = 2;

    /**
     * What the computation gives for one block.
     */
    public final static class Rank {
        /**
         * The score, or NaN when it is undefined.
         */
        public final double value;
        /**
         * Null, or why the score is undefined.
         */
        public final String undefined;
        /**
         * The columns of the map, counted from 0, whose mean ranks took the places, in the
         * order of the places. Empty when the score is undefined.
         */
        public final int[] tfs;
        /**
         * How many genes of the block are in the map, and how many are not.
         */
        public final int found, notfound;

        private Rank(double value, String undefined, int[] tfs, int found, int notfound) {
            this.value = value;
            this.undefined = undefined;
            this.tfs = tfs;
            this.found = found;
            this.notfound = notfound;
        }
    }

    /**
     * Computes the minimum avg. TF rank: the one computation behind getTF8merRank and
     * getTF8merRankList.
     * Assumes the input data is ranked in descending order, i.e. highest values ranked highest.
     * <p/>
     * Based on McCord et al.
     * 8mer binding ranks for 131 yeast TFs
     * Considers the top 2 TFs
     * <p/>
     * The rows of the map are genes and its columns are TFs. For every TF the mean rank over
     * the genes of the block that are in the map is taken; a cell that is no number is left
     * out of its mean. A TF with no value for any of those genes has no mean: it is left out,
     * in whatever column of the map it stands, and the score is that of the map without it.
     * The first place is the smallest mean. The second place is the smallest mean that is
     * left when every TF with the mean of the first place is taken away. The score is 1 minus
     * the mean of the places that exist: with one TF, or with every TF at one mean m, there
     * is no second place and the score is 1 - m.
     * <p/>
     * The score is undefined, and no number is given for it, when
     * - none of the genes of the block is in the map, or
     * - no TF has a value for any of its genes that are in the map, or
     * - the result is not a finite number, as with an infinite rank among the smallest means.
     * <p/>
     * What cannot be looked up is thrown as an IllegalArgumentException that says what is
     * missing: no genes, no gene labels, a gene of the block outside the labels or without a
     * label, no map, a map without gene labels. The caller's failure path reports it.
     *
     * @param genes       the genes of the block, counted from 1
     * @param TFtargetmap
     * @param gene_labels the labels of all genes of the data
     * @param debug
     * @return the score, or why it is undefined
     */
    public final static Rank rank(int[] genes, SimpleMatrix TFtargetmap, String[] gene_labels, boolean debug) {
        if (genes == null)
            throw new IllegalArgumentException("the TF score cannot be computed: the block has no list of genes");
        if (gene_labels == null)
            throw new IllegalArgumentException("the TF score cannot be computed: there are no gene labels");
        if (TFtargetmap == null)
            throw new IllegalArgumentException("the TF score cannot be computed: there is no TF map");
        if (TFtargetmap.ylabels == null)
            throw new IllegalArgumentException("the TF score cannot be computed: the TF map has no gene labels");

        ArrayList data = new ArrayList();
        int notfound = 0;
        for (int i = 0; i < genes.length; i++) {
            int g = genes[i];
            if (g < 1 || g > gene_labels.length)
                throw new IllegalArgumentException("the TF score cannot be computed: gene " + g + " of the block is outside the " +
                        gene_labels.length + " gene labels");
            if (gene_labels[g - 1] == null)
                throw new IllegalArgumentException("the TF score cannot be computed: gene " + g + " of the block has no label");
            int index = StringUtil.getFirstEqualsIndex(TFtargetmap.ylabels, gene_labels[g - 1]);
            if (index != -1)
                data.add(TFtargetmap.data[index]);
            else
                notfound++;
        }

        if (debug)
            if (notfound != 0)
                System.out.println("getTF8merRank notfound " + notfound + " out of " + genes.length);

        //no gene in the map: there is nothing to take a mean of, and no score
        if (data.size() == 0)
            return new Rank(Double.NaN, "none of the " + genes.length + " genes of the block is in the TF map", new int[0], 0, notfound);

        //data is rank-based so looking for minimum values
        //mean values for TFs across that gene set
        double[] all = stat.arraySampAvg(data);
        //A TF with no value for any gene of the block has no mean rank and takes no place. It is
        //left out before the places are found, in whatever column it stands, so the score is
        //that of the map without it. With a value for every TF the means are searched as they are.
        int valued = 0;
        for (int i = 0; i < all.length; i++)
            if (!Double.isNaN(all[i]))
                valued++;
        if (valued == 0)
            return new Rank(Double.NaN, "no TF of the map has a value for any of the " + data.size() + " genes of the block that are in it", new int[0], data.size(), notfound);
        double[] avg = all;
        if (valued < all.length) {
            avg = new double[valued];
            int k = 0;
            for (int i = 0; i < all.length; i++)
                if (!Double.isNaN(all[i]))
                    avg[k++] = all[i];
        }
        double[] minranks = new double[MAX_NUM_TF];
        int places = 1;
        //find min value
        minranks[0] = stat.findMin(avg);
        for (int i = 1; i < MAX_NUM_TF; i++) {
            //remove previous value from consideration (only valid for case = 2)
            int index = MoreArray.getArrayInd(avg, minranks[i - 1]);
            while (index != -1) {
                avg = MoreArray.remove(avg, index);
                index = MoreArray.getArrayInd(avg, minranks[i - 1]);
            }
            if (avg.length == 0) {
                if (debug)
                    System.out.println("all TF ranks removed");
                break;
            }
            minranks[i] = stat.findMin(avg);
            places++;
        }

        //the mean over the places that exist; no 0 stands in for a place that does not
        double[] exist = minranks;
        if (places < MAX_NUM_TF) {
            exist = new double[places];
            System.arraycopy(minranks, 0, exist, 0, places);
        }
        double v = 1.0 - stat.avg(exist);
        if (Double.isNaN(v) || Double.isInfinite(v)) {
            String ranks = "";
            for (int i = 0; i < places; i++)
                ranks += (i == 0 ? "" : ", ") + minranks[i];
            return new Rank(Double.NaN, "the mean ranks of its " + data.size() + " genes in the TF map give no finite score: the smallest mean ranks found are " + ranks,
                    new int[0], data.size(), notfound);
        }

        //the TFs of the places, by their columns in the map; a place that is no number has no TF
        int[] tfs = new int[places];
        int named = 0;
        for (int i = 0; i < places; i++) {
            int column = MoreArray.getArrayInd(all, minranks[i]);
            if (column != -1)
                tfs[named++] = column;
        }
        if (named < places) {
            int[] fewer = new int[named];
            System.arraycopy(tfs, 0, fewer, 0, named);
            tfs = fewer;
        }
        return new Rank(v, null, tfs, data.size(), notfound);
    }

    /**
     * Computes the minimum avg. TF rank; see rank().
     *
     * @param genes
     * @param TFtargetmap
     * @param gene_labels
     * @param debug
     * @return the score, or NaN when the score is undefined: none of the genes of the block is
     *         in the map, or the result is not a finite number. A caller that needs the reason
     *         calls rank().
     */
    public final static double getTF8merRank(int[] genes, SimpleMatrix TFtargetmap, String[] gene_labels, boolean debug) {
        return rank(genes, TFtargetmap, gene_labels, debug).value;
    }


    /**
     * Computes the minimum avg. TF rank; see rank().
     *
     * @param genes
     * @param TFtargetmap
     * @param gene_labels
     * @param debug
     * @return a list of the score, a Double, which is NaN when the score is undefined, and
     *         after it the labels of the TFs that took the places, by their columns in the
     *         map. There are as many labels as there are places: none when the score is
     *         undefined, one when there is no second place.
     */
    public final static ArrayList getTF8merRankList(int[] genes, SimpleMatrix TFtargetmap, String[] gene_labels, boolean debug) {
        Rank r = rank(genes, TFtargetmap, gene_labels, debug);
        ArrayList ret = new ArrayList();
        ret.add(r.value);
        for (int i = 0; i < r.tfs.length; i++) {
            System.out.println("getTF8merRank " + i + "\t" + r.tfs[i]);
            ret.add(TFtargetmap.xlabels[r.tfs[i]]);
        }
        return ret;
    }
}
