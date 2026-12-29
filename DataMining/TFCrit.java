package DataMining;

import mathy.SimpleMatrix;
import mathy.stat;
import util.StringUtil;

import java.util.ArrayList;

/**
 * The TF criterion of a block of genes, from a map of TF ranks.
 * <p/>
 * The score of a block is 1 minus the mean of the two smallest mean ranks of a TF over its
 * genes: the mean of its top two TFs, ties included. A map of two or more TFs needs two of
 * them with a mean rank for the block; a map of one TF gives 1 minus that mean.
 * <p/>
 * Neither method ends the process, and neither returns a number that stands in for a score
 * that could not be computed. What cannot be looked up is thrown; a score that cannot be
 * computed is undefined, which rank() says with its reason and getTF8merRank with NaN.
 * <p/>
 * Limits, where the map has empty cells:
 * - The number of TFs that have a mean rank differs from block to block, so one block
 *   chooses its two smallest among more TFs than another.
 * - A TF with values for few of the genes of a block has a mean that spreads more than one
 *   with values for all of them, so it is among the two smallest more often.
 * - The null of the criterion is taken by the number of genes of the block. It follows
 *   neither the number of those genes that are in the map nor the number of TFs that have a
 *   mean for them.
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
         * order of the places: two columns, or the one column of a map of one TF. Where two
         * TFs have the same mean, the one in the earlier column comes first. Empty when the
         * score is undefined.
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
     * Considers the top 2 TFs, ties included
     * <p/>
     * The rows of the map are genes and its columns are TFs. For every TF the mean rank over
     * the genes of the block that are in the map is taken; a cell that is no number is left
     * out of its mean. A TF with no value for any of those genes has no mean, and neither has
     * one whose ranks for them hold both infinities: it takes no place, in whatever column of
     * the map it stands.
     * <p/>
     * The two places are the two smallest means, ties included: the first place is the
     * smallest mean, and the second is the smallest mean of the other TFs, whether or not it
     * equals the first. Of TFs with the same mean the one in the earlier column takes the
     * place. The score is 1 minus the mean of the two places, so two TFs at one mean m give
     * 1 - m, a small change of a rank makes a small change of the score, and a rank that
     * gets smaller never lowers it. That holds for a rank that is there. An empty cell that
     * gets a rank can lower the score, because the mean of its TF then counts a value that
     * it left out before.
     * <p/>
     * The number of columns of the map decides how many places there are, not the number of
     * TFs that have a mean for the block. A map of two or more TFs has two places and needs
     * two TFs with a mean. A map of one TF has one place, and the score is 1 minus that mean.
     * <p/>
     * The score is undefined, and no number is given for it, when
     * - none of the genes of the block is in the map, or
     * - no TF has a mean for its genes that are in the map, or
     * - the map has two or more TFs and one of them only has a mean for those genes, or
     * - the result is not a finite number, as with an infinite rank in one of the places.
     * <p/>
     * The limits that come with empty cells in the map are in the comment of the class.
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
        //A TF with no value for any gene of the block has no mean rank and takes no place, in
        //whatever column it stands.
        int valued = 0;
        for (int i = 0; i < all.length; i++)
            if (!Double.isNaN(all[i]))
                valued++;
        if (valued == 0)
            return new Rank(Double.NaN, "no TF of the map has a value for any of the " + data.size() + " genes of the block that are in it", new int[0], data.size(), notfound);
        //The columns of the map decide how many places there are: two in a map of two or more
        //TFs, one in a map of one TF. A map with two places needs two TFs with a mean. A score
        //from one place is not on the scale of a score from two, so none is given.
        int places = Math.min(MAX_NUM_TF, all.length);
        if (valued < places)
            return new Rank(Double.NaN, "only 1 of the " + all.length + " TFs of the map has a mean rank over the " + data.size() +
                    " genes of the block that are in it, and the score takes the two smallest", new int[0], data.size(), notfound);

        //The places, by column: the smallest mean, then the smallest mean of the other TFs,
        //whether or not it equals the first. A mean takes a place from another only when it is
        //smaller, so of TFs with the same mean the one in the earlier column comes first.
        int first = -1, second = -1;
        for (int i = 0; i < all.length; i++) {
            if (Double.isNaN(all[i]))
                continue;
            if (first == -1 || all[i] < all[first]) {
                second = first;
                first = i;
            } else if (second == -1 || all[i] < all[second])
                second = i;
        }
        double[] minranks = places == 1 ? new double[]{all[first]} : new double[]{all[first], all[second]};

        //1 minus the mean of the places, as before
        double v = 1.0 - stat.avg(minranks);
        if (Double.isNaN(v) || Double.isInfinite(v)) {
            String ranks = "";
            for (int i = 0; i < places; i++)
                ranks += (i == 0 ? "" : ", ") + minranks[i];
            return new Rank(Double.NaN, "the mean ranks of its " + data.size() + " genes in the TF map give no finite score: the smallest mean ranks found are " + ranks,
                    new int[0], data.size(), notfound);
        }

        //the TFs of the places, by their columns in the map
        int[] tfs = places == 1 ? new int[]{first} : new int[]{first, second};
        return new Rank(v, null, tfs, data.size(), notfound);
    }

    /**
     * Computes the minimum avg. TF rank; see rank().
     *
     * @param genes
     * @param TFtargetmap
     * @param gene_labels
     * @param debug
     * @return the score, or NaN when the score is undefined, for any of the causes rank()
     *         lists: no gene of the block in the map, no TF with a mean, one TF with a mean in
     *         a map of two or more, or a result that is not a finite number. A caller that
     *         needs the reason calls rank().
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
     *         map: two labels, or one for a map of one TF, and none when the score is
     *         undefined. Two TFs with the same mean are both named, the earlier column first.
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
