package DataMining;

import org.rosuda.JRI.REXP;
import org.rosuda.JRI.RVector;
import org.rosuda.JRI.Rengine;
import util.MoreArray;

import java.util.ArrayList;

/**
 * User: marcinjoachimiak
 * Date: Jun 8, 2007
 * Time: 11:34:19 AM
 */
public class MoveParams {

    boolean debug = false;

    /*"g-",
      "g+",
      "e-",
      "e+"*/

    /*Single string form of possible MOVE_TYPES*/
    ArrayList[] possible_move_list;
    /*List of string representations for possible MOVE_TYPES*/
    ArrayList pMoveStrings;
    /*List of string representations of old MOVE_TYPES*/
    //ArrayList OldMovesStrBlockId;
    /* probability of addition move*/
    double pA;
    /* probability of gene move*/
    double pG;
    /* probability of batch move*/
    double pBatch;
    /* keeps track of which MOVE_TYPES get tried on this particular prev_block try */
    int[] tried_moves;
    /* index that is tested if it is NA or not */
    //double[] IpC;
    /* 0 = Delete, 1 = ADD */
    int Delete_or_Add;
    int Single_or_Batch;
    /* 0 = Experiment, 1 = Gene */
    int Experiment_or_Gene;

    String move_type;

    /*"g-",
     "g+",
     "e-",
     "e+"*/
    int[] possible_move_types;
    int move_count = 0;

    boolean stop = false;
    /*What the stage has done: accepted moves, the shaves among them that were not better, and proposals.*/
    int accepted, shaves, proposals;
    /*Whether a candidate of the current block had a score.*/
    boolean scored;
    /*The pairs of mode and direction proposed for the current block.*/
    boolean[][] proposed = new boolean[2][4];

    String current_move_class;

    //boolean inPlateau;
    //boolean donePlateau;
    boolean exp_shaving;
    boolean gene_shaving;
    boolean exp_growing;
    boolean gene_growing;

    int moveIndex = -1;

    String unit_moveSeq;


    /**
     *
     */
    public MoveParams() {
        init();
    }

    /**
     * @param prm
     */
    public MoveParams(Parameters prm, boolean d) {
        init();
        //PA = prm.PA;
        pA = prm.INITPA;
        //PG = prm.PG;
        pG = prm.INITPG;
        pBatch = prm.PBATCH;
        //System.out.println("MoveParams MoveParams "+PA+"\t"+PG);
        current_move_class = prm.move_class;

        debug = d;
    }


    /**
     *
     */
    public void init() {
        possible_move_list = MoreArray.initArrayListArray(2);
        //OldMovesStrBlockId = new ArrayList();
        pMoveStrings = new ArrayList();
        pA = MINER_STATIC.DEFAULT_pA;
        pG = MINER_STATIC.DEFAULT_pG;
        pBatch = 0.5;
        if (debug)
            System.out.println("MoveParams init " + pA + "\t" + pG + "\t" + pBatch);
        tried_moves = new int[4];
        stop = false;
        move_count = 0;
        move_type = null;
        initMoveDirections();
        possible_move_types = null;
        current_move_class = null;
        //inPlateau = false;
        //donePlateau = false;
        gene_shaving = false;
        exp_shaving = false;
        gene_growing = false;
        exp_growing = false;

        moveIndex = -1;

        unit_moveSeq = "";
    }

    /**
     *
     */
    public void initMoveDirections() {
        Delete_or_Add = -1;
        Single_or_Batch = -1;
        Experiment_or_Gene = -1;
    }

    void clearProposal() {
        move_type = null;
        moveIndex = -1;
        possible_move_list = null;
        pMoveStrings = new ArrayList();
    }

    /**
     * Shaving leaves only the deletions on the axes that are above their maximum. It does not
     * make a deletion possible that the mask has ruled out.
     */
    void shave(boolean genes, boolean exps) {
        gene_shaving = genes;
        exp_shaving = exps;
        if (!genes && !exps)
            return;
        for (int i = 0; i < 4; i++) {
            if (!(i == 0 && genes || i == 2 && exps)) {
                possible_move_types[i] = -1;
                tried_moves[i] = 1;
            }
        }
    }

    /**
     * The hard limits for the block that a move leads to: the size limits, the fixed axes and the
     * protected members. They are tested on the axis that the move changes.
     *
     * @param move    index in MINER_STATIC.MOVE_TYPES
     * @param from    members of the axis before the move
     * @param to      members after the move
     * @param initial members of the initial block, which a growing axis keeps
     */
    static boolean allowed(Parameters prm, int move, int[] from, int[] to, int[] initial) {
        boolean genes = move < 2;
        if (genes ? prm.FIX_GENES : prm.FIX_EXPS)
            return false;
        if (move == 1 || move == 3)
            return prm.OVERRIDE_SHAVING || to.length <= (genes ? prm.IMAX : prm.JMAX);
        if (to.length < (genes ? prm.IMIN : prm.JMIN))
            return false;
        //the protected members are those that deletableIds leaves out
        return !(genes ? prm.GENE_GROW : prm.EXP_GROW)
                || to.length - deletableIds(to, initial).length == from.length - deletableIds(from, initial).length;
    }

    /**
     * Why the stage has ended, for the block it has ended on.
     */
    String endReason(boolean sample_used_up) {
        //with N_BLOCK 0 the stage never looks at a block
        if (possible_move_types == null)
            return "no block";
        if (gene_shaving || exp_shaving)
            return "shaving blocked";
        boolean legal = false;
        for (int type : possible_move_types)
            legal |= type != -1;
        if (!legal)
            return "no legal move";
        if (sample_used_up)
            return "mixed sample used up";
        return scored ? "no better move" : "no candidate with a score";
    }

    String summary(String search_end, boolean sample_used_up) {
        return accepted + " moves accepted, " + shaves + " of them forced shaves, " + proposals + " proposals; ended by: "
                + (search_end != null ? search_end : endReason(sample_used_up));
    }

    boolean hasCandidates() {
        return possible_move_list != null &&
                (!possible_move_list[0].isEmpty() || !possible_move_list[1].isEmpty());
    }

    /** An empty R list is a normal result. A failed evaluation is not. */
    static RVector batchGroups(REXP result, String call) {
        RVector groups = result == null ? null : result.asVector();
        if (groups == null)
            throw new IllegalStateException("Expected an R list from " + call);
        return groups;
    }

    /**
     * @param prm
     */
    public void nonInitpApG(Parameters prm) {
        pA = prm.PA;
        pG = prm.PG;
        if (debug)
            System.out.println("MoveParams nonInitpApG " + pA + "\t" + pG);
    }

    /**
     * @return
     */
    public String toString() {
        String ret = "";
        ret += "possible_move_list\n";
        if (possible_move_list != null) {
            if (possible_move_list[0] != null)
                ret += possible_move_list[0].size() + "\n";
            if (possible_move_list[1] != null)
                ret += possible_move_list[1].size() + "\n";
        } else
            ret += "possible_move_list is null\n";

        /*  ret += "OldMovesStrBlockId\n";
if (OldMovesStrBlockId != null) {
    ret += OldMovesStrBlockId.size() + "\n";
} else
    ret += "OldMovesStrBlockId is null\n";*/

        ret += "PA\n";
        ret += "" + pA + "\n";
        ret += "PG\n";
        ret += "" + pG + "\n";
        ret += "PBATCH\n";
        ret += "" + pBatch + "\n";
        ret += "tried_moves\n";
        ret += MoreArray.toString(tried_moves) + "\n";
        ret += "Move directions\n";
        ret += Single_or_Batch + "\t" + Experiment_or_Gene + "\n";
        ret += "current_move_class " + current_move_class + "\n";
        //ret += "inPlateau " + inPlateau + "\n";
        //ret += "donePlateau " + donePlateau + "\n";
        ret += "exp_shaving " + exp_shaving + "\n";
        return ret;
    }

    /**
     *
     */
    public void printOut() {
        System.out.println("MoveParams " + toString());
    }


    public boolean isExpAdd() {
        return possible_move_types[3] != 4;
    }


    public boolean canDelGenes() {
        return possible_move_types[0] == 1 && tried_moves[0] == 0;
    }

    public boolean canAddGenes() {
        return possible_move_types[1] == 2 && tried_moves[1] == 0;
    }

    public boolean canDelExps() {
        return possible_move_types[2] == 3 && tried_moves[2] == 0;
    }

    public boolean canAddExps() {
        return possible_move_types[3] == 4 && tried_moves[3] == 0;
    }


    /**
     * Tests if there are any move types left to try.
     *
     * @return
     */
    public boolean moreMoves() {
        if (debug) {
            System.out.println("moreMoves b/f");
            MoreArray.printArray(tried_moves);
        }
        for (int i = 0; i < tried_moves.length; i++) {
            if (possible_move_types[i] == -1) {
                tried_moves[i] = 1;
                if (debug)
                    System.out.println("moreMoves move not possible " + i + "\t" + possible_move_types[i]);
            }
        }
        if (debug) {
            System.out.println("moreMoves a/f");
            MoreArray.printArray(tried_moves);
        }

        for (int i = 0; i < tried_moves.length; i++) {
            if (tried_moves[i] == 0) {
                return true;
            }
        }
        return false;
    }

    /**
     * @param prmpA
     * @param prmpG
     */
    public void resetpApG(double prmpA, double prmpG) {
        pA = !Double.isNaN(prmpA) ? prmpA : MINER_STATIC.DEFAULT_pA;
        pG = !Double.isNaN(prmpG) ? prmpG : MINER_STATIC.DEFAULT_pG;
    }

    /**
     * @param prmpA
     */
    public void resetpA(double prmpA) {
        pA = !Double.isNaN(prmpA) ? prmpA : MINER_STATIC.DEFAULT_pA;
    }

    /**
     * @param prmpG
     */
    public void resetpG(double prmpG) {
        pG = !Double.isNaN(prmpG) ? prmpG : MINER_STATIC.DEFAULT_pG;
    }

    /**
     * @param Reng
     */
    public void makepG(Rengine Reng) {
        if (debug)
            System.out.println("makepG");
        String s2 = "rbinom(1, 1, " + pG + ")";
        if (debug)
            System.out.println("R: " + s2);
        final int pGval = readBinaryDraw(Reng.eval(s2), s2);
        if (debug)
            System.out.println("pGval " + pGval);
        Experiment_or_Gene = pGval;
    }

    /**
     * @param Reng
     */
    public void makepA(Rengine Reng) {
        if (debug)
            System.out.println("makepA");
        String s = "rbinom(1, 1, " + pA + ")";
        if (debug)
            System.out.println("R: " + s);
        final int pAval = readBinaryDraw(Reng.eval(s), s);
        if (debug)
            System.out.println("pAval " + pAval);
        Delete_or_Add = pAval;
    }

    /**
     * Growth protects the initial IDs but allows later additions to be removed.
     * Preserve the order within each deletion group returned by R.
     */
    static int[] deletableIds(int[] ids, int[] initial) {
        int[] allowed = new int[ids.length];
        int count = 0;
        for (int id : ids) {
            if (!mathy.stat.testRemove(initial, id))
                allowed[count++] = id;
        }
        return java.util.Arrays.copyOf(allowed, count);
    }

    /**
     * Reads one binomial draw (0 or 1) returned by R through JRI.
     * rbinom returns an R integer vector, for which REXP.asDouble() gives 0.0, so the value is
     * read according to its JRI type. An integer or double vector of length one holding exactly
     * 0 or 1 is accepted. Anything else is rejected instead of being read as 0.
     *
     * @param draw result of evaluating expr
     * @param expr the R expression that was evaluated, reported on failure
     * @return 0 or 1
     * @throws IllegalStateException if the result is null, NA, not of length one, not 0 or 1, or not numeric
     */
    static int readBinaryDraw(REXP draw, String expr) {
        if (draw == null)
            throw new IllegalStateException("R returned no result for " + expr);
        final int type = draw.getType();
        if (type == REXP.XT_ARRAY_INT) {
            final int[] vals = draw.asIntArray();
            if (vals == null || vals.length != 1)
                throw new IllegalStateException("R returned " + (vals == null ? 0 : vals.length) +
                        " integer values instead of one for " + expr);
            if (vals[0] == 0 || vals[0] == 1)
                return vals[0];
            throw new IllegalStateException("R returned " + (vals[0] == Integer.MIN_VALUE ? "NA" : "" + vals[0]) +
                    " instead of 0 or 1 for " + expr);
        }
        if (type == REXP.XT_ARRAY_DOUBLE) {
            final double[] vals = draw.asDoubleArray();
            if (vals == null || vals.length != 1)
                throw new IllegalStateException("R returned " + (vals == null ? 0 : vals.length) +
                        " numeric values instead of one for " + expr);
            if (vals[0] == 0.0)
                return 0;
            if (vals[0] == 1.0)
                return 1;
            throw new IllegalStateException("R returned " + vals[0] + " instead of 0 or 1 for " + expr);
        }
        throw new IllegalStateException("R returned a non-numeric result (JRI type " + REXP.xtName(type) +
                ") for " + expr);
    }
}

