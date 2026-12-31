// 2026-12-24, MAK PR 29 (#2, #26, #27, #32–34, #36–39). Exercise real candidate generation
// using tiny synthetic matrices, a live JRI engine and the supplied Miner.R.
// Called by Issue8DrawProbe. Reports checks through that probe, without mining.
package DataMining;

import mathy.SimpleMatrix;
import java.lang.reflect.Method;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Set;

import static DataMining.Issue8DrawProbe.check;
import static DataMining.Issue8DrawProbe.need;

final class Issue8DrawProbeMoves {
    private final InitRandVar irv;
    private final boolean fast;
    private final String label;
    private final Parameters p;
    private Object miner;
    private MoveParams moves;
    private ValueBlock block;

    static void run(InitRandVar irv) throws Exception {
        if (!irv.Rengine.assign("probeFile", System.getProperty("issue8.minerR")))
            throw new IllegalStateException("Cannot pass Miner.R path to R");
        // Avoid the unrelated top-level startup and data-loading code in Miner.R.
        need("{ hcluster <- amap::hcluster; for (e in parse(file=probeFile)) " +
             "if (is.call(e) && identical(e[[1L]], as.name('<-')) && is.symbol(e[[2L]]) " +
             "&& as.character(e[[2L]]) %in% c('BatchCreate','FindCut')) eval(e, .GlobalEnv); " +
             "stopifnot(is.function(BatchCreate), is.function(FindCut)); originalBatchCreate <- BatchCreate; TRUE }");
        for (boolean fast : new boolean[]{false, true}) {
            Issue8DrawProbeMoves test = new Issue8DrawProbeMoves(irv, fast);
            test.shaving();
            test.constrainedAxes();
            test.singleAdd();
            test.growth();
            test.batchAdd();
            test.shortlist(1, "0.6,0.9", 7);
            test.shortlist(1, "0.9,0.6", 6);
            test.shortlist(1, "NaN,0.6,0.9", 8);
            test.shortlist(2, "NaN,0.6,0.9", 8, 7);
            test.shortlist(2, "0.6,NaN,0.9", 8, 6);
            test.shortlist(2, "NaN,NaN");
        }
    }

    private Issue8DrawProbeMoves(InitRandVar irv, boolean fast) {
        this.irv = irv;
        this.fast = fast;
        this.label = fast ? "MinerFast " : "Miner ";
        this.p = irv.prm;
    }

    private void setup(int[] ids, int[] initial, double[][] data) {
        p.IMIN = p.JMIN = 1;
        p.IMAX = p.JMAX = 200;
        p.PERCENT_ALLOWED_MISSING_GENES = p.PERCENT_ALLOWED_MISSING_EXP = 0.25;
        p.PERCENT_ALLOWED_MISSING_IN_BLOCK = 0.25;
        p.DATA_LEN_GENES = p.DATA_LEN_EXPS = data.length;
        p.FIX_GENES = p.FIX_EXPS = p.OVERRIDE_SHAVING = false;
        p.GENE_GROW = p.EXP_GROW = false;
        p.PBATCH = 0;
        p.BATCH_PERC = 0.2;
        block = new ValueBlock(ids, ids);
        moves = new MoveParams();
        moves.possible_move_types = new int[]{1,2,3,4};
        ValueBlock seed = new ValueBlock(initial, initial);
        if (fast) {
            RunMinerBackFast back = new RunMinerBackFast();
            back.irv = irv;
            back.expr_matrix = new SimpleMatrix(data);
            MinerFast m = new MinerFast(back);
            m.move_params = moves;
            m.VBPCandidate = block;
            m.VBPInitial = seed;
            miner = m;
        } else {
            RunMinerBack back = new RunMinerBack();
            back.irv = irv;
            back.expr_matrix = new SimpleMatrix(data);
            Miner m = new Miner(back);
            m.move_params = moves;
            m.VBPCandidate = block;
            m.VBPInitial = seed;
            miner = m;
        }
    }

    private Method method(String name, Class<?>... types) throws Exception {
        Method method = miner.getClass().getDeclaredMethod(name, types);
        method.setAccessible(true);
        return method;
    }

    private boolean move() throws Exception {
        return (Boolean) method("currentMove", int[].class, int[].class)
                .invoke(miner, block.genes, block.exps);
    }

    private void shaving() throws Exception {
        int[] ids = {1,2,3,4,5,6};
        for (int fixed = 0; fixed < 4; fixed++) {
            for (int pg = 0; pg <= 1; pg++) {
                setup(ids, ids, new double[6][6]);
                //shaving starts above the maximum
                p.IMAX = p.JMAX = ids.length - 1;
                p.FIX_GENES = (fixed & 1) != 0;
                p.FIX_EXPS = (fixed & 2) != 0;
                moves.resetpApG(0, pg);
                moves.possible_move_types = (int[]) method("maskMoves", Parameters.class,
                        int[].class, int[].class, int.class).invoke(miner, p, ids, ids, 0);
                method("setShaving").invoke(miner);
                String what = label + "shaving fixed=" + fixed + " pg=" + pg;
                check(moves.gene_shaving == !p.FIX_GENES && moves.exp_shaving == !p.FIX_EXPS,
                        what + ": every axis that is not fixed is shaved");
                moves.moreMoves();
                boolean stop = move();
                if (fixed == 3) {
                    check(stop && moves.move_type == null && moves.possible_move_list == null, what);
                    continue;
                }
                boolean gene = p.FIX_EXPS || (!p.FIX_GENES && pg == 1);
                boolean valid = !stop && (gene ? "gene-" : "experiment-").equals(moves.move_type)
                        && moves.pMoveStrings.size() == ids.length;
                for (Object candidate : moves.pMoveStrings) {
                    String[] parts = candidate.toString().split("/");
                    valid &= "1,2,3,4,5,6".equals(parts[gene ? 1 : 0]);
                }
                check(valid, what);
            }
        }
        for (int pa = 0; pa <= 1; pa++) {
            setup(ids, ids, new double[7][7]);
            p.FIX_GENES = true;
            moves.tried_moves = new int[]{1,1,0,0};
            moves.resetpApG(pa, 1);
            check(!move() && (pa == 0 ? "experiment-" : "experiment+").equals(moves.move_type),
                    label + "experiment direction after both gene moves tried, pa=" + pa);
        }
    }

    private void constrainedAxes() throws Exception {
        int[] ids = {1,2,3,4,5,6};
        for (int axis = 0; axis < 2; axis++) {
            setup(ids, ids, new double[8][8]);
            p.FIX_GENES = axis == 0;
            p.FIX_EXPS = axis == 1;
            p.IMIN = p.JMIN = 4;
            p.IMAX = p.FIX_GENES ? 6 : 8;
            p.JMAX = p.FIX_EXPS ? 6 : 8;
            p.PBATCH = moves.pBatch = 1;
            moves.possible_move_types = (int[]) method("maskMoves", Parameters.class,
                    int[].class, int[].class, int.class).invoke(miner, p, ids, ids, 1);
            method("setShaving").invoke(miner);
            check(!moves.moreMoves() && move() && moves.move_type == null &&
                    moves.possible_move_list == null && moves.pMoveStrings.isEmpty(),
                    label + "batch with all directions masked, fixed axis=" + axis);

            for (boolean allProtected : new boolean[]{true,false}) {
                setup(ids, allProtected ? ids : new int[]{1,2,3,4,5}, new double[6][6]);
                //shaving starts above the maximum: it leaves out an axis whose members are all protected
                p.IMAX = p.JMAX = ids.length - 1;
                p.GENE_GROW = axis == 0;
                p.EXP_GROW = axis == 1;
                moves.resetpApG(0, 1-axis);
                moves.possible_move_types = (int[]) method("maskMoves", Parameters.class,
                        int[].class, int[].class, int.class).invoke(miner, p, ids, ids, 0);
                method("setShaving").invoke(miner);
                String what = label + "growth above maxima, axis=" + axis + " allProtected=" + allProtected;
                check(moves.gene_shaving == (axis == 1 || !allProtected) && moves.exp_shaving == (axis == 0 || !allProtected),
                        what + ": an axis is shaved unless all its members are protected");
                moves.moreMoves();
                int chosen = allProtected ? 1-axis : axis;
                check(!move() && (chosen == 0 ? "gene-" : "experiment-").equals(moves.move_type)
                        && moves.pMoveStrings.size() == (allProtected ? 6 : 1)
                        && (allProtected || moves.possible_move_list[chosen].equals(Arrays.asList(6))),
                        what);
            }
        }
    }

    private void singleAdd() throws Exception {
        int[] ids = {1,2,3};
        for (int axis = 0; axis < 2; axis++) {
            setup(ids, ids, new double[4][4]);
            Method add = method(axis == 0 ? "GA" : "EA", int[].class, int.class);
            int[][] present = {{2}, {1,4}, {1,2,3,4}, {1,2,3}};
            int[][] want = {{1,3,4}, {2,3}, {}, {4}};
            for (int k = 0; k < present.length; k++) {
                ArrayList[] result = (ArrayList[]) add.invoke(miner, present[k], 4);
                ArrayList<Integer> expected = new ArrayList<>();
                for (int id : want[k]) expected.add(id);
                check(result == null ? expected.isEmpty() : expected.equals(result[axis]),
                        label + "single additions axis=" + axis + " present=" + Arrays.toString(present[k]));
            }
        }
    }

    private void growth() throws Exception {
        int[] ids = {4,9,12};
        int[] large = {101,102,103,104,105,106,107,108,109,110};
        for (int axis = 0; axis < 2; axis++) {
            setup(ids, new int[]{9}, new double[12][12]);
            p.GENE_GROW = p.EXP_GROW = true;
            moves.resetpApG(0, 1-axis);
            boolean stop = move();
            Set<String> expected = new HashSet<>();
            for (String remaining : new String[]{"4,9","9,12"})
                expected.add(axis == 0 ? remaining + "/4,9,12" : "4,9,12/" + remaining);
            check(!stop && moves.possible_move_list[axis].equals(Arrays.asList(4,12))
                    && moves.pMoveStrings.size() == 2 && moves.pMoveStrings.containsAll(expected),
                    label + "only unprotected IDs can be deleted, axis=" + axis);
            // Force groups crossing a protected ID, plus an entirely protected group.
            need("BatchCreate <- function(...) list(c(4L,9L),9L,12L)");
            try {
                ArrayList[] groups = (ArrayList[]) method(axis == 0 ? "batchGD" : "batchED",
                        int[].class, int[].class).invoke(miner, ids, ids);
                check(groups[axis].size() == 2 && Arrays.equals((int[]) groups[axis].get(0), new int[]{4})
                        && Arrays.equals((int[]) groups[axis].get(1), new int[]{12}),
                        label + "batch protects initial IDs, axis=" + axis);
            } finally {
                need("BatchCreate <- originalBatchCreate");
            }
            for (int batch = 0; batch <= 1; batch++) {
                setup(large, large, new double[110][110]);
                p.GENE_GROW = p.EXP_GROW = true;
                p.PBATCH = batch;
                moves.resetpApG(0, 1-axis);
                check(move() && moves.pMoveStrings.isEmpty(), label + "all IDs protected, axis="
                        + axis + " batch=" + batch);
            }
        }
    }

    private void batchAdd() throws Exception {
        int[] ids = {1,2,4,5,7};
        for (int axis = 0; axis < 2; axis++) {
            for (int count = 0; count <= 2; count++) {
                double[][] data = new double[7][7];
                double[] flat = new double[49];
                for (int i = 0; i < 7; i++) {
                    for (int j = 0; j < 7; j++) {
                        int k = axis == 0 ? i : j;
                        boolean missing = (k == 2 && count == 0) || (k == 5 && count < 2);
                        data[i][j] = flat[i + 7*j] = missing ? Double.NaN : 1 + (i*7 + j*5 + i*j) % 17;
                    }
                }
                setup(ids, ids, data);
                if (!irv.Rengine.assign("probeValues", flat))
                    throw new IllegalStateException("Cannot pass test data to R");
                need("expr_data <- matrix(probeValues, 7, 7)");
                // With seed 7 the first non-degenerate draw at p=0.37 selects a batch.
                need("set.seed(7)");
                p.PBATCH = moves.pBatch = 0.37;
                moves.resetpApG(1, 1-axis);
                boolean stop = move();
                ArrayList groups = moves.possible_move_list[axis];
                Set<Integer> got = new HashSet<>();
                for (Object group : groups)
                    for (int id : (int[]) group) got.add(id);
                Set<Integer> expected = new HashSet<>();
                if (count > 0) expected.add(3);
                if (count > 1) expected.add(6);
                check(moves.Single_or_Batch == 1 && stop == (count == 0)
                        && got.equals(expected) && groups.size() == count && moves.pMoveStrings.size() == count,
                        label + "mixed-mode batch add, axis=" + axis + " eligible=" + count);
                if (count == 2) {
                    for (boolean override : new boolean[]{false,true}) {
                        setup(ids, ids, data);
                        p.IMAX = p.JMAX = ids.length;
                        p.OVERRIDE_SHAVING = override;
                        p.PBATCH = moves.pBatch = 1;
                        moves.resetpApG(1, 1-axis);
                        boolean stopped = move();
                        ArrayList capped = moves.possible_move_list[axis];
                        Set<Integer> members = new HashSet<>();
                        for (Object group : capped)
                            for (int id : (int[]) group) members.add(id);
                        check(stopped == !override && capped.size() == (override ? 2 : 0)
                                && moves.pMoveStrings.size() == capped.size()
                                && (override ? members.equals(expected) : members.isEmpty()),
                                label + "batch at limit, axis=" + axis + " override=" + override);
                    }
                }
            }
        }
    }

    // Exercise actual ranking and replacement with controlled scores, independent of null files.
    private void shortlist(int limit, String scores, int... retained) throws Exception {
        int[] ids = {1,2,3,4,5};
        int n = scores.split(",").length;
        setup(ids, ids, new double[5+n][5+n]);
        p.SIZE_PRECRIT_LIST = limit;
        setupRanking();
        moves.resetpApG(1, 0);
        if (move() || moves.pMoveStrings.size() != n)
            throw new IllegalStateException("Expected " + n + " experiment additions");
        need("{ rankingCalls <- integer(); Critp.final <- function(Ic,Jc,...) { " +
                "if (length(Jc)>5L) rankingCalls <<- c(rankingCalls,as.integer(max(Jc))); " +
                "score <- if (length(Jc)==5L) 0.3 else " +
                "c(" + scores + ")[max(Jc)-5L]; x <- c(score,numeric(9)); list(x,x) }; TRUE }");
        ValueBlockList top = (ValueBlockList) method("getTopList").invoke(miner);
        // All additions receive preliminary scores. Only shortlisted ones receive
        // full scores, in rank order. getTopList then returns just the winner.
        int[] calls = need("rankingCalls").asIntArray();
        int[] expected = new int[n + retained.length];
        for (int i = 0; i < n; i++) expected[i] = i + 6;
        System.arraycopy(retained, 0, expected, n, retained.length);
        boolean valid = Arrays.equals(calls, expected) && (retained.length == 0 ? top.isEmpty() :
                top.size() == 1 && Arrays.equals(((ValueBlock) top.get(0)).exps,
                        new int[]{1,2,3,4,5,retained[0]}));
        check(valid, label + "shortlist size=" + limit + " scores=" + scores +
                " scored=" + Arrays.toString(calls) + " expected=" + Arrays.toString(expected));
    }

    private void setupRanking() throws Exception {
        // Distinct types force full scoring instead of reusing preliminary values.
        p.PRECRIT_TYPE_INDEX = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("MEANnonull") + 1;
        p.CRIT_TYPE_INDEX = Arrays.asList(MINER_STATIC.CRIT_LABELS).indexOf("MEAN") + 1;
        if (p.PRECRIT_TYPE_INDEX == 0 || p.CRIT_TYPE_INDEX == 0)
            throw new IllegalStateException("Missing mean criterion");
        p.precrit = new Criterion(p.PRECRIT_TYPE_INDEX, true, true, new int[]{0,0,0}, false, false);
        p.crit = new Criterion(p.CRIT_TYPE_INDEX, true, true, new int[]{0,0,0}, false, false);
        irv.onv = new ObtainNullValues(irv.Rengine, p, false) {
            @Override public void setCriteriaNull() {}
            @Override public void setPreCriteriaNull() {}
            @Override public void setCurNull(int[] g, int[] e, Criterion crit) {}
        };
        if (fast) {
            MinerFast m = (MinerFast) miner;
            m.initStoreVarforRun();
            m.move_params = moves;
            m.VBPInitialSTART = block;
        } else {
            Miner m = (Miner) miner;
            m.initStoreVarforRun();
            m.move_params = moves;
            m.VBPInitialSTART = block;
        }
    }
}
