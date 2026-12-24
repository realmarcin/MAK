// 2026-12-24, MAK PR 29 (#26, #32, #33, #34). Exercise real candidate generation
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
            test.singleAdd();
            test.growth();
            test.batchAdd();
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
                p.IMAX = p.JMAX = ids.length;
                p.FIX_GENES = (fixed & 1) != 0;
                p.FIX_EXPS = (fixed & 2) != 0;
                moves.resetpApG(0, pg);
                moves.possible_move_types = (int[]) method("maskMoves", Parameters.class,
                        int[].class, int[].class, int.class).invoke(miner, p, ids, ids, 0);
                method("setShaving").invoke(miner);
                moves.moreMoves();
                boolean stop = move();
                String what = label + "shaving fixed=" + fixed + " pg=" + pg;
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
            }
        }
    }
}
