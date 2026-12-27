Date: 2026-12-26
Issue: realmarcin/MAK #56 (the scoring and merge tools must end when a score fails).
Purpose: Synthetic inputs for the issue 56 tests. Nothing here is real data.
Usage: the files are read by issue56_run_tests.sh and Issue56ToolRuns, one directory up. The
       expression matrix, the parameter template and the R methods file that injects a failure
       are those of the issue 11 tests, in ../../issue11_score_validation/fixture.

All four block lists are in the layout a MAK run writes for a trajectory: a header line that
starts with "#", then one line per block with its number, area, gene and experiment indices
(1-based, genes/experiments), move type, scores and sizes. The blocks lie inside the 14 genes
by 12 experiments of expr_main.txt.

blocks_trajectory.txt
    Seven blocks: the trajectory the issue 11 fixture search wrote, with its scores. Read by
    ScoreBlocks, which scores every block again.

blocks_two.txt
    The first two blocks of blocks_trajectory.txt. Read by BootBlocks, which scores each input
    block once and then 10000 random blocks of the same size, so two blocks are 20002 scores.

blocks_groups.txt
    Five blocks: two that overlap on genes 1-4, two that overlap on genes 5-8, and one on its
    own. The scores in the file are made up. Read by ListMergeMembers and
    ListMergeMembersPreComputed, which merge each overlapping pair and then score the three
    resulting blocks (five scores), and by TreeMergeMembers with tree_levels.txt.

blocks_pairs.txt
    Six blocks for ScoreMergedPairs. Their expression scores in the file are made up: high for
    blocks 1 to 4, so that their merged pairs score lower and are written, and low for blocks 5
    and 6, so that their merged pair is not.

overlap_pairs.txt
    The pairs ScoreMergedPairs scores, in the layout it reads: a header line, then one line
    "i ((pp)) j = overlap" per pair of block numbers.

tree_levels.txt
    Two cut levels of a tree over the five blocks of blocks_groups.txt, in the layout
    TreeMergeMembers reads: a header line with one label per block, then one line per level
    with its height and the cluster number of each block. Level one joins blocks 1 and 2 and
    blocks 3 and 4; level two joins blocks 1 to 4. That is three merged blocks to score.
