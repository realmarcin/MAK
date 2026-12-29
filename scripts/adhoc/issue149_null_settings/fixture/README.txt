Date: 2026-12-29
Issue: realmarcin/MAK #148, #149 and #153.
Purpose: what the tests of these issues, one directory up, read. Nothing here is real data.
Usage: issue149_run_tests.sh reads everything in place.

The limit of redraws (issue 153) needs no file of its own. It uses three TF maps of earlier
tests with the matrix of 14 genes of the issue 11 tests:
    ../../issue98_tf_helper/fixture/tf_map_part.txt
                     values for the genes g01 to g05. A block without one of them has an
                     undefined score: 126 of 1001 blocks of 4 genes, 126 of 2002 of 5, 84 of
                     3003 of 6 and 36 of 3432 of 7.
    ../../issue145_tf_places/fixture/tf_map_one_tf_of_three.txt
                     no block has a score.
    ../../issue145_tf_places/fixture/tf_map_second_tf_for_one_gene.txt
                     a block has a score only when it holds g05: 78 of 364 blocks of 3 genes.
