Date: 2026-12-28
Issue: realmarcin/MAK #98 (the TF helper never ends the process with status 0 and never returns
       a made-up score).
Purpose: TF maps for the tests of this issue. Nothing here is real data.
Usage: the files are read by Issue98TFRuns, one directory up, which gives them to MakeNull
       with -inTF and to RunMiner as TFTARGETMAP_PATH.

The data
    The tests use the synthetic matrix of the issue 11 tests,
    ../../issue11_score_validation/fixture/expr_main.txt: 14 genes, g01 to g14, by 12
    experiments. The TF map that holds every gene, and the TF null table of the miner runs,
    are tf_map.txt, null_table_mean.txt and null_table_sd.txt of that directory.

The maps
    A TF map is a table of ranks: one row for a gene, one column for a TF. Most here have
    the three TFs of the issue 11 map.

    tf_map_none.txt  14 rows whose labels, x01 to x14, are not genes of the data. No block
                     has a gene in this map.
    tf_map_part.txt  5 rows, g01 to g05. Every rank is above 0, so a TF score of exactly 1
                     can only come from a block with no gene in the map: with a gene in the
                     map the smallest mean ranks are above 0 and the score is below 1.
    tf_map_one.txt   1 row, g05. A search that starts on a block with g05 has no gene in the
                     map once a candidate drops it.
    tf_map_first_tf_empty.txt
                     14 rows, g01 to g14, and no value (NaN) for the first TF. A TF without
                     a value is left out, so the scores are those of the map without it.
    tf_map_two_tfs.txt
                     the same map without that first TF: the same 14 rows and the other two
                     TFs, with the same ranks.
    tf_map_infinite_rank.txt
                     14 rows and one TF whose rank is Infinity for every gene. No block gets
                     a finite score from this map.
