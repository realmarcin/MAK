Date: 2026-12-28
Issue: realmarcin/MAK #98 (the TF helper never ends the process with status 0 and never returns
       a made-up score).
Purpose: TF maps for the tests of this issue. Nothing here is real data.
Usage: the files are read by Issue98TFRuns, one directory up, which gives the maps to MakeNull
       with -inTF, to RunMiner as TFTARGETMAP_PATH and to AnnotateSet with -TFEXP, and the
       files of annotate/ to AnnotateSet.

The data
    The tests use the synthetic matrix of the issue 11 tests,
    ../../issue11_score_validation/fixture/expr_main.txt: 14 genes, g01 to g14, by 12
    experiments. The TF map that holds every gene, and the TF null table of the miner runs,
    are tf_map.txt, null_table_mean.txt and null_table_halfIQR.txt of that directory.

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
    tf_map_five_same.txt
                     5 rows, g01 to g05, each with the ranks 0.5, 0.75 and 1.0, which are exact
                     in binary. Every block with a gene in the map scores exactly 0.375, so
                     a table shows whether a draw without a gene in the map, which scored 1.0
                     before, went into it.

annotate/
    Inputs of AnnotateSet for the 14 genes of the data, made up to be read without an error.
    The tool takes eight inputs and reads fixed cells of them.

    blocks_three.txt  three blocks, in the form of a trajectory file of the miner: genes
                      1,2,3,4 (in tf_map_part.txt), genes 6,7,8,9 (none of them in that map)
                      and genes 2,3,5 (in it).
    blocks_inside.txt the first and the third of these, numbered 1 and 2.
    genome_annotation.txt
                      one row for a gene, 15 cells: cell 8 the gene, 9 its name, 12, 14 and 15
                      the labels the tool reads; cell 15 holds a colon, which the tool looks for.
    go_terms.txt      two made-up terms.
    go_genes.txt      two rows for each of the genes g01 to g06. The tool keeps a gene that is
                      listed once in a form it cannot read back, so no gene is listed once.
    tf_reference.txt  two rows of 0 and 1 with a column for every gene; a label loses its last
                      character in the tool.
    pathways.txt      two made-up pathways for the genes named n01 to n06.
