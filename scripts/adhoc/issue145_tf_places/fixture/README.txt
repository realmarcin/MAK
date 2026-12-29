Date: 2026-12-29
Issue: realmarcin/MAK #145 (the TF score is 1 minus the mean of the two smallest mean ranks,
       ties included, and undefined when a map of two or more TFs has a mean for one).
Purpose: TF maps for the tests of this issue. Nothing here is real data.
Usage: the files are read by Issue145TFPlaces, one directory up, which gives them to MakeNull
       with -inTF, to RunMiner as TFTARGETMAP_PATH and to AnnotateSet with -TFEXP.

The data
    The tests use the synthetic matrix of the issue 11 tests, 14 genes, g01 to g14, by 12
    experiments, and the other inputs of the issue 98 tests (../../issue98_tf_helper). Every
    map here has a row for each of the 14 genes; NaN stands for no value.

The maps
    tf_map_one_tf_for_nine_genes.txt
                     three TFs. The genes g01 to g05 have the ranks 0.5, 0.75 and 1.0, which
                     are exact in binary; the genes g06 to g14 have 0.5 for the first TF and
                     no value for the others. A block with one of the first five genes has
                     a mean for every TF and scores exactly 0.375. A block without one has a
                     mean for one TF: its score is undefined, where it was 1 - 0.5.
    tf_map_one_tf_of_three.txt
                     three TFs, and a value for the first only, for every gene. No block has
                     a mean for two TFs.
    tf_map_second_tf_for_one_gene.txt
                     two TFs. The first has a rank for every gene, 0.05 times the number of
                     the gene; the second has a value for g05 only, the rank 1.0. A block
                     with g05 has a mean for both; a block without it has a mean for one.
    tf_map_one_tf.txt
                     one TF with the rank 0.05 times the number of the gene. A map of one
                     column has one place: every block scores 1 minus its mean.
    tf_map_two_tfs_alike.txt
                     three TFs. The first two have the same ranks, and the third larger
                     ones, so every block has a tie at the smallest mean.
