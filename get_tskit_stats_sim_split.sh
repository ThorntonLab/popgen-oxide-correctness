#!/bin/sh

OUTFILE=tskit_sim_split_perf.txt
echo "software sequence_length num_samples stat_name stat_value time_type time num_trees num_sites num_mutations" > $OUTFILE
for i in msprime_split_output/msprime_multi_deme_output_*.trees
do
    python calc_tskit_split.py $i
    ./target/release/tskit_fstats --treefile $i 
done >> $OUTFILE

