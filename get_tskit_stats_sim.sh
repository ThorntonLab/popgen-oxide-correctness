#!/bin/bash

OUTFILE=tskit_sim_perf.txt
echo "software sequence_length num_samples statistic value" > $OUTFILE
for i in fwdpy11_output_*.trees
do
    python calc_tskit.py $i
    # NOTE: piping directly from
    # the rust binary to the parser
    # results in notably slower benchmark times?
    ./target/release/tskit --treefile $i > temp
    cat temp | python parse_rust.py
    rm -f temp
done >> $OUTFILE
