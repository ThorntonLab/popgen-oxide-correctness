#!/bin/bash

if ! command -v tsunzip
then
    echo "missing tsunzip"
    exit 1
fi

if ! command -v wget
then
    echo "missing wget"
    exit 1
fi

OUTFILE=tskit_unified_genomes_perf.txt
echo "software sequence_length num_samples statistic value" > $OUTFILE
rm -f hgdp_tgp_sgdp_*
wget -r -l 1 -nd -H -erobots=off -A tsz https://zenodo.org/records/5512994
for i in hgdp_tgp_sgdp_*.tsz
do
    tsunzip $i
    n=`basename $i .tsz`
    python calc_tskit.py $n
    ./target/release/tskit --treefile $n | python parse_rust.py
    rm -f $i
    rm -f $n
done >> $OUTFILE

