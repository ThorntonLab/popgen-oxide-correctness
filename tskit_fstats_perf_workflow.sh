#!/bin/bash

ODIR=msprime_split_output 
if [ ! -d $ODIR ]
then
    mkdir $ODIR
fi

uv run msprime_split.py
uv run sh get_tskit_stats_sim_split.sh

rm -rf $ODIR/*
rmdir $ODIR

uv run plot_tskit_stats_sim_split.py
