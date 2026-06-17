#!/bin/sh

# make sure all binaries are up to date
# AND built in release mode
cargo build --release

sh get_tskit_stats_unified_genomes.sh

# Forward simulation work flow
python sim_forward.py
sh get_tskit_stats_sim.sh

# Finally, make plots
python plot_tskit_stats_sim.py

# Some final clean up...
rm -f fwdpy11_output_len*.trees
