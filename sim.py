import msprime

ts = msprime.sim_ancestry(100, sequence_length=1e9,
                          recombination_rate=1.2e-7,
                          random_seed=666)
print(ts.num_trees)
ts = msprime.sim_mutations(ts, rate=1e-7, random_seed=666)
print(ts.num_sites)
print(ts.num_mutations)
print(ts.diversity(span_normalise=False))
ts.dump("example.trees")
