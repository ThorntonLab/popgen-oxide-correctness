import msprime
import time

ts = msprime.sim_ancestry(2500, sequence_length=1e9,
                          recombination_rate=1.2e-7,
                          random_seed=666)
print(ts.num_trees)
ts = msprime.sim_mutations(ts, rate=1e-4, random_seed=666)
print(ts.num_sites)
print(ts.num_mutations)
start = time.perf_counter()
div = ts.diversity(span_normalise=False)
end = time.perf_counter()
print(div, end-start)
ts.dump("example.trees")
