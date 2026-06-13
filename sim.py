import msprime
import time

ts = msprime.sim_ancestry(5000, sequence_length=1e10,
                          recombination_rate=1.2e-5,
                          random_seed=666)
print(ts.num_trees)
ts = msprime.sim_mutations(ts, rate=5e-5, random_seed=666)
print(ts.num_sites)
print(ts.num_mutations)
start = time.perf_counter()
div = ts.diversity(span_normalise=False)
end = time.perf_counter()
print(div, end-start)
ts.dump("example.trees")
