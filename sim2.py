import demes
import msprime
import time

model = """
time_units: generations
demes:
 - name: ancestor
   epochs:
    - start_size: 10000
      end_time: 2000
 - name: growth
   ancestors: [ancestor]
   epochs:
    - end_size: 1000000
      end_time: 0
"""

graph = demes.loads(model)
ts = msprime.sim_ancestry({1: 5000}, sequence_length=1e9,
                          model=[msprime.DiscreteTimeWrightFisher(
                              duration=10000), msprime.StandardCoalescent()],
                          recombination_rate=1.2e-8,
                          random_seed=666, demography=msprime.Demography.from_demes(graph))
print(ts.num_trees)
ts = msprime.sim_mutations(ts, rate=1.2e-8, random_seed=666)
print(ts.num_sites)
print(ts.num_mutations)
start = time.perf_counter()
div = ts.diversity(span_normalise=False)
end = time.perf_counter()
print(div, end-start)
ts.dump("example2.trees")
