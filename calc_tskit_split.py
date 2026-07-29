import numpy as np
import time
import tskit
import sys

load_start = time.perf_counter()
ts = tskit.load(sys.argv[1])
load_end = time.perf_counter()
samples = []
flags = ts.tables.nodes.flags
population = ts.tables.nodes.population
for deme in range(1, 5):
    w = np.where((population == deme) & (flags & tskit.NODE_IS_SAMPLE))
    samples.append(w[0])

for i in range(len(samples)):
    for j in range(len(samples)):
        if i != j:
            for k in samples[i]:
                assert k not in samples[j]

start = time.perf_counter()
f2 = ts.f2(sample_sets=[samples[0], samples[1]], span_normalise=False)
end = time.perf_counter()
f2_time = end-start

# NOTE: the stuff below is all (in)sanity checking...
pi1 = ts.diversity(sample_sets=samples[0], span_normalise=False)
pi2 = ts.diversity(sample_sets=samples[1], span_normalise=False)
div12 = ts.divergence(
    sample_sets=[samples[0], samples[1]], span_normalise=False)
f2_peters = (div12 - (pi1+pi2)/2.)
f2b = ts.f2(sample_sets=[samples[1], samples[0]], span_normalise=False)
assert np.fabs(f2_peters - (f2+f2b)/2.) <= 1e-6

start = time.perf_counter()
f3 = ts.f3(sample_sets=[samples[0], samples[1],
           samples[2]], span_normalise=False)
end = time.perf_counter()
f3_time = end-start
f4 = ts.f4(sample_sets=samples, span_normalise=False)
end = time.perf_counter()
f4_time = end-start
genome_length = int(ts.sequence_length)
num_samples = len(samples[0])
# software sequence_length num_samples stat_name stat_value time_type[load|count|compute] time num_trees num_sites num_mutations
print(f"tskit {genome_length} {num_samples} f2 {f2} load {load_end -
      load_start} {ts.num_trees} {ts.num_sites} {ts.num_mutations}")
print(f"tskit {genome_length} {num_samples} f2 {f2} compute {
      f2_time} {ts.num_trees} {ts.num_sites} {ts.num_mutations}")
print(f"tskit {genome_length} {num_samples} f3 {f3} load {load_end -
      load_start} {ts.num_trees} {ts.num_sites} {ts.num_mutations}")
print(f"tskit {genome_length} {num_samples} f3 {f3} compute {
      f3_time} {ts.num_trees} {ts.num_sites} {ts.num_mutations}")
print(f"tskit {genome_length} {num_samples} f4 {f4} load {load_end -
      load_start} {ts.num_trees} {ts.num_sites} {ts.num_mutations}")
print(f"tskit {genome_length} {num_samples} f4 {f4} compute {
      f4_time} {ts.num_trees} {ts.num_sites} {ts.num_mutations}")
