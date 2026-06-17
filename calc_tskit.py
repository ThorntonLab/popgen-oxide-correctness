import time
import tskit
import sys

load_start = time.perf_counter()
ts = tskit.load(sys.argv[1])
load_end = time.perf_counter()
start = time.perf_counter()
div = ts.diversity(span_normalise=False)
end = time.perf_counter()
genome_length = int(ts.sequence_length)
num_samples = ts.num_samples
print(f"tskit {genome_length} {num_samples} num_trees {ts.num_trees}")
print(f"tskit {genome_length} {num_samples} num_sites {ts.num_sites}")
print(f"tskit {genome_length} {num_samples} num_mutations {ts.num_mutations}")
print(f"tskit {genome_length} {num_samples} diversity {div}")
print(f"tskit {genome_length} {num_samples} diversity_time {end-start}")
print(f"tskit {genome_length} {num_samples} load_time {load_end - load_start}")
