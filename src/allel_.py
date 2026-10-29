import argparse
import pathlib
import time

import allel

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
args = parser.parse_args()

chr = args.path.parts[-1].removeprefix("ALL.chr").removesuffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")

time_all_start = time.perf_counter()
time_compute_total = 0.0

fields, samples, headers, chunks = allel.iter_vcf_chunks(str(args.path), fields=["calldata/GT"])
pi = 0
while True:
    try:
        chunk = next(chunks)

        gt = allel.GenotypeArray(chunk[0]['calldata/GT'])

        time_start_compute = time.perf_counter()
        ac = gt.count_alleles()
        pi += allel.mean_pairwise_difference(ac).sum()
        time_compute_total += time.perf_counter() - time_start_compute
    except StopIteration:
        break

time_all = time.perf_counter() - time_all_start

print("allel_single", chr, f"Diversity({pi})", time_all, time_compute_total, sep=",")