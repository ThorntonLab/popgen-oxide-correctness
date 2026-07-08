import argparse
import os
import pathlib
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import allel

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
args = parser.parse_args()

chr = args.path.parts[-1].removeprefix("ALL.chr").removesuffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")

times = [time.monotonic() * 1000]

fields, samples, headers, chunks = allel.iter_vcf_chunks(str(args.path), fields=["calldata/GT"])
pi = 0
for chunk in chunks:
    gt = allel.GenotypeArray(chunk[0]['calldata/GT'])
    ac = gt.count_alleles()
    pi += allel.mean_pairwise_difference(ac).sum()

times.append(time.monotonic() * 1000)

print("allel_", chr, f"Diversity({pi})", times[1] - times[0], sep=",")
