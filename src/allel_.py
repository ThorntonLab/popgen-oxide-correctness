import argparse
import os
import pathlib
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import allel

import util

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
args = parser.parse_args()

chr = args.path.parts[-1].removeprefix("ALL.chr").removesuffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")

timers = util.Timers()

fields, samples, headers, chunks = allel.iter_vcf_chunks(str(args.path), fields=["calldata/GT"])
pi = 0
while True:
    try:
        with timers.ctx("count"):
            chunk = next(chunks)
            gt = allel.GenotypeArray(chunk[0]['calldata/GT'])
            ac = gt.count_alleles()
        with timers.ctx("stat"):
            pi += allel.mean_pairwise_difference(ac).sum()
    except StopIteration:
        break

print("allel_single", chr, f"Diversity({pi})", timers["count"], timers["stat"], sep=",")