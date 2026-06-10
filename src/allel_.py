import argparse
import pathlib
import time

import allel

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
args = parser.parse_args()

chr = args.path.parts[-1].lstrip("ALL.chr").rstrip(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi")

times = [time.monotonic()]
vcf = allel.read_vcf(args.path)
times.append(time.monotonic())

gt = allel.GenotypeArray(vcf['calldata/GT'])
ac = gt.count_alleles()
times.append(time.monotonic())

pi = allel.mean_pairwise_difference(ac).sum()

times.append(time.monotonic())

print("allel_", chr, pi, *times, sep=",")
