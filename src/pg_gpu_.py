import argparse
import pathlib
import time

from pg_gpu import HaplotypeMatrix, diversity

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
args = parser.parse_args()

chr = args.path.parts[-1].removeprefix("ALL.chr").removesuffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.zarr")

time_all_start = time.perf_counter()
time_compute_total = 0.0

hm = HaplotypeMatrix.from_zarr(args.path, pop_assignment=False)

if isinstance(hm, HaplotypeMatrix):
    pi = diversity.pi(hm, span_normalize=False)
else:
    pi = 0.0
    for left, right, chunk in hm.iter_gpu_chunks():
        pi += diversity.pi(chunk, span_normalize=False)

time_all = time.perf_counter() - time_all_start

print("pg_gpu_parallel", chr, f"Diversity({pi})", time_all, "", sep=",")
