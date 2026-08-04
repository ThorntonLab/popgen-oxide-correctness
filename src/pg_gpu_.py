import argparse
import pathlib

from pg_gpu import HaplotypeMatrix, diversity

from . import util

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
args = parser.parse_args()

chr = args.path.parts[-1].removeprefix("ALL.chr").removesuffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.zarr")

timers = util.Timers()

with timers.ctx("all"):
    hm = HaplotypeMatrix.from_zarr(args.path, pop_assignment=False)

    pi = diversity.pi(hm, span_normalize=False)

print("pg_gpu", chr, f"Diversity({pi})", timers["all"], sep=",")
