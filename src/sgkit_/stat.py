import argparse
import os
import pathlib
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import dask
dask.config.set(scheduler="single-threaded")

import sgkit as sg
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
args = parser.parse_args()

chr = args.path.parts[-1].removeprefix("ALL.chr").removesuffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.zarr")

times = [time.monotonic_ns()]

ds = sg.load_dataset(args.path, consolidated=False)
ds["sample_cohort"] = ("samples", np.zeros(ds.sizes["samples"], dtype=np.int32))

pi = sg.diversity(ds)["stat_diversity"].sum().to_numpy().item()
times.append(time.monotonic_ns())

print("sgkit_", chr, f"Diversity({pi})", (times[1] - times[0]) // 1000, sep=",")