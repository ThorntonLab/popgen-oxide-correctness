import argparse
import os
import pathlib
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sgkit as sg
import xarray as xr
import numpy as np
import dask

dask.config.set(scheduler="single-threaded")

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
args = parser.parse_args()

chr = args.path.parts[-1].removeprefix("ALL.chr").removesuffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.zarr")

times = [time.perf_counter_ns() // 1000]

ds = sg.load_dataset(args.path, consolidated=False)
ds["sample_cohort"] = ("samples", np.zeros(ds.sizes["samples"], dtype=np.int32))

sg.count_cohort_alleles(ds)
times.append(time.perf_counter_ns() // 1000)

pi = sg.diversity(ds)["stat_diversity"].values.sum()
times.append(time.perf_counter_ns() // 1000)

# print("sgkit_", chr, f"Diversity({pi})", *times, sep=",")
print("sgkit_", chr, f"Diversity({pi})", times[1] - times[0], times[2] - times[1], sep=",")
