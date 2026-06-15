import argparse
import os
import pathlib
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sgkit as sg
import bio2zarr.vcf as v2z
import xarray as xr
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
args = parser.parse_args()

chr = args.path.parts[-1].removeprefix("ALL.chr").removesuffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")
zarr_target = args.path.with_suffix(args.path.suffix + ".zarr")

times = [time.monotonic()]

ds = sg.load_dataset(zarr_target, consolidated=False)
ds["sample_cohort"] = ("samples", np.zeros(ds.sizes["samples"], dtype=np.int32))
times.append(time.monotonic())

pi = sg.diversity(ds)["stat_diversity"].values.sum()
times.append(time.monotonic())

print("sgkit_", chr, pi, *times, sep=",")
