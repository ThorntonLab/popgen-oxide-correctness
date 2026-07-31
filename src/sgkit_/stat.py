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

from .. import util

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
args = parser.parse_args()

chr = args.path.parts[-1].removeprefix("ALL.chr").removesuffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.zarr")

timers = util.Timers()

with timers.ctx("count"):
    ds = sg.load_dataset(args.path)
    ds["sample_cohort"] = ("samples", np.zeros(ds.sizes["samples"], dtype=np.int32))

    ac = sg.count_cohort_alleles(ds, merge=False).compute()

with timers.ctx("stat"):
    pi = sg.diversity(ac)["stat_diversity"].values.sum()

print("sgkit_", chr, f"Diversity({pi})", timers["count"], timers["stat"], sep=",")
