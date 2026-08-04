import argparse
import os
import pathlib

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
parser.add_argument("--single", action="store_true")
args = parser.parse_args()

if args.single:
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"

import sgkit as sg
import numpy as np
import dask

if args.single:
    dask.config.set(scheduler="single-threaded")

from .. import util

chr = args.path.parts[-1].removeprefix("ALL.chr").removesuffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.zarr")

timers = util.Timers()

with timers.ctx("all"):
    ds = sg.load_dataset(args.path, consolidated=False)
    ds["sample_cohort"] = ("samples", np.zeros(ds.sizes["samples"], dtype=np.int32))

    # allow sgkit to lazily do counts
    pi = sg.diversity(ds)["stat_diversity"].values.sum()

print("sgkit_", chr, f"Diversity({pi})", timers["all"], sep=",")
