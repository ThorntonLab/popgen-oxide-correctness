import argparse
import os
import pathlib
import time

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
parser.add_argument("--single", action="store_true")
args = parser.parse_args()

if args.single:
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"

if args.single:
    import dask
    dask.config.set(scheduler="single-threaded")

import sgkit as sg
import numpy as np

# try to trigger numba JIT with a dummy dataset
time_warmup_start = time.perf_counter()
dummy_ds = sg.load_dataset("empty.vcf.zarr")
dummy_ds["sample_cohort"] = ("samples", np.zeros(dummy_ds.sizes["samples"], dtype=np.int32))
sg.diversity(dummy_ds)["stat_diversity"].sum().to_numpy().item()
# print(time.perf_counter() - time_warmup_start)

chr = args.path.parts[-1].removeprefix("ALL.chr").removesuffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.zarr")

time_all_start = time.perf_counter()

ds = sg.load_dataset(args.path, consolidated=False)
ds["sample_cohort"] = ("samples", np.zeros(ds.sizes["samples"], dtype=np.int32))

pi = sg.diversity(ds)["stat_diversity"].sum().to_numpy().item()
time_all = time.perf_counter() - time_all_start

program_name = "sgkit_single" if args.single else "sgkit_parallel"
print(program_name, chr, f"Diversity({pi})", time_all, "", sep=",")