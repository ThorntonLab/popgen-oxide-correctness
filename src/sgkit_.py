import argparse
import pathlib
import time

import sgkit as sg
import bio2zarr.vcf as v2z
import xarray as xr
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
args = parser.parse_args()

chr = args.path.parts[-1].lstrip("ALL.chr").rstrip(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")

times = [time.monotonic()]
zarr_target = args.path.with_suffix(args.path.suffix + ".zarr")
zarr = v2z.convert([args.path], vcz_path=zarr_target)
times.append(time.monotonic())

ds = sg.load_dataset(zarr_target, consolidated=False)
ds["sample_cohort"] = ("samples", np.zeros(ds.sizes["samples"], dtype=np.int32))
times.append(time.monotonic())

pi = sg.diversity(ds)["stat_diversity"].values.sum()
times.append(time.monotonic())

print("sgkit_", chr, pi, *times, sep=",")
