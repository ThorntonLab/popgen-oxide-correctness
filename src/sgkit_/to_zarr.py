import argparse
import pathlib
import time

import bio2zarr.vcf as v2z

parser = argparse.ArgumentParser()
parser.add_argument("path", type=pathlib.Path)
args = parser.parse_args()

chr = args.path.parts[-1].removeprefix("ALL.chr").removesuffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")
zarr_target = args.path.with_suffix(args.path.suffix + ".zarr")

times = [time.monotonic_ns()]
zarr = v2z.convert([args.path], vcz_path=zarr_target)
times.append(time.monotonic_ns())

print("sgkit_to_zarr", chr, (times[1] - times[0]) / 1_000_000, sep=",")
