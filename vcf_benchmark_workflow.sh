#!/bin/sh

cargo build --bin htslib_single --release
cargo build --bin htslib_parallel --release
cargo build --bin noodles_single --release
cargo build --bin noodles_parallel --release
cargo build --bin from_zarr --release

uv sync

mkdir -p data
for file in genomes/*.vcf.gz; do
  ./target/release/htslib_single $file >> data/timing.csv
  ./target/release/htslib_parallel $file >> data/timing.csv
  ./target/release/noodles_single $file >> data/timing.csv
  ./target/release/noodles_parallel $file >> data/timing.csv
  if [ ! -d "${file}.zarr" ]; then
    uv run src/sgkit_/to_zarr.py
  fi

  ./target/release/from_zarr $file >> data/timimg.csv
  uv run src/sgkit_/stat.py >> data/timing.csv
done

uv run plot_vcf_stats.py
