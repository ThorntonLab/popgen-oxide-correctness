#!/bin/bash

mkdir -p genomes
for chr in {1..22}; do
  if [ ! -f "genomes/ALL.chr$chr.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz" ]; then
    wget -P genomes "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr$chr.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    wget -P genomes "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr$chr.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi"
  fi
done

uv sync

mkdir -p data

for file in genomes/*.vcf.gz; do
  cargo r --release --bin htslib_single -- $file >> data/timing_single.csv
  cargo r --release --bin htslib_parallel -- $file >> data/timing_parallel.csv
  cargo r --release --bin noodles_single -- $file >> data/timing_single.csv
  cargo r --release --bin noodles_parallel -- $file >> data/timing_parallel.csv

  taskset -c 1 uv run -m src.allel_ -- --single $file >> data/timing_single.csv
  uv run -m src.allel_ -- $file >> data/timing_parallel.csv

  if [ ! -d "${file}.zarr" ]; then
    uv run -m src.sgkit_.to_zarr -- $file
  fi
done

for file in genomes/*.zarr; do
  if [ ! -f data/basic_info.csv ]; then
    uv run -m src.sgkit_.to_zarr -- $file
    cargo r --release --bin basic_info -- $file >> data/basic_info.csv
  fi

  cargo r --release --bin zarr_single -- $file >> data/timing_single.csv
  cargo r --release --bin zarr_parallel -- $file >> data/timing_parallel.csv
  taskset -c 1 uv run -m src.sgkit_.stat -- --single $file >> data/timing_single.csv
  uv run -m src.sgkit_.stat -- $file >> data/timing_parallel.csv
  uv run -m src.pg_gpu_ -- $file >> data/timing_parallel.csv
done

uv run plot_vcf_stats.py
