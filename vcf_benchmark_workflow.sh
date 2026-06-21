#!/bin/sh

mkdir -p genomes
for chr in {1..22}; do
  if [ ! -f "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz" ]; then
    wget -P genomes "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    wget -P genomes "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi"
  fi
done

cargo build --bin basic_info --release

cargo build --bin htslib_single --release
cargo build --bin htslib_parallel --release
cargo build --bin noodles_single --release
cargo build --bin noodles_parallel --release
cargo build --bin from_zarr --release

uv sync

mkdir -p data

for file in genomes/*.vcf.gz; do
  ./target/release/basic_info $file >> data/basic_info.csv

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
