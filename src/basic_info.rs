use clap::Parser;
use std::path::PathBuf;
use std::sync::Arc;
use zarrs::array::Array;

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    zarr: PathBuf,
}

fn main() {
    let options = Options::parse();

    let fname = options.zarr.file_name().unwrap().to_string_lossy();
    let chr_no = fname
        .strip_prefix("ALL.chr")
        .unwrap()
        .strip_suffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.zarr")
        .unwrap()
        .to_owned();

    let store = Arc::new(zarrs::filesystem::FilesystemStore::new(&options.zarr).unwrap());

    let array_gt = Array::open(store.clone(), "/call_genotype").unwrap();
    let n_variants = array_gt.shape()[0];
    let n_samples = array_gt.shape()[1];
    let ploidy = array_gt.shape()[2];

    println!("{},{},{},{}", chr_no, n_variants, n_samples, ploidy);
}
