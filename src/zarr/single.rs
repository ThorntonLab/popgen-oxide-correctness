use clap::Parser;
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen::{AlleleID, SampleAlleleCounts};
use std::num::NonZeroUsize;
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

    let time_start_all = chrono::Utc::now();
    let mut time_compute_total = 0f64;

    let store = Arc::new(zarrs::filesystem::FilesystemStore::new(&options.zarr).unwrap());

    let mut total = Diversity::default();

    let array_gt = Array::open(store.clone(), "/call_genotype").unwrap();
    // chunked by site
    let grid = array_gt.chunk_grid();
    let n_chunks = grid.grid_shape()[0];

    let max_distinct_alleles = {
        let array_variant_allele = Array::open(store.clone(), "/variant_allele").unwrap();
        array_variant_allele.shape()[1] as usize
    };
    let mut buf_counts = vec![0; max_distinct_alleles];

    let shape = grid.array_shape();
    // for consistency, use this even though we get a vec out already
    let mut buf_alleles = Vec::<i32>::default();
    let alleles_per_site = shape[1] as usize * shape[2] as usize;

    let mut sac = SampleAlleleCounts::of_empty_sample_sets(NonZeroUsize::new(1).unwrap());

    for chunk_i in 0..n_chunks {
        let time_start_compute = chrono::Utc::now();
        sac.clear();
        time_compute_total += (chrono::Utc::now() - time_start_compute).as_seconds_f64();

        let chunk_gt = array_gt
            .retrieve_chunk::<Vec<i8>>(&[chunk_i, 0, 0])
            .unwrap();

        for site_gt in chunk_gt.chunks_exact(alleles_per_site) {
            let time_start_compute = chrono::Utc::now();
            buf_alleles.clear();
            time_compute_total += (chrono::Utc::now() - time_start_compute).as_seconds_f64();

            buf_alleles.extend(site_gt.iter().map(|&i| i as i32));

            let time_start_compute = chrono::Utc::now();
            sac.add_site(buf_alleles.iter().map(|a| match a {
                &p if p >= 0 => Some(AlleleID::from(p as usize)),
                _ => None,
            }))
            .unwrap();
            time_compute_total += (chrono::Utc::now() - time_start_compute).as_seconds_f64();
        }

        let time_start_compute = chrono::Utc::now();
        total = total
            .try_reduce(Diversity::try_from_iter_sites(sac.iter_sample_set(0).unwrap()).unwrap())
            .unwrap();
        time_compute_total += (chrono::Utc::now() - time_start_compute).as_seconds_f64();
    }

    let time_all = (chrono::Utc::now() - time_start_all).as_seconds_f64();

    println!(
        "{},{},{:?},{},{}",
        env!("CARGO_BIN_NAME"),
        options.zarr.display(),
        total,
        time_all,
        time_compute_total,
    );
}
