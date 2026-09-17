use clap::Parser;
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen::{Count, SampleAlleleCounts};
use popgen_oxide_correctness::Timers;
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
    let mut timers = Timers::new();

    let total = timers.time("all", || {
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
        let mut site_counts_from_record = vec![0; max_distinct_alleles];

        let shape = grid.array_shape();
        let alleles_per_site = shape[1] as usize * shape[2] as usize;

        for chunk_i in 0..n_chunks {
            let mut sac = SampleAlleleCounts::of_empty_populations(1);

            let chunk_gt = array_gt
                .retrieve_chunk::<Vec<i8>>(&[chunk_i, 0, 0])
                .unwrap();

            for site_gt in chunk_gt.chunks_exact(alleles_per_site) {
                let mut highest_allele = 0;
                site_counts_from_record.fill(0);

                for &allele in site_gt {
                    if allele >= 0 {
                        site_counts_from_record[allele as usize] += 1;
                        highest_allele = highest_allele.max(allele);
                    }
                }

                sac.extend_populations_from_site(|_| {
                    (
                        &site_counts_from_record[..(highest_allele as usize + 1)],
                        site_gt.len() as Count,
                    )
                })
                .unwrap();
            }

            total = total
                .try_reduce(
                    Diversity::try_from_iter_sites(sac.iter_population(0).unwrap()).unwrap(),
                )
                .unwrap()
        }

        total
    });

    println!(
        "{},{},{:?},{}",
        env!("CARGO_BIN_NAME"),
        options.zarr.display(),
        total,
        timers["all"],
    );
}
