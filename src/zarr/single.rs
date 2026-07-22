use clap::Parser;
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen::{AlleleCounts, Count, SampleAlleleCounts};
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

    let store = Arc::new(zarrs::filesystem::FilesystemStore::new(&options.zarr).unwrap());

    let mut site_counts_from_record = Vec::<popgen::Count>::default();

    let mut total = Diversity::default();

    let array_gt = Array::open(store.clone(), "/call_genotype").unwrap();
    let array_masked = Array::open(store, "/call_genotype_mask").unwrap();
    // chunked by site
    let grid = array_gt.chunk_grid();
    assert_eq!(
        array_gt.chunk_grid().array_shape(),
        array_masked.chunk_grid().array_shape()
    );
    assert_eq!(
        array_gt.chunk_grid().grid_shape(),
        array_masked.chunk_grid().grid_shape()
    );
    let n_chunks = grid.grid_shape()[0];

    let shape = grid.array_shape();
    let alleles_per_site = shape[1] as usize * shape[2] as usize;

    for chunk_i in 0..n_chunks {
        let sac = timers.time("count", || {
            let mut sac = SampleAlleleCounts::default();

            let chunk_gt = array_gt
                .retrieve_chunk::<Vec<i8>>(&[chunk_i, 0, 0])
                .unwrap();
            let chunk_mask = array_masked
                .retrieve_chunk::<Vec<bool>>(&[chunk_i, 0, 0])
                .unwrap();

            for (site_gt, site_mask) in chunk_gt
                .chunks_exact(alleles_per_site)
                .zip(chunk_mask.chunks_exact(alleles_per_site))
            {
                let mut highest_allele = 0;
                site_counts_from_record.fill(0);

                for (&allele, &mask) in site_gt.iter().zip(site_mask) {
                    if !mask {
                        while site_counts_from_record.len() < (allele + 1) as usize {
                            site_counts_from_record.push(0);
                        }
                        site_counts_from_record[allele as usize] += 1;
                        highest_allele = highest_allele.max(allele);
                    }
                }

                let site = AlleleCounts::try_new(
                    &site_counts_from_record[..(highest_allele as usize + 1)],
                    site_gt.len() as Count,
                )
                .unwrap();
                sac.add_site_from_counts(site);
            }

            sac
        });

        timers.time("stat", || {
            total = total
                .try_reduce(Diversity::try_from_iter_sites(sac.iter()).unwrap())
                .unwrap()
        })
    }

    println!(
        "{},{},{:?},{},{}",
        env!("CARGO_BIN_NAME"),
        options.zarr.display(),
        total,
        timers["count"],
        timers["stat"],
    );
}
