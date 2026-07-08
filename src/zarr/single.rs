use clap::Parser;
use popgen::AlleleCounts;
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use std::path::PathBuf;
use std::sync::Arc;
use std::time::SystemTime;
use zarrs::array::Array;

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    zarr: PathBuf,
}

fn main() {
    let options = Options::parse();
    let time = SystemTime::now();

    let store = Arc::new(zarrs::filesystem::FilesystemStore::new(&options.zarr).unwrap());

    let mut site_counts_from_record = Vec::<popgen::Count>::default();

    let mut total = Diversity::default();

    let array = Array::open(store, "/call_genotype").unwrap();
    // chunked by site
    let grid = array.chunk_grid();
    let n_chunks = grid.grid_shape()[0];

    let shape = grid.array_shape();
    let alleles_per_site = shape[1] as usize * shape[2] as usize;

    for chunk_i in 0..n_chunks {
        let chunk = array.retrieve_chunk::<Vec<i8>>(&[chunk_i, 0, 0]).unwrap();

        for site in chunk.chunks(alleles_per_site) {
            let mut highest_allele = 0;
            let mut total_alleles = 0;
            site_counts_from_record.fill(0);

            for &allele in site {
                assert!(allele >= 0);
                while site_counts_from_record.len() < (allele + 1) as usize {
                    site_counts_from_record.push(0);
                }
                site_counts_from_record[allele as usize] += 1;
                total_alleles += 1;
                highest_allele = highest_allele.max(allele);
            }

            total
                .try_add_site(
                    AlleleCounts::try_new(
                        &site_counts_from_record[..(highest_allele as usize + 1)],
                        total_alleles,
                    )
                    .unwrap(),
                )
                .unwrap();
        }
    }

    println!(
        "{},{},{:?},{}",
        env!("CARGO_BIN_NAME"),
        options.zarr.display(),
        total,
        time.elapsed().unwrap().as_millis()
    );
}
