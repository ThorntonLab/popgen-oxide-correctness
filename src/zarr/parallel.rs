use clap::Parser;
use popgen::{AlleleCounts, Count};
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use std::path::PathBuf;
use std::sync::Arc;
use std::time::SystemTime;
use zarrs::array::Array;
use zarrs::filesystem::FilesystemStore;

#[derive(Debug)]
struct Job {
    chunk_no: u64,
}

fn process_job<Stat>(
    array_gt: &Array<FilesystemStore>,
    array_mask: &Array<FilesystemStore>,
    alleles_per_site: usize,
    job: Job,
) -> Stat
where
    Stat: Default + UnpolarisedSiteStat,
{
    let chunk_gt = array_gt
        .retrieve_chunk::<Vec<i8>>(&[job.chunk_no, 0, 0])
        .unwrap();
    let chunk_mask = array_mask
        .retrieve_chunk::<Vec<bool>>(&[job.chunk_no, 0, 0])
        .unwrap();

    let mut total = Stat::default();
    let mut site_counts_from_record = Vec::<popgen::Count>::default();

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

        total
            .try_add_site(
                AlleleCounts::try_new(
                    &site_counts_from_record[..(highest_allele as usize + 1)],
                    site_gt.len() as Count,
                )
                .unwrap(),
            )
            .unwrap();
    }

    total
}

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    zarr: PathBuf,
}

fn main() {
    let options = Options::parse();
    let time = SystemTime::now();

    let store = Arc::new(FilesystemStore::new(&options.zarr).unwrap());

    let array_gt = Arc::new(Array::open(store.clone(), "/call_genotype").unwrap());
    let array_mask = Arc::new(Array::open(store, "/call_genotype_mask").unwrap());

    // chunked by site
    let grid = array_gt.chunk_grid();
    assert_eq!(
        array_gt.chunk_grid().array_shape(),
        array_mask.chunk_grid().array_shape()
    );
    assert_eq!(
        array_gt.chunk_grid().grid_shape(),
        array_mask.chunk_grid().grid_shape()
    );

    let n_chunks = grid.grid_shape()[0];

    let shape = grid.array_shape();
    let alleles_per_site = shape[1] as usize * shape[2] as usize;

    let n_workers = std::thread::available_parallelism().unwrap().get();
    let (tx, rx) = crossbeam_channel::unbounded();
    let (res_tx, res_rx) = crossbeam_channel::unbounded();

    for chunk_no in 0..n_chunks {
        tx.send(Job { chunk_no }).unwrap();
    }

    let handles = (0..n_workers)
        .map(|_| {
            let rx = rx.clone();
            let res_tx = res_tx.clone();
            let array_gt = array_gt.clone();
            let array_mask = array_mask.clone();

            std::thread::spawn(move || {
                for batch in rx {
                    let r = process_job(&array_gt, &array_mask, alleles_per_site, batch);
                    res_tx.send(r).expect("still alive");
                }
            })
        })
        .collect::<Vec<_>>();

    drop(tx);
    drop(rx);
    drop(res_tx);

    for h in handles {
        h.join().expect("worker panicked");
    }

    let total = res_rx
        .into_iter()
        .fold(Diversity::default(), |a, b| a.try_reduce(b).unwrap());

    println!(
        "{},{},{:?},{}",
        env!("CARGO_BIN_NAME"),
        options.zarr.display(),
        total,
        time.elapsed().unwrap().as_micros()
    );
}
