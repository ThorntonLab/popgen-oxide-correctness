use clap::Parser;
use noodles::core::{Position, Region};
use noodles::vcf::Header;
use noodles::vcf::variant::record::AlternateBases;
use noodles::vcf::variant::record::samples::Sample;
use noodles::vcf::variant::record::samples::keys::key;
use noodles::vcf::variant::record::samples::series::Value;
use popgen::AlleleCounts;
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen_oxide_correctness::Timers;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

#[derive(Debug)]
struct Job {
    contig: String,
    header: Arc<Header>,
    start: usize,
    end: Option<usize>,
}

fn process_job<R, Stat>(reader: &mut noodles::vcf::io::IndexedReader<R>, job: Job) -> Stat
where
    R: noodles::bgzf::io::Seek + noodles::bgzf::io::BufRead,
    Stat: Default + UnpolarisedSiteStat,
{
    let region = Region::new(
        job.contig.clone(),
        Position::try_from(job.start).unwrap()
            ..=Position::try_from(job.end.unwrap_or(usize::MAX)).unwrap(),
    );
    let query = reader.query(&job.header, &region).unwrap();

    let mut site_counts_from_record = Vec::<popgen::Count>::default();
    let mut ret = Stat::default();

    let ploidy = 2;

    for result in query.records() {
        let record = result.unwrap();

        let num_alleles = 1 + record.alternate_bases().len();
        if num_alleles > site_counts_from_record.len() {
            site_counts_from_record.fill(0);
            site_counts_from_record.resize(num_alleles, 0);
        } else {
            site_counts_from_record.truncate(num_alleles);
            site_counts_from_record.fill(0);
        }

        let mut total_alleles = 0;

        for sample in record.samples().iter() {
            total_alleles += ploidy;
            if let Some(Some(value)) = sample
                // get the GT field
                .get(&job.header, key::GENOTYPE)
                .transpose()
                .unwrap()
            {
                match value {
                    Value::Genotype(genotype) => {
                        for entry in genotype.iter() {
                            let entry = entry.unwrap();
                            if let (Some(allele), _) = entry {
                                site_counts_from_record[allele] += 1;
                            }
                        }
                    }
                    other => {
                        // panic because this has basically no reason to happen
                        dbg!(other);
                        panic!("parsed a genotype field and didn't get a genotype enum variant!");
                    }
                }
            };
        }

        ret.try_add_site(
            AlleleCounts::try_new(&site_counts_from_record[..num_alleles], total_alleles).unwrap(),
        )
        .unwrap();
    }

    ret
}

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    vcf: PathBuf,
}

fn main() {
    let options = Options::parse();
    let mut timers = Timers::new();

    let fname = options.vcf.file_name().unwrap().to_string_lossy();
    let chr_no = fname
        .strip_prefix("ALL.chr")
        .unwrap()
        .strip_suffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")
        .unwrap()
        .to_owned();

    let path = Arc::<Path>::from(options.vcf);

    let total = timers.time("all", || {
        let index = noodles::tabix::fs::read(format!("{}.tbi", (*path).display())).unwrap();
        let mut vcf = noodles::vcf::io::indexed_reader::Builder::default()
            .set_index(index.clone())
            .build_from_path(&path)
            .unwrap();
        let header = Arc::new(vcf.read_header().unwrap());

        let batch_size = 100_000;

        let contig_lengths = header
            .contigs()
            .iter()
            .map(|(name, values)| {
                let length = values.length().unwrap();
                (name.clone(), length)
            })
            .collect::<HashMap<_, _>>();

        let n_workers = std::thread::available_parallelism().unwrap().get();
        let (tx, rx) = crossbeam_channel::unbounded();
        let (res_tx, res_rx) = crossbeam_channel::unbounded();

        let mut start = 1;
        let contig_len = contig_lengths[&chr_no];
        while start <= contig_len {
            let end = (start + batch_size).min(contig_len + 1);
            tx.send(Job {
                header: header.clone(),
                contig: chr_no.clone(),
                start,
                end: Some(end),
            })
            .expect("still alive");
            start = end;
        }

        let handles = (0..n_workers)
            .map(|_| {
                let path = path.clone();
                let index = index.clone();
                let rx = rx.clone();
                let res_tx = res_tx.clone();

                std::thread::spawn(move || {
                    let mut vcf = noodles::vcf::io::indexed_reader::Builder::default()
                        .set_index(index)
                        .build_from_path(&path)
                        .unwrap();

                    for batch in rx {
                        let r = process_job(&mut vcf, batch);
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

        res_rx
            .into_iter()
            .fold(Diversity::default(), |a, b| a.try_reduce(b).unwrap())
    });

    println!(
        "{},{},{:?},{}",
        env!("CARGO_BIN_NAME"),
        chr_no,
        total,
        timers["all"],
    );
}
