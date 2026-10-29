use clap::Parser;
use itertools::Itertools;
use noodles::vcf::variant::record::samples::Sample;
use noodles::vcf::variant::record::samples::keys::key;
use noodles::vcf::variant::record::samples::series::Value;
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen::{AlleleID, SampleAlleleCounts};
use std::num::NonZeroUsize;
use std::path::PathBuf;

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    vcf: PathBuf,
}

fn main() {
    let options = Options::parse();

    let time_all_start = chrono::Utc::now();
    let mut time_compute_total = 0f64;

    let mut bcf = noodles::vcf::io::reader::Builder::default()
        .build_from_path(&options.vcf)
        .expect("Error opening file.");

    let header = bcf.read_header().unwrap();

    let mut buf_alleles = Vec::<i32>::new();
    let mut total = Diversity::default();

    let mut sac = SampleAlleleCounts::of_empty_sample_sets(NonZeroUsize::new(1).unwrap());

    for chunk in &bcf.records().chunks(1000) {
        let time_start_compute = chrono::Utc::now();
        sac.clear();
        time_compute_total += (chrono::Utc::now() - time_start_compute).as_seconds_f64();

        for record_result in chunk {
            let time_start_compute = chrono::Utc::now();
            let record = record_result.unwrap();
            // let num_alleles = 1 + record.alternate_bases().len();

            buf_alleles.clear();
            time_compute_total += (chrono::Utc::now() - time_start_compute).as_seconds_f64();

            for sample in record.samples().iter() {
                if let Some(Some(value)) = sample
                    // get the GT field
                    .get(&header, key::GENOTYPE)
                    .transpose()
                    .unwrap()
                {
                    match value {
                        Value::Genotype(genotype) => {
                            for entry in genotype.iter() {
                                let entry = entry.unwrap();

                                buf_alleles.push(entry.0.map(|a| a as i32).unwrap_or(-1));
                            }
                        }
                        other => {
                            // panic because this has basically no reason to happen
                            dbg!(other);
                            panic!(
                                "parsed a genotype field and didn't get a genotype enum variant!"
                            );
                        }
                    }
                };
            }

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

    let time_all = (chrono::Utc::now() - time_all_start).as_seconds_f64();

    println!(
        "{},{},{:?},{},{}",
        env!("CARGO_BIN_NAME"),
        options.vcf.display(),
        total,
        time_all,
        time_compute_total,
    );
}
