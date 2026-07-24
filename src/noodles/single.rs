use clap::Parser;
use itertools::Itertools;
use noodles::vcf::variant::record::AlternateBases;
use noodles::vcf::variant::record::samples::Sample;
use noodles::vcf::variant::record::samples::keys::key;
use noodles::vcf::variant::record::samples::series::Value;
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen::{AlleleCounts, SampleAlleleCounts};
use popgen_oxide_correctness::Timers;
use std::path::PathBuf;

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    vcf: PathBuf,
}

fn main() {
    let options = Options::parse();
    let mut timers = Timers::new();

    let mut bcf = noodles::vcf::io::reader::Builder::default()
        .build_from_path(&options.vcf)
        .expect("Error opening file.");

    let header = bcf.read_header().unwrap();

    let mut site_counts_from_record = Vec::<popgen::Count>::default();
    let mut total = Diversity::default();

    let ploidy = 2;

    for chunk in &bcf.records().chunks(1000) {
        let sac = timers.time("count", || {
            let mut sac = SampleAlleleCounts::default();

            for record_result in chunk {
                let record = record_result.unwrap();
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
                        .get(&header, key::GENOTYPE)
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
                                panic!(
                                    "parsed a genotype field and didn't get a genotype enum variant!"
                                );
                            }
                        }
                    };
                }

                let site =
                    AlleleCounts::try_new(&site_counts_from_record[..num_alleles], total_alleles)
                        .unwrap();
                sac.add_site_from_counts(site);
            }

            sac
        });

        timers.time("stat", || {
            total = total
                .try_reduce(Diversity::try_from_iter_sites(sac.iter()).unwrap())
                .unwrap()
        });
    }

    println!(
        "{},{},{:?},{},{}",
        env!("CARGO_BIN_NAME"),
        options.vcf.display(),
        total,
        timers["count"],
        timers["stat"],
    );
}
