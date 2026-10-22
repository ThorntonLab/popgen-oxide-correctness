use clap::Parser;
use itertools::Itertools;
use noodles::vcf::variant::record::samples::Sample;
use noodles::vcf::variant::record::samples::keys::key;
use noodles::vcf::variant::record::samples::series::Value;
use noodles::vcf::variant::record::{AlternateBases, Samples};
use popgen::SampleAlleleCounts;
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen_oxide_correctness::Timers;
use std::num::NonZeroUsize;
use std::path::PathBuf;

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    vcf: PathBuf,
}

fn main() {
    let options = Options::parse();
    let timers = Timers::new();

    let mut bcf = noodles::vcf::io::reader::Builder::default()
        .build_from_path(&options.vcf)
        .expect("Error opening file.");

    let time_all = timers.time("all");

    let header = bcf.read_header().unwrap();

    let mut site_counts_from_record = Vec::<popgen::Count>::default();
    let mut total = Diversity::default();

    let ploidy = 2;

    let mut sac = SampleAlleleCounts::of_empty_sample_sets(NonZeroUsize::new(1).unwrap());

    for chunk in &timers.time_it("io", bcf.record_bufs(&header)).chunks(1000) {
        sac.clear();

        for record_result in chunk {
            let record = record_result.unwrap();
            let num_alleles = 1 + record.alternate_bases().len();

            // this is compute
            if num_alleles > site_counts_from_record.len() {
                site_counts_from_record.fill(0);
                site_counts_from_record.resize(num_alleles, 0);
            } else {
                site_counts_from_record.truncate(num_alleles);
                site_counts_from_record.fill(0);
            }

            let mut total_alleles = 0;

            let mut time_io = Some(timers.time("io"));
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
                                let _ = time_io.take();

                                if let (Some(allele), _) = entry {
                                    site_counts_from_record[allele] += 1;
                                }

                                time_io = Some(timers.time("io"));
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

            drop(time_io);

            sac.extend_sample_sets_from_site_iter(std::iter::once((
                &site_counts_from_record[..num_alleles],
                total_alleles,
            )))
            .unwrap();
        }

        total = total
            .try_reduce(Diversity::try_from_iter_sites(sac.iter_sample_set(0).unwrap()).unwrap())
            .unwrap()
    }

    drop(time_all);

    println!(
        "{},{},{:?},{},{}",
        env!("CARGO_BIN_NAME"),
        options.vcf.display(),
        total,
        timers.get("all").unwrap(),
        timers.get("io").unwrap(),
    );
}
