use clap::Parser;
use noodles::vcf::variant::record::samples::keys::key;
use noodles::vcf::variant::record::samples::series::Value;
use noodles::vcf::variant::record::samples::Sample;
use noodles::vcf::variant::record::AlternateBases;
use popgen::stats::{GlobalPi, GlobalStatistic};
use popgen::SiteCounts;
use rust_htslib::bcf::Read;
use std::path::PathBuf;
use std::time::SystemTime;

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    vcf: PathBuf,
}

fn main() {
    let options = Options::parse();
    let time = SystemTime::now();

    let mut bcf = noodles::vcf::io::reader::Builder::default()
        .build_from_path(&options.vcf)
        .expect("Error opening file.");

    let header = bcf.read_header().unwrap();

    let mut site_counts_from_record = Vec::<popgen::Count>::default();

    let mut total = GlobalPi::default();

    let ploidy = 2;

    for record_result in bcf.records() {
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
                            site_counts_from_record[entry.unwrap().0.unwrap()] += 1;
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

        total
            .try_add_site(
                SiteCounts::try_new(&site_counts_from_record[..num_alleles], total_alleles)
                    .unwrap(),
            )
            .unwrap();
    }

    println!(
        "{},{},{:?},{}",
        env!("CARGO_BIN_NAME"),
        options.vcf.display(),
        total,
        time.elapsed().unwrap().as_millis()
    );
}
