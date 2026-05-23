use noodles::vcf::variant::record::samples::keys::key;
use noodles::vcf::variant::record::samples::series::Value;
use noodles::vcf::variant::record::samples::Sample;
use noodles::vcf::variant::record::AlternateBases;
use popgen::stats::{GlobalPi, GlobalStatistic};
use popgen::MultiSiteCounts;
use std::io::BufReader;
use std::path::Path;

fn main() {
    let path =
        Path::new("ALL.chr18.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz");

    let mut vcf =
        noodles::vcf::io::reader::Reader::new(BufReader::new(std::fs::File::open(path).unwrap()));
    let header = vcf.read_header().unwrap();

    let mut site_counts_from_record = Vec::<popgen::Count>::default();

    let ploidy = 2;
    let mut done = MultiSiteCounts::default();

    for result in vcf.records() {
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

        done.add_site_from_counts(site_counts_from_record.clone(), total_alleles)
            .unwrap();
    }

    dbg!(GlobalPi::try_from_iter_sites(done.iter()));
}
