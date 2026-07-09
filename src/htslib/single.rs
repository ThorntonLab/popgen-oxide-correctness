use clap::Parser;
use itertools::Itertools;
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen::{AlleleCounts, SampleAlleleCounts};
use popgen_oxide_correctness::Timers;
use rust_htslib::bcf::Read;
use rust_htslib::bcf::record::GenotypeAllele;
use rust_htslib::htslib;
use std::path::PathBuf;
use std::{ptr, slice};

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    vcf: PathBuf,
}

fn main() {
    let options = Options::parse();
    let mut timers = Timers::new();

    let mut bcf =
        rust_htslib::bcf::IndexedReader::from_path(&options.vcf).expect("Error opening file.");

    let mut gt_buf = (ptr::null_mut(), 0);
    let mut site_counts_from_record = Vec::<popgen::Count>::default();
    let mut total = Diversity::default();

    for chunk in &bcf.records().chunks(1000) {
        let sac = timers.time("count", || {
            let mut sac = SampleAlleleCounts::default();

            for record_result in chunk {
                let record = record_result.unwrap();
                let num_alleles = record.alleles().len();

                if num_alleles > site_counts_from_record.len() {
                    site_counts_from_record.fill(0);
                    site_counts_from_record.resize(num_alleles, 0);
                } else {
                    site_counts_from_record.truncate(num_alleles);
                    site_counts_from_record.fill(0);
                }

                let n = {
                    let format_values = unsafe {
                        htslib::bcf_get_format_values(
                            record.header().as_ptr(),
                            record.inner,
                            c"GT".as_ptr(),
                            &mut gt_buf.0,
                            &mut gt_buf.1,
                            htslib::BCF_HT_INT as i32,
                        )
                    };
                    match format_values {
                        -1 | -2 => panic!("err"),
                        -3 => panic!("empty"),
                        ret => ret,
                    }
                };

                let fmt_inner = unsafe {
                    htslib::bcf_get_fmt(record.header().as_ptr(), record.inner, c"GT".as_ptr())
                };

                let it = unsafe {
                    slice::from_raw_parts(gt_buf.0.cast_const().cast::<i32>(), n as usize)
                }
                .chunks(unsafe { fmt_inner.as_ref_unchecked().n as usize })
                .map(|s| s.split(|v| *v == i32::MIN + 1).next().unwrap());

                let mut total_alleles = 0;
                for sample in it {
                    for allele in sample {
                        let gta = GenotypeAllele::from(*allele);
                        // Filter out missing genotypes
                        if let GenotypeAllele::Phased(ind) | GenotypeAllele::Unphased(ind) = gta {
                            site_counts_from_record[ind as usize] += 1;
                        }
                        total_alleles += 1;
                    }
                }

                let site =
                    AlleleCounts::try_new(&site_counts_from_record[..num_alleles], total_alleles)
                        .unwrap();

                sac.add_site_from_counts(site.counts(), site.total_alleles())
                    .unwrap();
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
