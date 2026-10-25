use clap::Parser;
use itertools::Itertools;
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen::{Count, SampleAlleleCounts};
use popgen_oxide_correctness::Timers;
use rust_htslib::bcf::Read;
use rust_htslib::htslib;
use std::num::NonZeroUsize;
use std::path::PathBuf;
use std::{ptr, slice};

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    vcf: PathBuf,
}

fn main() {
    let options = Options::parse();
    let timers = Timers::new();

    let time_all = timers.time("all");

    let mut bcf =
        rust_htslib::bcf::IndexedReader::from_path(&options.vcf).expect("Error opening file.");

    let mut gt_buf = (ptr::null_mut(), 0);
    let mut site_counts_from_record = Vec::<popgen::Count>::default();
    let mut total = Diversity::default();

    let mut sac = SampleAlleleCounts::of_empty_sample_sets(NonZeroUsize::new(1).unwrap());

    for chunk in &bcf.records().chunks(1000) {
        let time_compute = timers.time("compute");
        sac.clear();
        drop(time_compute);

        for record_result in chunk {
            let time_compute = timers.time("compute");
            let record = record_result.unwrap();
            let num_alleles = record.alleles().len();

            if num_alleles > site_counts_from_record.len() {
                site_counts_from_record.fill(0);
                site_counts_from_record.resize(num_alleles, 0);
            } else {
                site_counts_from_record.truncate(num_alleles);
                site_counts_from_record.fill(0);
            }
            drop(time_compute);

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

            // below here is compute
            let it =
                unsafe { slice::from_raw_parts(gt_buf.0.cast_const().cast::<i32>(), n as usize) }
                    .chunks(unsafe { fmt_inner.as_ref_unchecked().n as usize })
                    .map(|s| s.split(|v| *v == i32::MIN + 1).next().unwrap());

            let time_compute = timers.time("compute");
            let mut total_alleles = 0;
            for sample in it {
                total_alleles += sample.len();
                for allele in sample {
                    match allele {
                        0 => {}
                        1 => {}
                        a => site_counts_from_record[((a >> 1) - 1) as usize] += 1,
                    }
                }
            }

            sac.extend_sample_sets_from_site_iter(std::iter::once((
                &site_counts_from_record[..num_alleles],
                total_alleles as Count,
            )))
            .unwrap();
            drop(time_compute);
        }

        let time_compute = timers.time("compute");
        total = total
            .try_reduce(Diversity::try_from_iter_sites(sac.iter_sample_set(0).unwrap()).unwrap())
            .unwrap();
        drop(time_compute);
    }

    drop(time_all);

    println!(
        "{},{},{:?},{},{}",
        env!("CARGO_BIN_NAME"),
        options.vcf.display(),
        total,
        timers.get("all").unwrap(),
        timers.get("compute").unwrap(),
    );
}
