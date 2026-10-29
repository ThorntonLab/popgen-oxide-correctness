use clap::Parser;
use itertools::Itertools;
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen::{AlleleID, SampleAlleleCounts};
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

    let time_all_start = chrono::Utc::now();
    let mut time_compute_total = 0f64;

    let mut bcf =
        rust_htslib::bcf::IndexedReader::from_path(&options.vcf).expect("Error opening file.");

    let mut gt_buf = (ptr::null_mut(), 0);
    let mut buf_alleles = Vec::<i32>::default();
    let mut total = Diversity::default();

    let mut sac = SampleAlleleCounts::of_empty_sample_sets(NonZeroUsize::new(1).unwrap());

    for chunk in &bcf.records().chunks(1000) {
        let time_start_compute = chrono::Utc::now();
        sac.clear();
        time_compute_total += (chrono::Utc::now() - time_start_compute).as_seconds_f64();

        for record_result in chunk {
            let time_start_compute = chrono::Utc::now();
            let record = record_result.unwrap();
            // let num_alleles = record.alleles().len();

            buf_alleles.clear();
            time_compute_total += (chrono::Utc::now() - time_start_compute).as_seconds_f64();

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

            let it =
                unsafe { slice::from_raw_parts(gt_buf.0.cast_const().cast::<i32>(), n as usize) }
                    .chunks(unsafe { fmt_inner.as_ref_unchecked().n as usize })
                    .map(|s| s.split(|v| *v == i32::MIN + 1).next().unwrap());

            for sample in it {
                for allele in sample {
                    buf_alleles.push(match allele {
                        0 | 1 => -1,
                        a => (a >> 1) - 1,
                    });
                }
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
