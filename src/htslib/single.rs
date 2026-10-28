use chrono::prelude::*;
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
    // let time_all = timers.time("all");

    let begin_work_flow = Utc::now();
    let mut bcf =
        rust_htslib::bcf::IndexedReader::from_path(&options.vcf).expect("Error opening file.");

    let mut gt_buf = (ptr::null_mut(), 0);
    let mut buf_alleles = Vec::<i32>::default();
    let mut buf_counts = Vec::<popgen::Count>::default();
    let mut total = Diversity::default();

    let mut sac = SampleAlleleCounts::of_empty_sample_sets(NonZeroUsize::new(1).unwrap());
    let mut ttl_compute = 0.0;

    for chunk in &bcf.records().chunks(1000) {
        //let time_compute = timers.time("compute");
        let pre_compute = Utc::now();
        sac.clear();
        let post_compute = Utc::now();
        ttl_compute += (post_compute - pre_compute).as_seconds_f64();
        //drop(time_compute);

        for record_result in chunk {
            let pre_compute = Utc::now();
            //let time_compute = timers.time("compute");
            let record = record_result.unwrap();
            let num_alleles = record.alleles().len();

            buf_alleles.clear();
            //drop(time_compute);
            let post_compute = Utc::now();
            ttl_compute += (post_compute - pre_compute).as_seconds_f64();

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

            for sample in it {
                for allele in sample {
                    buf_alleles.push(match allele {
                        0 | 1 => -1,
                        a => (a >> 1) - 1,
                    });
                }
            }

            let pre_compute = Utc::now();
            //            let time_compute = timers.time("compute");
            //if num_alleles > buf_counts.len() {
            //    buf_counts.fill(0);
            //    buf_counts.resize(num_alleles, 0);
            //} else {
            //    buf_counts.truncate(num_alleles);
            //    buf_counts.fill(0);
            //}

            //for &a in buf_alleles.iter() {
            //    if a >= 0 {
            //        buf_counts[a as usize] += 1;
            //    }
            //}
            // assert_eq!(
            //     num_alleles as i32,
            //     *buf_alleles.iter().max().unwrap() + 1,
            //     "{:?}",
            //     &buf_counts[0..num_alleles]
            // );

            sac.add_site(buf_alleles.iter().map(|&i| {
                if i >= 0 {
                    Some((i as usize).into())
                } else {
                    None
                }
            }))
            .unwrap();
            //sac.extend_sample_sets_from_site_iter(std::iter::once((
            //    &buf_counts[..num_alleles],
            //    buf_alleles.len() as Count,
            //)))
            //.unwrap();
            //drop(time_compute);
            let post_compute = Utc::now();
            ttl_compute += (post_compute - pre_compute).as_seconds_f64();
        }

        let pre_compute = Utc::now();
        //let time_compute = timers.time("compute");
        total = total
            .try_reduce(Diversity::try_from_iter_sites(sac.iter_sample_set(0).unwrap()).unwrap())
            .unwrap();
        //drop(time_compute);
        let post_compute = Utc::now();
        ttl_compute += (post_compute - pre_compute).as_seconds_f64();
    }
    let ttl_workflow_time = (Utc::now() - begin_work_flow).as_seconds_f64();

    //drop(time_all);

    println!(
        "{},{},{:?},{},{}",
        env!("CARGO_BIN_NAME"),
        options.vcf.display(),
        total,
        //timers.get("all").unwrap(),
        //timers.get("compute").unwrap(),
        ttl_workflow_time,
        ttl_compute,
    );
}
