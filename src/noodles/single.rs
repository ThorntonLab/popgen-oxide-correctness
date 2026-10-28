use chrono::prelude::*;
use clap::Parser;
use itertools::Itertools;
use noodles::vcf::variant::record::AlternateBases;
use noodles::vcf::variant::record::samples::Sample;
use noodles::vcf::variant::record::samples::keys::key;
use noodles::vcf::variant::record::samples::series::Value;
use popgen::stats::{Diversity, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen::{Count, SampleAlleleCounts};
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
    //let timers = Timers::new();

    let begin_work_flow = Utc::now();
    let mut bcf = noodles::vcf::io::reader::Builder::default()
        .build_from_path(&options.vcf)
        .expect("Error opening file.");

    // let time_all = timers.time("all");

    let header = bcf.read_header().unwrap();

    let mut buf_alleles = Vec::<i32>::default();
    let mut buf_counts = Vec::<popgen::Count>::default();
    let mut total = Diversity::default();

    let mut sac = SampleAlleleCounts::of_empty_sample_sets(NonZeroUsize::new(1).unwrap());
    let mut ttl_compute = 0.0;

    for chunk in &bcf.records().chunks(1000) {
        // let time_compute = timers.time("compute");
        let pre_compute = Utc::now();
        sac.clear();
        let post_compute = Utc::now();
        ttl_compute += (post_compute - pre_compute).as_seconds_f64();
        //drop(time_compute);

        for record_result in chunk {
            // let time_compute = timers.time("compute");
            let pre_compute = Utc::now();
            let record = record_result.unwrap();
            let num_alleles = 1 + record.alternate_bases().len();
            buf_alleles.clear();
            let post_compute = Utc::now();
            ttl_compute += (post_compute - pre_compute).as_seconds_f64();

            // drop(time_compute);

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

            //  let time_compute = timers.time("compute");
            let pre_compute = Utc::now();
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
            let post_compute = Utc::now();
            ttl_compute += (post_compute - pre_compute).as_seconds_f64();
            //drop(time_compute);
        }

        //let time_compute = timers.time("compute");
        let pre_compute = Utc::now();
        total = total
            .try_reduce(Diversity::try_from_iter_sites(sac.iter_sample_set(0).unwrap()).unwrap())
            .unwrap();
        let post_compute = Utc::now();
        ttl_compute += (post_compute - pre_compute).as_seconds_f64();
        //drop(time_compute);
    }
    let ttl_workflow_time = (Utc::now() - begin_work_flow).as_seconds_f64();

    //drop(time_all);

    println!(
        "{},{},{:?},{},{}",
        env!("CARGO_BIN_NAME"),
        options.vcf.display(),
        total,
        ttl_workflow_time,
        ttl_compute,
        //timers.get("all").unwrap(),
        //timers.get("compute").unwrap(),
    );
}
