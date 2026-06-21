use clap::Parser;
use rust_htslib::bcf::{HeaderRecord, Read};
use rust_htslib::htslib;
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::Arc;
use std::{ptr, slice};

#[derive(Debug)]
struct Job {
    rid: u32,
    start: u64,
    end: Option<u64>,
}

#[derive(Debug, Default)]
struct BasicInfo(usize, usize);

impl BasicInfo {
    fn add_site(&mut self, num_alleles: usize) {
        self.0 += 1;
        self.1 += num_alleles;
    }

    fn combine(&mut self, other: Self) {
        self.0 += other.0;
        self.1 += other.1;
    }
}

impl std::fmt::Display for BasicInfo {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "{},{}", self.0, self.1)
    }
}

fn process_job(reader: &mut rust_htslib::bcf::IndexedReader, job: Job) -> BasicInfo {
    reader.fetch(job.rid, job.start, job.end).unwrap();

    let mut gt_buf = (ptr::null_mut(), 0);
    let mut ret = BasicInfo::default();

    for result in reader.records() {
        let record = result.unwrap();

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

        let fmt_inner =
            unsafe { htslib::bcf_get_fmt(record.header().as_ptr(), record.inner, c"GT".as_ptr()) };

        let total_alleles =
            unsafe { slice::from_raw_parts(gt_buf.0.cast_const().cast::<i32>(), n as usize) }
                .chunks(unsafe { fmt_inner.as_ref_unchecked().n as usize })
                .map(|s| s.split(|v| *v == i32::MIN + 1).next().unwrap())
                .count();

        ret.add_site(total_alleles);
    }

    ret
}

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    vcf: PathBuf,
}

fn main() {
    let options = Options::parse();

    let fname = options.vcf.file_name().unwrap().to_string_lossy();
    let chr_no = fname
        .strip_prefix("ALL.chr")
        .unwrap()
        .strip_suffix(".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")
        .unwrap()
        .to_owned();

    let path = Arc::from(options.vcf);

    let bcf = rust_htslib::bcf::IndexedReader::from_path(&path).expect("Error opening file.");
    let header = bcf.header().clone();

    let batch_size = 100_000;

    let contig_lengths = header
        .header_records()
        .into_iter()
        .filter_map(|rec| {
            if let HeaderRecord::Contig { key: _, values } = rec {
                let name = values.get("ID")?;
                let length = values.get("length")?.parse::<u64>().ok()?;
                let rid = header.name2rid(name.as_bytes()).ok()?;
                Some((name.clone(), (rid, length)))
            } else {
                None
            }
        })
        .collect::<HashMap<_, _>>();

    let n_workers = std::thread::available_parallelism().unwrap().get();
    let (tx, rx) = crossbeam_channel::unbounded();
    let (res_tx, res_rx) = crossbeam_channel::unbounded();

    let mut start = 0u64;
    let (rid, contig_len) = contig_lengths[&chr_no];
    while start < contig_len {
        let end = (start + batch_size).min(contig_len);
        tx.send(Job {
            rid,
            start,
            end: Some(end),
        })
        .expect("still alive");
        start = end;
    }

    let handles = (0..n_workers)
        .map(|_| {
            let path = path.clone();
            let rx = rx.clone();
            let res_tx = res_tx.clone();
            std::thread::spawn(move || {
                let mut reader = rust_htslib::bcf::IndexedReader::from_path(&path).unwrap();

                for batch in rx {
                    let r = process_job(&mut reader, batch);
                    res_tx.send(r).expect("still alive");
                }
            })
        })
        .collect::<Vec<_>>();

    drop(tx);
    drop(rx);
    drop(res_tx);

    for h in handles {
        h.join().expect("worker panicked");
    }

    let mut info = BasicInfo::default();
    for result in res_rx {
        info.combine(result);
    }

    println!(
        "{},{}",
        chr_no,
        info,
    );
}
