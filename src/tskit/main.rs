use chrono::prelude::*;
use clap::Parser;
use popgen::stats::{StatRepresentation, UnpolarisedSiteStat};

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    #[arg(short, long)]
    treefile: String,
}

fn read_treefile(treefile: &str) -> tskit::TreeSequence {
    tskit::TreeSequence::load(treefile).unwrap()
}

fn summarize_treeseq(ts: &tskit::TreeSequence) {
    println!("sequence_length {}", ts.tables().sequence_length());
    println!("num_trees {}", ts.num_trees());
    println!("num_samples {}", ts.num_samples());
    println!("num_sites {}", ts.sites().num_rows());
    println!("num_mutations {}", ts.mutations().num_rows());
}

fn get_site_counts_from_treefile(ts: &tskit::TreeSequence) -> popgen::SampleAlleleCounts {
    popgen::SampleAlleleCounts::try_from_tree_sequence(ts, ts.sample_nodes().iter().cloned(), None)
        .unwrap()
}

fn diversity(counts: &popgen::SampleAlleleCounts) -> popgen::stats::Diversity {
    popgen::stats::Diversity::try_from_iter_sites(counts.iter_population(0).unwrap()).unwrap()
}

fn main() {
    let options = Options::parse();
    let pre_load = Utc::now();
    let ts = read_treefile(&options.treefile);
    let post_load = Utc::now();
    let load_time = (post_load - pre_load).as_seconds_f64();
    summarize_treeseq(&ts);
    let pre_counts = Utc::now();
    let counts = get_site_counts_from_treefile(&ts);
    let post_counts = Utc::now();
    let diversity = diversity(&counts);
    let post_div = Utc::now();
    let count_time = (post_counts - pre_counts).as_seconds_f64();
    let diversity_time = (post_div - post_counts).as_seconds_f64();
    println!("load_time {load_time}");
    println!("count_time {count_time}");
    println!("diversity_time {diversity_time}");
    println!("diversity {}", diversity.as_raw());
}
