use chrono::prelude::*;
use clap::Parser;
use popgen::stats::GlobalStatistic;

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
    println!("Summary of tree sequence:");
    println!("\t{} trees", ts.num_trees());
    println!("\t{} samples", ts.num_samples());
    println!("\t{} sites", ts.sites().num_rows());
    println!("\t{} mutations", ts.mutations().num_rows());
}

fn get_site_counts_from_treefile(ts: &tskit::TreeSequence) -> popgen::MultiSiteCounts {
    popgen::MultiSiteCounts::try_from_tree_sequence(ts, ts.sample_nodes().iter().cloned(), None)
        .unwrap()
}

fn diversity(counts: &popgen::MultiSiteCounts) -> popgen::stats::GlobalPi {
    popgen::stats::GlobalPi::try_from_iter_sites(counts.iter()).unwrap()
}

fn main() {
    let options = Options::parse();
    let pre_load = Utc::now();
    let ts = read_treefile(&options.treefile);
    let post_load = Utc::now();
    println!("I/O time: {}", post_load - pre_load);
    summarize_treeseq(&ts);
    let pre_counts = Utc::now();
    let counts = get_site_counts_from_treefile(&ts);
    let post_counts = Utc::now();
    let diversity = diversity(&counts);
    let post_div = Utc::now();
    println!("Time to obtain site counts: {}", post_counts - pre_counts);
    println!("{diversity:?} {}", post_div - post_counts);
}
