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
    let ts = read_treefile(&options.treefile);
    summarize_treeseq(&ts);
    let counts = get_site_counts_from_treefile(&ts);
    let diversity = diversity(&counts);
    println!("{diversity:?}")
}
