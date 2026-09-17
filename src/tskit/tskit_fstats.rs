use chrono::prelude::*;
use clap::Parser;

#[derive(Parser)]
#[command(version, about, long_about = None)]
struct Options {
    #[arg(short, long)]
    treefile: String,
}

fn read_treefile(treefile: &str) -> tskit::TreeSequence {
    tskit::TreeSequence::load(treefile).unwrap()
}

// This is not efficient, the timing is not
// part of the benchmark and it is the same
// (basic) logic that we do in the Python
// version.
fn setup_sample_sets(ts: &tskit::TreeSequence) -> Vec<Vec<tskit::NodeId>> {
    // Get the ids of all populations
    // that have sample nodes
    let mut pop_ids = vec![];
    for n in ts.node_iter() {
        if n.flags().is_sample() && pop_ids.iter().position(|p| p == n.population()).is_none() {
            assert!(!n.population().is_null());
            pop_ids.push(n.population())
        }
    }
    pop_ids.sort_unstable();
    let mut samples = vec![];
    for pop in pop_ids {
        samples.push(
            ts.node_iter()
                .filter(|n| n.flags().is_sample() && n.population() == pop)
                .map(|n| n.id())
                .collect::<Vec<_>>(),
        )
    }
    samples
}

fn get_site_counts_from_treefile(
    ts: &tskit::TreeSequence,
    sample_sets: &[Vec<tskit::NodeId>],
    indices: &[usize],
) -> popgen::SampleAlleleCounts {
    popgen::SampleAlleleCounts::try_multi_sample_set_from_tree_sequence(
        ts,
        indices
            .iter()
            .cloned()
            .map(|index| sample_sets[index].iter().cloned()),
        None,
    )
    .unwrap()
}

fn get_fstatistics(counts: &popgen::SampleAlleleCounts) -> popgen::stats::FStatistics {
    popgen::stats::FStatistics::try_from_populations(counts, |_: usize| Some(1.)).unwrap()
}

fn main() {
    let options = Options::parse();
    let pre_load = Utc::now();
    let ts = read_treefile(&options.treefile);
    let post_load = Utc::now();
    let load_time = (post_load - pre_load).as_seconds_f64();
    let sample_sets = setup_sample_sets(&ts);
    let pre_counts = Utc::now();

    // f2
    let counts = get_site_counts_from_treefile(&ts, &sample_sets, &[0, 1]);
    let post_counts = Utc::now();
    let f2_count_time = (post_counts - pre_counts).as_seconds_f64();

    let start = Utc::now();
    let fstats = get_fstatistics(&counts);
    let end = Utc::now();
    let f2_fstats_time = (end - start).as_seconds_f64();

    let start = Utc::now();
    let f2 = fstats.f2(0, 1).unwrap();
    let end = Utc::now();
    let f2_time = (end - start).as_seconds_f64();

    // f3
    let pre_counts = Utc::now();
    let counts = get_site_counts_from_treefile(&ts, &sample_sets, &[0, 1, 2]);
    let post_counts = Utc::now();
    let f3_count_time = (post_counts - pre_counts).as_seconds_f64();

    let start = Utc::now();
    let fstats = get_fstatistics(&counts);
    let end = Utc::now();
    let f3_fstats_time = (end - start).as_seconds_f64();
    let start = Utc::now();
    let f3 = fstats.f3(0, 1, 2).unwrap();
    let end = Utc::now();
    let f3_time = (end - start).as_seconds_f64();

    // f4
    let pre_counts = Utc::now();
    let counts = get_site_counts_from_treefile(&ts, &sample_sets, &[0, 1, 2, 3]);
    let post_counts = Utc::now();
    let f4_count_time = (post_counts - pre_counts).as_seconds_f64();

    let start = Utc::now();
    let fstats = get_fstatistics(&counts);
    let end = Utc::now();
    let f4_fstats_time = (end - start).as_seconds_f64();
    let start = Utc::now();
    let f4 = fstats.f4(0, 1, 2, 3).unwrap();
    let end = Utc::now();
    let f4_time = (end - start).as_seconds_f64();

    // software sequence_length num_samples stat_name stat_value time_type[load|count|compute] time num_trees num_sites num_mutations
    println!(
        "rust {} {} f2 {} load {} {} {} {}",
        ts.tables().sequence_length(),
        sample_sets[0].len(),
        f2,
        load_time,
        ts.num_trees().as_usize(),
        ts.sites().num_rows().as_usize(),
        ts.mutations().num_rows().as_usize()
    );
    println!(
        "rust {} {} f2 {} count {} {} {} {}",
        ts.tables().sequence_length(),
        sample_sets[0].len(),
        f2,
        f2_count_time,
        ts.num_trees().as_usize(),
        ts.sites().num_rows().as_usize(),
        ts.mutations().num_rows().as_usize()
    );
    println!(
        "rust {} {} f2 {} compute {} {} {} {}",
        ts.tables().sequence_length(),
        sample_sets[0].len(),
        f2,
        f2_time + f2_fstats_time,
        ts.num_trees().as_usize(),
        ts.sites().num_rows().as_usize(),
        ts.mutations().num_rows().as_usize()
    );
    println!(
        "rust {} {} f3 {} load {} {} {} {}",
        ts.tables().sequence_length(),
        sample_sets[0].len(),
        f3,
        load_time,
        ts.num_trees().as_usize(),
        ts.sites().num_rows().as_usize(),
        ts.mutations().num_rows().as_usize()
    );
    println!(
        "rust {} {} f3 {} count {} {} {} {}",
        ts.tables().sequence_length(),
        sample_sets[0].len(),
        f3,
        f3_count_time,
        ts.num_trees().as_usize(),
        ts.sites().num_rows().as_usize(),
        ts.mutations().num_rows().as_usize()
    );
    println!(
        "rust {} {} f3 {} compute {} {} {} {}",
        ts.tables().sequence_length(),
        sample_sets[0].len(),
        f3,
        f3_time + f3_fstats_time,
        ts.num_trees().as_usize(),
        ts.sites().num_rows().as_usize(),
        ts.mutations().num_rows().as_usize()
    );
    println!(
        "rust {} {} f4 {} load {} {} {} {}",
        ts.tables().sequence_length(),
        sample_sets[0].len(),
        f4,
        load_time,
        ts.num_trees().as_usize(),
        ts.sites().num_rows().as_usize(),
        ts.mutations().num_rows().as_usize()
    );
    println!(
        "rust {} {} f4 {} count {} {} {} {}",
        ts.tables().sequence_length(),
        sample_sets[0].len(),
        f4,
        f4_count_time,
        ts.num_trees().as_usize(),
        ts.sites().num_rows().as_usize(),
        ts.mutations().num_rows().as_usize()
    );
    println!(
        "rust {} {} f4 {} compute {} {} {} {}",
        ts.tables().sequence_length(),
        sample_sets[0].len(),
        f4,
        f4_time + f4_fstats_time,
        ts.num_trees().as_usize(),
        ts.sites().num_rows().as_usize(),
        ts.mutations().num_rows().as_usize()
    );
}
