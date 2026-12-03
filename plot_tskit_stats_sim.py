import pandas
import matplotlib
import matplotlib.pyplot as plt
import seaborn as sns

font = {  # 'family': 'normal',
    # 'weight': 'bold',
    'size': 14}

matplotlib.rc('font', **font)
matplotlib.rcParams['figure.figsize'] = (8, 8)

sns.set_palette("colorblind", 2)


def plot_count_plus_diversity_time(raw_data, ofile):
    # Our raw data are odd because the rust
    # entries separate time to get counts from
    # time to calculate a stat given the counts.
    # To be comparable to tskit, we need to sum those times.
    tskit = raw_data[raw_data["software"] == "tskit"]
    rust = raw_data[raw_data["software"] == "rust"]
# NOTE: we will have to do this for every stat!
    total_div_time = rust[rust["statistic"] == "count_time"]["value"].values + \
        rust[rust["statistic"] == "diversity_time"]["value"].values

# Replace the values with the calculated sum
    rust.loc[rust["statistic"] == "diversity_time", "value"] = total_div_time

    data = pandas.concat([tskit, rust])

# plot total time to the "first stat", which is diversity in this case
    subset = data[data["statistic"] == "diversity_time"]

    subset.rename(
        columns={"software": "Software", "num_samples": "no. sample genomes"}, inplace=True)
    sns_plot = sns.lineplot(subset, hue="Software", x=data[data["statistic"] == "num_sites"]["value"].values,
                            y="value", style="no. sample genomes", markers=True, dashes=False, linewidth=3, markersize=10)
    # sns_plot.set(xscale="log")
    sns_plot.set(ylabel="Compute time (seconds)")
    sns_plot.set(xlabel="Number of sites")
    plt.savefig(ofile, dpi=300)
    plt.clf()


def plot_load_plus_count_plus_diversity_time(raw_data, ofile):
    # Our raw data are odd because the rust
    # entries separate time to get counts from
    # time to calculate a stat given the counts.
    # To be comparable to tskit, we need to sum those times.
    tskit = raw_data[raw_data["software"] == "tskit"]
    rust = raw_data[raw_data["software"] == "rust"]
# NOTE: we will have to do this for every stat!
    total_div_time_rust = rust[rust["statistic"] == "count_time"]["value"].values + \
        rust[rust["statistic"] == "diversity_time"]["value"].values + \
        rust[rust["statistic"] == "load_time"]["value"].values
    total_div_time_tskit = tskit[tskit["statistic"] == "diversity_time"]["value"].values + \
        tskit[tskit["statistic"] == "load_time"]["value"].values

# Replace the values with the calculated sum
    rust.loc[rust["statistic"] == "diversity_time",
             "value"] = total_div_time_rust
    tskit.loc[tskit["statistic"] == "diversity_time",
              "value"] = total_div_time_tskit

    data = pandas.concat([tskit, rust])

# plot total time to the "first stat", which is diversity in this case
    subset = data[data["statistic"] == "diversity_time"]

    subset.rename(
        columns={"software": "Software", "num_samples": "no. sample genomes"}, inplace=True)
    sns_plot = sns.lineplot(subset, hue="Software", x="sequence_length",
                            y="value", style="no. sample genomes", markers=True, linewidth=3, markersize=10)
    sns_plot.set(xscale="log")
    sns_plot.set(ylabel="Load plus compute time (seconds)")
    sns_plot.set(xlabel="Genome length (bp)")
    plt.savefig(ofile, dpi=300)

# clear the figure!
    plt.clf()


def summarize_rust_vs_tskit_diversity_values(raw_data):
    tskit = raw_data[raw_data["software"] == "tskit"]
    rust = raw_data[raw_data["software"] == "rust"]
    rdiv = rust[rust["statistic"] == "diversity"]["value"].values
    tdiv = tskit[tskit["statistic"] == "diversity"]["value"].values
    diff = rdiv - tdiv
    print(f"max diff = {diff.max()}")
    print(f"min diff = {diff.min()}")
    print(f"mean diff = {diff.mean()}")


raw_data = pandas.read_csv("tskit_sim_perf.txt", sep=" ")
plot_count_plus_diversity_time(raw_data, "tskit_sim_total_diversity_time.png")
plot_count_plus_diversity_time(raw_data, "tskit_sim_total_diversity_time.tiff")
plot_load_plus_count_plus_diversity_time(
    raw_data, "tskit_sim_total_diversity_time_plus_load.png")
plot_load_plus_count_plus_diversity_time(
    raw_data, "tskit_sim_total_diversity_time_plus_load.tiff")
summarize_rust_vs_tskit_diversity_values(raw_data)
raw_data = pandas.read_csv("tskit_unified_genomes_perf.txt", sep=" ")
plot_count_plus_diversity_time(
    raw_data, "tskit_unified_genomes_total_diversity_time.png")
plot_count_plus_diversity_time(
    raw_data, "tskit_unified_genomes_total_diversity_time.tiff")
plot_load_plus_count_plus_diversity_time(
    raw_data, "tskit_unified_genomes_total_diversity_time_plus_load.png")
plot_load_plus_count_plus_diversity_time(
    raw_data, "tskit_unified_genomes_total_diversity_time_plus_load.tiff")
summarize_rust_vs_tskit_diversity_values(raw_data)
