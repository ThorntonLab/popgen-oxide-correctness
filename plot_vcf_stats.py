import matplotlib
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter
import polars as pl
import seaborn as sns

df = pl.read_csv("data/timing.csv", has_header=False, new_columns=["program", "chr", "stat", "time_ms"]).with_columns(
    pl.col("chr").str.extract(r"(genomes/ALL\.chr)?([0-9]+)(\.phase3)?.*", 2).cast(pl.Int64),
    pl.col("stat").str.extract(r"[A-Za-z(]*([0-9.]+)\)*", 1).cast(pl.Float64)
).sort(pl.col("chr"))
df = df.with_columns(
    pl.col("stat").std().over(pl.col("chr")).alias("stat_std"),
    pl.col("stat").mean().over(pl.col("chr")).alias("stat_mean")
).join(pl.read_csv("data/basic_info.csv", has_header=False, new_columns=["chr", "n_sites", "n_variants"]), on="chr")

print(df)

varies_too_much = df.filter((pl.col("stat_std") / pl.col("stat_mean")).gt(0.001))

if not varies_too_much.is_empty():
    print("some stats vary too much (standard error of more than 0.001)!")
    print(varies_too_much)

font = {  # 'family': 'normal',
    # 'weight': 'bold',
    'size': 14}

matplotlib.rc('font', **font)
matplotlib.rcParams['figure.figsize'] = (8, 8)

sns.set_palette("Set2_r", 2)


def plot_count_plus_diversity_time(raw_data, ofile):
    renames = pl.DataFrame({"program": ["allel_", "noodles_single", "htslib_single", "sgkit_", "from_zarr"],
                            "program_new": ["scikit-allel", "noodles (Rust)", "htslib-rust", "sgkit", "Zarr-based (Rust)"],
                            "legend_order": [0, 1, 2, 3, 4]}
                           )
    sub = raw_data.filter(
        pl.col("program").is_in(["noodles_parallel", "htslib_parallel"]).not_()
    ).join(
        renames, on="program"
    ).with_columns(
        (pl.col("time_ms") / 1000).alias("time_sec")
    ).sort(pl.col("legend_order"))

    sns_plot = sns.lineplot(sub, hue="program_new", x="n_variants",
                            y="time_sec", style="program_new", markers=True, dashes=False, linewidth=3,
                            markersize=10)

    sns_plot.legend(title="Program")
    sns_plot.set(xscale="log")
    sns_plot.set(ylabel="Calculation time (seconds)")
    sns_plot.set(xlabel="Number of variants")

    # sns_plot.xaxis.set_major_locator(FixedLocator(df["n_variants"].unique()))
    # sns_plot.xaxis.set_major_formatter(FixedFormatter(list(map(str, range(22, 0 ,-1)))))
    # sns_plot.xaxis.set_minor_locator(plt.NullLocator())
    plt.savefig(ofile)
    plt.clf()


plot_count_plus_diversity_time(df, "vcf_stats.png")
