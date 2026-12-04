import matplotlib
import matplotlib.pyplot as plt
import polars as pl
import seaborn as sns
from matplotlib.ticker import FixedLocator, FixedFormatter

single = pl.read_csv("data/timing_single.csv", has_header=False,
                     new_columns=["program", "chr", "stat", "time_total_sec", "time_compute_sec"])
parallel = pl.read_csv("data/timing_parallel.csv", has_header=False,
                       new_columns=["program", "chr", "stat", "time_total_sec"]).with_columns(
    pl.lit(None).alias(
        "time_compute_sec"))

df = (pl.concat([
    single.select(["program", "chr", "stat", "time_total_sec", "time_compute_sec"]),
    parallel.select(["program", "chr", "stat", "time_total_sec", "time_compute_sec"])
], how="vertical_relaxed")).with_columns(
    pl.col("chr").str.extract(r"(genomes/ALL\.chr)?([0-9]+)(\.phase3)?.*", 2).cast(pl.Int64),
    pl.col("stat").str.extract(r"[A-Za-z(]*([0-9.]+)\)*", 1).cast(pl.Float64),
).sort(pl.col("chr"))

df = df.with_columns(
    pl.col("stat").std().over(pl.col("chr")).alias("stat_std"),
    pl.col("stat").mean().over(pl.col("chr")).alias("stat_mean")
).join(pl.read_csv("data/basic_info.csv", has_header=False, new_columns=["chr", "n_sites", "n_samples", "ploidy"]),
       on="chr")

df.write_csv("data/cleaned_reference.csv")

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

renames = pl.DataFrame({
    "program": [
        "allel_single",
        "noodles_single",
        "htslib_single",
        "sgkit_single",
        "zarr_single",
        "noodles_parallel",
        "sgkit_parallel",
        "htslib_parallel",
        "pg_gpu_parallel",
        "zarr_parallel",
    ],
    "program_new": [
        "scikit-allel (Python)",
        "noodles (Rust)",
        "htslib (Rust)",
        "sgkit (Python)",
        "Zarr-based (Rust)",
        "noodles (Rust)",
        "sgkit (Python)",
        "htslib (Rust)",
        "pg_gpu (Python)",
        "Zarr-based (Rust)",
    ],
})

palette_colors = sns.color_palette("colorblind").as_hex()

marker_cycle = ["o", "s", "^", "D", "v", "P", "X", "*", "<", ">"]
renames = renames.with_columns(
    pl.col("program")
    .str.replace("_parallel", "")
    .str.replace("_single", "")
    .alias("prog_base")
)

program_markers = dict(zip(renames["prog_base"], marker_cycle))
program_colors = dict(zip(
    renames["prog_base"],
    sns.color_palette("colorblind", len(renames["prog_base"]))
))


def plot_time(raw_data, include_cond, bin, bin_name, output_name, *, log_x=False):
    sub = raw_data.filter(
        include_cond
    ).join(
        renames, on="program"
    ).join(
        raw_data
        .group_by("program")
        .agg(
            pl.col("time_total_sec")
            .max()
            .alias("slowest")
        ), on="program"
    ).sort(pl.col("slowest"))

    for c in sub.columns:
        if c.endswith("_us"):
            # sub = sub.with_columns((pl.col(c) / 1_000_000).alias(c.removesuffix("_us") + "_sec"))
            pass

    sns_plot = sns.lineplot(
        sub,
        x="n_sites",
        y=f"time_{bin}_sec",
        hue="prog_base",
        style="prog_base",
        palette=program_colors,
        markers=program_markers,
        dashes=False,
        linewidth=3,
        markersize=10,
    )

    plt.xlim(left=10 ** 6)
    sns_plot.legend(title="Program")
    if log_x:
        sns_plot.set(xscale="log")
    sns_plot.set(ylabel=f"{bin_name} time (seconds)")
    sns_plot.set(xlabel="Number of sites")

    ticks = ["1e6", "2e6", "3e6", "4e6", "5e6", "6e6", "7e6"]
    sns_plot.xaxis.set_major_locator(FixedLocator(list(map(float, ticks))))
    sns_plot.xaxis.set_major_formatter(FixedFormatter(ticks))
    sns_plot.xaxis.set_minor_locator(plt.NullLocator())
    plt.savefig(output_name)
    plt.savefig(f"{output_name}.png", dpi=300)
    plt.savefig(f"{output_name}.tiff", dpi=300)

    plt.clf()

plot_time(df, pl.col("program").str.ends_with("_parallel").not_(), "total", "Total", "vcf_stats_single")
plot_time(df, pl.col("program").str.ends_with("_parallel"), "total", "Total", "vcf_stats_parallel")
plot_time(df, pl.col("time_compute_sec").is_not_null(), "compute", "Compute", "vcf_stats_compute")
