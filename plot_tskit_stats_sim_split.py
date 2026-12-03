import pandas
import matplotlib
import matplotlib.pyplot as plt
import seaborn as sns

font = {  # 'family': 'normal',
    # 'weight': 'bold',
    'size': 14}

matplotlib.rc('font', **font)
matplotlib.rcParams['figure.figsize'] = (8, 16)

sns.set_palette("colorblind", 2)

statistics = ["f2", "f3", "f4"]

raw_data = pandas.read_csv("tskit_sim_split_perf.txt", sep=" ")

total_time = raw_data.groupby(
    ["software", "sequence_length", "stat_name", "num_sites"], as_index=False).agg({"time": "sum"})

print(total_time)
# sns_plot = sns.lineplot(total_time, hue="software", x="sequence_length",
#                        y="time", markers=True, style="stat_name")
# plt.savefig("test.png")
g = sns.FacetGrid(total_time, col="stat_name", height=6)
g.map(sns.lineplot, "sequence_length", "time",
      hue="software", style="software", data=total_time, linewidth=3, markers=True, markersize=10, dashes=False)
g.add_legend()
g.set_axis_labels("Sequence length (bp)", "Load plus compute time (seconds)")
titlelist = ["f2", "f3", "f4"]
for idx, ax in enumerate(g.axes.flat):
    ax.set_title(titlelist[idx])
g.tight_layout()
plt.savefig("tskit_sim_split_perf.png", dpi=300)
plt.savefig("tskit_sim_split_perf.tiff", dpi=300)

# Now, we drop load_time so that we just plot compute time
compute_time = raw_data[raw_data["time_type"] != "load"].groupby(
    ["software", "sequence_length", "stat_name", "num_sites"], as_index=False).agg({"time": "sum"})
print(compute_time)

g = sns.FacetGrid(compute_time, col="stat_name", height=6)
g.map(sns.lineplot, "sequence_length", "time",
      hue="software", style="software", data=compute_time, linewidth=3, markers=True, markersize=10, dashes=False)
g.add_legend()
g.set_axis_labels("Sequence length (bp)", "Compute time (seconds)")
titlelist = ["f2", "f3", "f4"]
for idx, ax in enumerate(g.axes.flat):
    ax.set_title(titlelist[idx])
g.tight_layout()
plt.savefig("tskit_sim_split_perf_compute.png", dpi=300)
plt.savefig("tskit_sim_split_perf_compute.tiff", dpi=300)
