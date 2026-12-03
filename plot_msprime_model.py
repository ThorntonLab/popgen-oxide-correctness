import demes
import demesdraw

import matplotlib.pyplot as plt

graph = demes.load("msprime_model.yml")
fig = demesdraw.tubes(graph)
plt.savefig("msprime_model.png", dpi=300)
plt.savefig("msprime_model.tiff", dpi=300)
