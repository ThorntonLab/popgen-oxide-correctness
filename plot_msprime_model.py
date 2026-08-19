import demes
import demesdraw

import matplotlib.pyplot as plt

graph = demes.load("msprime_model.yml")
fig = demesdraw.tubes(graph)
plt.savefig("msprime_model.png")
