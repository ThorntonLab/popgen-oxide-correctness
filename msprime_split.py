import random

import demes
import msprime

graph = demes.load("msprime_model.yml")

random.seed(42*666)

for genome_len in [1e4, 1e5, 1e6, 5e6, 1e7, 5e7, 1e8]:
    demog = msprime.Demography.from_demes(graph)
    rng_seed = random.randint(0, 42000000)
    ts = msprime.sim_ancestry(
        samples=[
            msprime.SampleSet(population=1, num_samples=2500),
            msprime.SampleSet(population=2, num_samples=2500),
            msprime.SampleSet(population=3, num_samples=2500),
            msprime.SampleSet(population=4, num_samples=2500)
        ],
        demography=demog,
        sequence_length=genome_len,
        recombination_rate=1.2e-8, discrete_genome=True,
        random_seed=rng_seed)
    rng_seed = random.randint(0, 42000000)
    # NOTE: tskit.TreeSequence.f2 (and f3/f4) disagree with our calculations
    # when data include sites with more than 2 alleles.
    # Ultimately this is due to https://github.com/tskit-dev/tskit/issues/2919.
    ts = msprime.sim_mutations(
        ts, random_seed=rng_seed, rate=1.2e-8, discrete_genome=False)
    num_samples = 2500
    final_treefile = f"msprime_split_output/msprime_multi_deme_output_len{
        int(genome_len)}_n{num_samples}.trees"
    ts.dump(final_treefile)
