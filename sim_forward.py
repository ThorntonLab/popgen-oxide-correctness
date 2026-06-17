import demes
import fwdpy11
import msprime
import random

model = """
time_units: generations
demes:
 - name: ancestor
   epochs:
    - start_size: 10000
      end_time: 0
"""

graph = demes.loads(model)
random.seed(42*666)

for genome_len in [1e4, 1e5, 1e6, 5e6, 1e7, 5e7, 1e8]:
    demog = fwdpy11.ForwardDemesGraph.from_demes(graph, 10)
    pdict = {
        'sregions': [],
        'nregions': [],
        'recregions': [fwdpy11.PoissonInterval(0, int(genome_len), 1.2e-8*genome_len, discrete=True)],
        'rates': (0., 0., None),
        'gvalue': [fwdpy11.Multiplicative(2.)],
        'demography': demog,
        'simlen': demog.final_generation
    }

    pop = fwdpy11.DiploidPopulation(10000, genome_len)

    params = fwdpy11.ModelParams(**pdict)

    rng_seed = random.randint(0, 42000000)
    rng = fwdpy11.GSLrng(rng_seed)

    print("simulate constant size...")
    fwdpy11.evolvets(rng, pop, params, 100)
    print("dump...")
    ts = pop.dump_tables_to_tskit(destructive=True)
    del pop
    print("mutate...")
    mut_seed = random.randint(0, 42000000)
    ts = msprime.sim_mutations(ts, rate=1.2e-8, random_seed=mut_seed)
    for num_samples in [100, 1000, 10000]:
        print("simplify...")
        ts_samples = ts.simplify(samples=[i for i in range(num_samples)])
        final_treefile = f"fwdpy11_output_len{
            int(genome_len)}_n{num_samples}.trees"
        ts_samples.dump(final_treefile)
