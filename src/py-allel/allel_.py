import allel

now = time.time()
vcf = allel.read_vcf("ALL.chr18.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz")

print(time.time() - now)
now = time.time()

gt = allel.GenotypeArray(vcf['calldata/GT'])
ac = gt.count_alleles()
print(allel.mean_pairwise_difference(ac).sum())

print(time.time() - now)
now = time.time()
