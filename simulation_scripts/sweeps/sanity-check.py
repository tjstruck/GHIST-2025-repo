"""
Make sure that all variants are segregating
"""

import numpy as np
import allel
import sys

vcf = allel.read_vcf(sys.argv[1])
pos = vcf['variants/POS']
geno = allel.GenotypeArray(vcf["calldata/GT"])
counts = geno.count_alleles()

mask = np.loadtxt(sys.argv[2], usecols=[1,2], dtype=int)
bitmask = np.full(mask[1], False)
bitmask[mask[0]:mask[1]] = True

assert np.all(bitmask[pos - 1])

chrom = vcf['variants/CHROM'][0]
nonsegregating = pos[~counts.is_segregating()]
for p in nonsegregating:
    print(f"{chrom}\t{int(p-1)}\t{int(p)}")
