import allel, os
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import stdpopsim

chrom = "chr15"

species = stdpopsim.get_species("HomSap")

# Chrom length
chrom_len = species.get_contig(chrom).coordinates[-1]

# HapMap Phase II, lifted to GRCh38
genetic_map = species.get_genetic_map("HapMapII_GRCh38")
recomb_map = genetic_map.get_chromosome_map(chrom)

positions = recomb_map.position
rates = recomb_map.rate
rates = np.array(rates)
rates[0] = 0

# 100 kb bins shared by both recombination rate and exon density
bin_size = 100_000
bins = np.arange(0, chrom_len + bin_size, bin_size)

# Length-weighted mean recombination rate per 100 kb bin
interval_starts = positions[:-1]
interval_ends   = positions[1:]

rate_binned = np.zeros(len(bins) - 1)
for i in range(len(bins) - 1):
    bin_lo, bin_hi = bins[i], bins[i + 1]
    overlap_lo = np.maximum(interval_starts, bin_lo)
    overlap_hi = np.minimum(interval_ends,   bin_hi)
    lengths = np.maximum(overlap_hi - overlap_lo, 0)
    total = lengths.sum()
    if total > 0:
        rate_binned[i] = np.dot(lengths, rates) / total

# Exon count per 100 kb bin
exons = species.get_annotations("ensembl_havana_104_exons")
exon_intervals = exons.get_chromosome_annotations(chrom)

exon_density = np.zeros(len(bins) - 1)
for start, end in zip(exon_intervals[:,0], exon_intervals[:,1]):
    bin_start = start // bin_size
    bin_end = end // bin_size
    exon_density[bin_start:bin_end + 1] += 1


os.makedirs("results/paper/", exist_ok=True)

chal_type2chrom = {
    'testing':'21',
    'final':'15'
}

for chal_deets in [('multi_sweep_bgs', 'chal9', 'final'), ('multi_sweep', 'chal8', 'final')]:#, ('multi_sweep', 'chal8', 'testing')]:
    chal, chal_num, chal_type = chal_deets
    chrom = chal_type2chrom[chal_type]
    # Truth file as named on Synapse; only the Multiple Sweep final one ends in .sweeps.bed
    truth_fi = f"data/groundtruth/GHIST_2025_{chal}_{chal_type}_goldstandard.bed"
    if chal == 'multi_sweep' and chal_type == 'final':
        truth_fi = truth_fi.replace('.bed', '.sweeps.bed')
    # In a BED, the start is the equivalent of 0-based position for SNPs
    sweeps = [int(ele.split('\t')[1])+1 for ele in open(truth_fi).readlines()]

    os.makedirs(f"results/paper/", exist_ok=True)

    for i in list(range(len(sweeps)-1,0,-1)):
        print(f"sweeps distance:",sweeps[i] - sweeps[i-1])

    # Path to VCF
    if "_bgs" in chal:
        vcf_fi = f"data/vcf/GHIST_2025_multisweep.growth_bg.{chrom}.{chal_type}.vcf.gz"
    else:
        vcf_fi = f"data/vcf/GHIST_2025_multisweep.{chrom}.{chal_type}.vcf.gz"

    callset = allel.read_vcf(
        vcf_fi,
        fields=["samples", "variants/CHROM", "variants/POS", "calldata/GT"],
        alt_number=1
    )

    samples = np.array(callset["samples"])
    chrom = np.array(callset["variants/CHROM"])
    pos   = np.array(callset["variants/POS"])
    gt    = allel.GenotypeArray(callset["calldata/GT"])

    ac = gt.count_alleles()
    gn = gt.to_n_alt()
    haps = gt.to_haplotypes()

    # Define windows (e.g., 10 kb)
    win_size = 10_000
    chrom_len = pos.max()
    win_starts = np.arange(1, chrom_len, win_size)
    win_ends = win_starts + win_size

    loc = allel.SortedIndex(pos)

    # Nucleotide diversity (π)
    pi, pi_windows, n_bases, counts = allel.windowed_diversity(pos, ac, size=win_size)

    # Plot
    # Chal8 shows the chromosome maps (exon density, recombination rate) above pi.
    # Chal9 is simulated on the same chromosome, so it shows pi only.
    if chal_num == 'chal8':
        fig, axs = plt.subplots(3, 1, figsize=(6, 4.5), sharex=True)
        ax_exon, ax_recomb, ax_pi = axs

        # exon density (100 kb), Ensembl-Havana 104
        ax_exon.plot(bins[:-1], exon_density, lw=0.8, color="black")
        ax_exon.set_ylabel("Exons\n(100 kb bins)")

        # binned recombination rate (100 kb)
        ax_recomb.plot(bins[:-1], rate_binned * 1e8, lw=0.8)
        ax_recomb.set_ylabel("Recombination rate\n(cM/Mb, 100 kb bins)")

        # Add figure panel labeling
        for ax, label in zip(axs, ["A", "B", "C"]):
            ax.text(
                -0.175, 1.15, label,          # adjust -0.12 to taste
                transform=ax.transAxes,
                fontsize=12, #fontweight="bold",
                va="top", ha="left"
            )
    else:
        fig, ax_pi = plt.subplots(1, 1, figsize=(6, 2))
        axs = [ax_pi]

    ax_pi.set_xlim(exon_intervals[0, 0]-5_000_000, exon_intervals[-1, 1]+5_000_000)
    ax_pi.plot(pi_windows.mean(axis=1), pi, lw=1)
    ax_pi.set_ylabel("π (diversity)")
    ax_pi.set_xlabel(f"Position on simulated human chromosome {chrom[0]} (bp)")

    # Plot true sweeps
    for ax in axs:
        for sweep in sweeps:
            ax.axvline(sweep, color="black", linestyle="--")
    plt.tight_layout()

    # Get submission intervals
    fid = open(f"data/final_submissions/{chal}/{chal}_srong.bed")
    intervals = [(int(line.split()[1]), int(line.split()[2])) for line in fid if line.strip()]
    fid.close()

    if chal_type != 'testing':
        for left, right in intervals:
            ax_pi.axvspan(left, right, color='green', alpha=0.3)
    if chal_type == 'testing':
        plt.savefig(f"results/paper/2025_{chal_num}_{chal_type}.pdf", dpi=150)
    else:
        plt.savefig(f"results/paper/2025_{chal_num}.pdf", dpi=150)
    plt.show()



