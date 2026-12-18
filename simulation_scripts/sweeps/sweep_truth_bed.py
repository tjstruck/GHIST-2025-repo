"""
Write the true sweep positions of one sweep simulation to `<input_dir>/bed`.

Everything below the argument parser is copied verbatim from lines 52-94 of
scripts/plot-diagnostics.py in nspope/sweep-sims-ghist (commit 35922da). That
script wrote the `bed` file for each released run and then made diagnostic
plots; only the bed-writing part is kept here, so SweepFinder and the plotting
packages are not needed. package.sh turns `bed` into the released sweeps.bed.

Usage (run_released_sweeps.sh does this for each released run):
    python sweep_truth_bed.py --input-dir <run directory> --chromosome-id 15
"""
import numpy as np
import argparse
import os
import yaml
import tszip

from stdpopsim import selection_coeff_from_mutation


parser = argparse.ArgumentParser(
    "Write the true sweep positions, parsed from the tree sequence, to "
    "<input_dir>/bed"
)
parser.add_argument(
    "--input-dir", type=str, required=True,
    help="Path to input directory, containing files `tsz` and `yml`",
)
parser.add_argument(
    "--chromosome-id", type=str, required=True,
    help="Chromosome name for BED",
)
args = parser.parse_args()


ts = tszip.load(os.path.join(args.input_dir, "tsz"))
pars = yaml.safe_load(open(os.path.join(args.input_dir, "yml")))
selection_coeff = np.array([selection_coeff_from_mutation(ts, m) for m in ts.mutations()])
positions = np.array([ts.sites_position[m.site] for m in ts.mutations()])
beneficial_mutations = selection_coeff > 0
mutations_time = ts.mutations_time.copy()


# parse out location of sweeps from top-level metadata
sweep_loci = []
for dfe in ts.metadata["stdpopsim"]["DFEs"]:
    if dfe["description"] == "Single site mutation":
        sweep_loci.append(dfe["intervals"][0][0])


# these don't have selection coefficients recorded by stdpopsim,
# so correct that here
if len(sweep_loci) > 0:
    assert len(sweep_loci) == len(pars["selection_coeff"])
    for x, s, t in zip(sweep_loci, pars["selection_coeff"], pars["sweep_onset_time"]):
        if np.any(positions == x):
            assert np.sum(positions == x) == 1
            selection_coeff[positions == x] = s
            beneficial_mutations[positions == x] = True
            mutations_time[positions == x] = t
        else:
            positions = np.append(positions, x)
            selection_coeff = np.append(selection_coeff, s)
            beneficial_mutations = np.append(beneficial_mutations, True)
            mutations_time = np.append(mutations_time, t)


# parse out location of sweeps from mutation selection coefficients
sweep_loci = positions[beneficial_mutations]
sweep_coeff = selection_coeff[beneficial_mutations]
sweep_time = mutations_time[beneficial_mutations]


# write sweep info to bed
bedfile = open(os.path.join(args.input_dir, "bed"), "w")
for l, s, t in zip(sweep_loci, sweep_coeff, sweep_time):
    bedfile.write(f"{args.chromosome_id}\t{int(l)}\t{int(l) + 1}\tage={int(t)};s={s};\n")
bedfile.close()
