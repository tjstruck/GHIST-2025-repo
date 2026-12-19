#!/usr/bin/env python
"""
Stage 4 of the background-selection demography pipeline: fit a demographic model
to each frequency spectrum with dadi-cli.

Each run writes one `<spectrum>.InferDM.opts.<N>` file, holding a line per
optimization restart:

    log-likelihood  <parameters...>  theta

The model follows the spectrum's dimensionality, matching how the released
analysis was done: a two-epoch model for the one-population Growth challenge and
a split-with-migration model for the two-population Split Migration challenge.
Neither has an ancestral-state misidentification parameter (`--nomisid`), because
simulated ancestral states are known.

`make_analysis_tables.py` reads these, taking the highest-likelihood restart as
the fit for each spectrum.

Usage
-----
    python run_dadi_fits.py --all
    python run_dadi_fits.py --index $SLURM_ARRAY_TASK_ID   # one spectrum
    python run_dadi_fits.py --all --restarts 20            # quicker, coarser
"""

import argparse
import glob
import os
import subprocess
import sys

import dadi

# Model, starting values and bounds, by number of populations in the spectrum.
# Relative sizes stay above 1e-2, as dadi's guide suggests: below that, one
# evaluation of the model can take minutes.
SETTINGS = {
    1: dict(
        model="two_epoch",  # nu, T
        params=[1, 1e-1],
        upper=[100, 10],
        lower=[1e-2, 1e-5],
    ),
    2: dict(
        model="split_mig",  # nu1, nu2, T, m
        params=[1, 1, 1e-1, 1],
        upper=[100, 100, 10, 10],
        lower=[1e-2, 1e-2, 1e-5, 1e-5],
    ),
}
GRIDS = [70, 80, 100]


def out_prefix(sfs_path, out_dir):
    """SFS/sfs_<stem>.<class>.fs  ->  <out_dir>/<stem>.<class>"""
    base = os.path.basename(sfs_path)
    if base.startswith("sfs_"):
        base = base[len("sfs_"):]
    return os.path.join(out_dir, base[:-len(".fs")])


def fit(sfs_path, out_dir, restarts, cpus):
    npops = len(dadi.Spectrum.from_file(sfs_path).sample_sizes)
    if npops not in SETTINGS:
        print("  unsupported dimensionality (" + str(npops) + "): " + sfs_path, file=sys.stderr)
        return
    cfg = SETTINGS[npops]
    prefix = out_prefix(sfs_path, out_dir)
    cmd = ["dadi-cli", "InferDM", "--fs", sfs_path, "--model", cfg["model"], "--nomisid",
           "--p0", *cfg["params"], "--ubounds", *cfg["upper"], "--lbounds", *cfg["lower"],
           "--grids", *GRIDS, "--maxeval", 400,
           "--optimizations", restarts, "--cpus", cpus, "--output-prefix", prefix]
    subprocess.run([str(c) for c in cmd], check=True)
    print("  " + os.path.basename(prefix) + " (+" + str(restarts) + " restarts)")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sfs-dir", default=os.path.join(here, "SFS"),
                    help="directory of .fs spectra (default: %(default)s)")
    ap.add_argument("--out-dir", default=os.path.join(here, "infer_fids"),
                    help="where to write .opts files (default: %(default)s)")
    ap.add_argument("--restarts", type=int, default=100,
                    help="optimization restarts per spectrum (default: %(default)s)")
    ap.add_argument("--cpus", type=int, default=os.cpu_count(),
                    help="processes for dadi-cli (default: all, %(default)s)")
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--all", action="store_true", help="fit every spectrum")
    group.add_argument("--index", type=int, help="fit one spectrum by index")
    args = ap.parse_args()

    # sorted() matters: --index selects from this list, so the mapping from a
    # SLURM array id to a spectrum must not depend on filesystem order.
    spectra = sorted(glob.glob(os.path.join(args.sfs_dir, "sfs_*.fs")))
    if not spectra:
        ap.error("no spectra under " + args.sfs_dir)
    os.makedirs(args.out_dir, exist_ok=True)

    chosen = spectra if args.all else [spectra[args.index % len(spectra)]]
    for path in chosen:
        print(os.path.basename(path))
        fit(path, args.out_dir, args.restarts, args.cpus)


if __name__ == "__main__":
    main()
