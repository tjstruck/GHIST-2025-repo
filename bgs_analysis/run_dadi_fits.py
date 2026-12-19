#!/usr/bin/env python
"""
Stage 4 of the background-selection demography pipeline: fit a demographic model
to each frequency spectrum with dadi.

One spectrum in, one `.opts` file out, holding a line per optimization restart:

    log-likelihood  <parameters...>  theta

The model follows the spectrum's dimensionality, matching how the released
analysis was done: a two-epoch model for the one-population Growth challenge and
a split-with-migration model for the two-population Split Migration challenge,
each wrapped for ancestral-state misidentification, fixed at 0 because simulated
ancestral states are known, and extrapolation.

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
import sys

import dadi
import nlopt

# Starting values, bounds and fixed values, by number of populations in the
# spectrum. The last parameter is misidentification, fixed at 0. Relative sizes
# stay above 1e-2, as dadi's guide suggests: below that, one evaluation of the
# model can take minutes.
SETTINGS = {
    1: dict(
        make=lambda: dadi.Demographics1D.two_epoch,
        header="# Log(likelihood)\tnu\tT\tmisid\ttheta",
        params=[1, 1e-1, 0],
        upper=[100, 10, 1],
        lower=[1e-2, 1e-5, 0],
        fixed=[None, None, 0],
    ),
    2: dict(
        make=lambda: dadi.Demographics2D.split_mig,
        header="# Log(likelihood)\tnu1\tnu2\tT\tm\tmisid\ttheta",
        params=[1, 1, 1e-1, 1, 0],
        upper=[100, 100, 10, 10, 1],
        lower=[1e-2, 1e-2, 1e-5, 1e-5, 0],
        fixed=[None, None, None, None, 0],
    ),
}
PTS_L = [70, 80, 100]


def out_name(sfs_path, out_dir):
    """SFS/sfs_<stem>.<class>.fs  ->  <out_dir>/<stem>.<class>.opts"""
    base = os.path.basename(sfs_path)
    if base.startswith("sfs_"):
        base = base[len("sfs_"):]
    return os.path.join(out_dir, base.replace(".fs", ".opts"))


def fit(sfs_path, out_dir, restarts):
    fs = dadi.Spectrum.from_file(sfs_path)
    npops = len(fs.sample_sizes)
    if npops not in SETTINGS:
        print("  unsupported dimensionality (" + str(npops) + "): " + sfs_path, file=sys.stderr)
        return
    cfg = SETTINGS[npops]

    demo = dadi.Numerics.make_extrap_func(
        dadi.Numerics.make_anc_state_misid_func(cfg["make"]())
    )

    path = out_name(sfs_path, out_dir)
    fresh = not os.path.exists(path)
    with open(path, "a") as handle:
        if fresh:
            handle.write("# dadi ran\n")
            handle.write(cfg["header"] + "\n")
        for _ in range(restarts):
            p0 = dadi.Misc.perturb_params(
                cfg["params"], fold=1,
                upper_bound=cfg["upper"], lower_bound=cfg["lower"],
            )
            popt, ll = dadi.Inference.opt(
                p0, fs, demo, PTS_L,
                upper_bound=cfg["upper"], lower_bound=cfg["lower"],
                fixed_params=cfg["fixed"],
                algorithm=nlopt.LN_BOBYQA, maxeval=400, verbose=0,
            )
            model_fs = demo(popt, fs.sample_sizes, PTS_L)
            theta = dadi.Inference.optimal_sfs_scaling(model_fs, fs)
            cells = ["{:.4f}".format(ll)]
            cells += ["{:.4f}".format(p) for p in popt]
            cells.append("{:.4f}".format(theta))
            handle.write("\t".join(cells) + "\n")
            handle.flush()
    print("  " + os.path.basename(path) + " (+" + str(restarts) + " restarts)")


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
        fit(path, args.out_dir, args.restarts)


if __name__ == "__main__":
    main()
