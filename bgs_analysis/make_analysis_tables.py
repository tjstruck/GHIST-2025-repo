#!/usr/bin/env python
"""
Stage 5 of the background-selection demography pipeline: collect the dadi fits
into one analysis table per demographic model.

Reads the `.opts` files written by run_dadi_fits.py and writes
`analysis/table_<model>.tsv`, one row per class of sites plus a truth row. The
RRMSE table in the paper is taken from these.

The score is the relative root mean square error used to score competitor
submissions, defined identically in `scoring_scripts/scoring_yaml.py`:

    RRMSE = sqrt( sum_i ( (true_i - pred_i) / true_i )^2 )

Truth entries equal to zero (the misid term) are skipped. For each spectrum the
script also prints how many restarts came within one log-likelihood unit of the
best. If few did, the fit has not converged and its RRMSE should not be used.

Usage
-----
    python make_analysis_tables.py --infer-dir <dir> --out-dir analysis
"""

import argparse
import os
import sys

import numpy as np

def growth_truth(n_anc, n_now, t):
    """Simulated Growth model in dadi units: nu, T in 2*N_anc generations, misid."""
    return [n_now / n_anc, t / (2 * n_anc), 0]


def split_truth(n_afr, n_eur, t, m):
    """Simulated Split Migration model in dadi units, relative to the African size."""
    return [1, n_eur / n_afr, t / (2 * n_afr), 2 * n_afr * m, 0]


# Sizes, generations and migration rates of the released simulations, as in
# simulation_scripts/demography/ghist_models/dromel_2025.py. They are converted
# here rather than typed in as rounded dadi values, which shifted the RRMSE.
MODELS = {
    "AfricanGrowth_testing_10kPop": dict(params=["nu", "T"], scale="1",
                                         truth=growth_truth(11527, 21234.2124, 2013.53)),
    "AfricanGrowth_final_10kPop":   dict(params=["nu", "T"], scale="1",
                                         truth=growth_truth(9731, 24548.86, 1532.3345)),
    "SplitMig_testing_20kPop":      dict(params=["nu1", "nu2", "T", "m"], scale="0.5",
                                         truth=split_truth(17143.89, 25356.231, 4221.876, 2.458e-5)),
    "SplitMig_final_20kPop":        dict(params=["nu1", "nu2", "T", "m"], scale="0.5",
                                         truth=split_truth(15976.21, 22372.345, 4121.876, 5.239e-5)),
}

# DFE of the released runs, and the matched replicate with the DFE removed.
SHAPE, DFE_SCALE = "0.21", "0.00328"
CLASSES = [
    ("nodfe",      f"shape_0-scale_0.nodfe"),
    ("nonsyn",     f"shape_{SHAPE}-scale_{DFE_SCALE}.nonsyn"),
    ("syn",        f"shape_{SHAPE}-scale_{DFE_SCALE}.syn"),
    ("intronic",   f"shape_{SHAPE}-scale_{DFE_SCALE}.intronic"),
    ("intergenic", f"shape_{SHAPE}-scale_{DFE_SCALE}.intergenic"),
]


def relative_root_mean_squared_error(true, pred):
    true, pred = np.asarray(true, float), np.asarray(pred, float)
    keep = true != 0
    return float(np.sqrt(np.sum(np.square((true[keep] - pred[keep]) / true[keep]))))


def best_fit(path):
    """Highest-likelihood run in a .opts file: (log-likelihood, params, theta, restarts
    within one log-likelihood unit of it, restarts)."""
    rows = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            try:
                rows.append([float(x) for x in line.split()])
            except ValueError:
                continue
    if not rows:
        return None
    best = max(rows, key=lambda r: r[0])
    near = sum(best[0] - r[0] <= 1 for r in rows)
    return best[0], best[1:-1], best[-1], near, len(rows)


def build(model, spec, infer_dir):
    params, truth, scale = spec["params"], spec["truth"], spec["scale"]
    header = (["model", "recombination_scale", "shape", "scale", "variant_type",
               "log_likelihood"] + params + ["RRMSE"]
              + [f"{p}_abs_delta" for p in params] + ["misid", "theta"])
    nan = "nan"
    rows = [[model, nan, nan, nan, "truth", nan] + [f"{v:.4f}" for v in truth[:-1]]
            + [nan] + [nan] * len(params) + [str(truth[-1]), nan]]

    for label, tag in CLASSES:
        path = os.path.join(infer_dir, f"{model}-1xScale-recombScale_{scale}-{tag}.opts")
        if not os.path.exists(path):
            print(f"  missing: {os.path.basename(path)}", file=sys.stderr)
            continue
        fit = best_fit(path)
        if fit is None:
            print(f"  empty:   {os.path.basename(path)}", file=sys.stderr)
            continue
        ll, popt, theta, near, total = fit
        print(f"  {label:<10s} {near} of {total} restarts within 1 log-likelihood unit of the best")
        if len(popt) != len(truth):
            print(f"  skipped: {os.path.basename(path)} has {len(popt)} parameters, "
                  f"expected {len(truth)}", file=sys.stderr)
            continue
        rrmse = relative_root_mean_squared_error(truth, popt)
        deltas = [abs(t - p) for t, p in zip(truth[:-1], popt[:-1])]
        rows.append([model, scale, SHAPE, DFE_SCALE, label, f"{ll:.4f}"]
                    + [f"{v:.4f}" for v in popt[:-1]] + [f"{rrmse:.4f}"]
                    + [f"{d:.4f}" for d in deltas] + [f"{popt[-1]:.4f}", f"{theta:.4f}"])
    return header, rows


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    default_infer = os.path.join(here, "infer_fids")
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--infer-dir", default=default_infer,
                    help="directory of .opts files from run_dadi_fits.py (default: %(default)s)")
    ap.add_argument("--out-dir", default=os.path.join(here, "analysis"),
                    help="where to write table_<model>.tsv (default: %(default)s)")
    args = ap.parse_args()

    if not os.path.isdir(args.infer_dir):
        ap.error(f"no such directory: {args.infer_dir}")
    os.makedirs(args.out_dir, exist_ok=True)

    for model, spec in MODELS.items():
        print(f"{model} (recombination map scaling {spec['scale']})")
        header, rows = build(model, spec, args.infer_dir)
        out = os.path.join(args.out_dir, f"table_{model}.tsv")
        with open(out, "w") as fh:
            fh.write("\t".join(header) + "\n")
            for row in rows:
                fh.write("\t".join(row) + "\n")
        print(f"  wrote {out} ({len(rows) - 1} fits)")


if __name__ == "__main__":
    main()
