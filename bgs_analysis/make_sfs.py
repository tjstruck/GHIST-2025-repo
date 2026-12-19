#!/usr/bin/env python
"""
Stage 3 of the background-selection demography pipeline: build dadi frequency
spectra from the annotated VCFs.

For each simulation run directory this concatenates the four chromosome arms,
splits the result by the Variant_type annotation, and writes one spectrum per
class into SFS/. Runs with no DFE (their directory name contains
"-shape_0-scale_0-") yield a single spectrum over all sites, labelled `nodfe`,
which is the matched control the treatment runs are compared against.

Output names match what the fitting stage expects:

    SFS/sfs_<model>-<scaling>-<recombScale_r>-<shape_s>-<scale_ss>.<class>.fs

Projections default to the full sample size read from the population file, which
reproduces the 64 used for Growth and the 24 and 46 used for Split Migration.

Requires bcftools on PATH.

Usage
-----
    python make_sfs.py --all
    python make_sfs.py --index 3          # one run, e.g. from a SLURM array
"""

import argparse
import glob
import os
import subprocess
import sys

import dadi

# Variant_type values written by processing_scripts/bgs_annoPipeLine_python.py.
# Intronic includes UTRs: it means inside a transcript but outside the CDS.
CLASSES = ["Syn", "Intergenic", "Intronic", "Nonsyn"]
ARMS = ["2L", "2R", "3L", "3R"]


def run(cmd):
    subprocess.run(cmd, shell=True, check=True)


def parse_run_dir(name):
    """GHIST_2025-<model>-<shape>-<scale>-<recomb>-<scaling> -> its parts."""
    parts = name.split("-")
    if len(parts) == 6:
        _, model, shape, scale, recomb, scaling = parts
    elif len(parts) == 7:  # a recomb value that itself contains a hyphen, e.g. 3e-09
        _, model, shape, scale, recomb1, recomb2, scaling = parts
        recomb = recomb1 + "-" + recomb2
    else:
        raise ValueError("unexpected run directory name: " + name)
    return model, shape, scale, recomb, scaling


def population_file(model, popfile_dir):
    name = "popfile.txt" if "AfricanGrowth" in model else "SplitMig.popfile.txt"
    return os.path.join(popfile_dir, name)


def projections(popfile):
    """Full sample size per population, in the order the populations appear."""
    order, counts = [], {}
    with open(popfile) as handle:
        for line in handle:
            if not line.strip():
                continue
            pop = line.split()[1]
            if pop not in counts:
                order.append(pop)
                counts[pop] = 0
            counts[pop] += 1
    return order, [2 * counts[p] for p in order]


def build(run_dir, out_dir, popfile_dir):
    name = os.path.basename(run_dir.rstrip("/"))
    model, shape, scale, recomb, scaling = parse_run_dir(name)
    # Run folders end in "1xNe", but the committed fits and make_analysis_tables.py
    # use the label "1xScale".
    stem = "-".join([model, scaling.replace("xNe", "xScale"), recomb, shape, scale])
    is_control = "-shape_0-scale_0-" in name + "-"

    anno = sorted(glob.glob(os.path.join(run_dir, "*." + ARMS[-1] + ".*.anno.vcf")))
    if not anno:
        print("  no annotated VCFs in " + run_dir, file=sys.stderr)
        return
    template = anno[0]

    suffix = ".noDFE.vcf" if is_control else ".vcf"
    concat = template.replace(ARMS[-1] + ".", "").replace(".anno.vcf", suffix)
    if not os.path.exists(concat):
        arms = [template.replace(ARMS[-1], arm) for arm in ARMS]
        missing = [a for a in arms if not os.path.exists(a)]
        if missing:
            print("  missing arms, skipping: " + ", ".join(missing), file=sys.stderr)
            return
        run("bcftools concat " + " ".join(arms) + " -o " + concat)

    popfile = population_file(model, popfile_dir)
    pop_ids, proj = projections(popfile)

    wanted = [("noDFE", concat)] if is_control else [
        (cls, concat.replace(".vcf", "." + cls.lower() + ".vcf")) for cls in CLASSES
    ]

    for cls, vcf in wanted:
        out = os.path.join(out_dir, "sfs_" + stem + "." + cls.lower() + ".fs")
        if os.path.exists(out):
            print("  exists, skipping: " + os.path.basename(out))
            continue
        if cls != "noDFE":
            # Select this class by its Variant_type annotation, keeping the header.
            run('grep ^"#" ' + concat + " > " + vcf)
            run('grep "=' + cls + '" ' + concat + " >> " + vcf + " || true")
        dd = dadi.Misc.make_data_dict_vcf(vcf, popfile)
        dadi.Spectrum.from_data_dict(dd, pop_ids, proj).to_file(out)
        print("  wrote " + os.path.basename(out))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sim-dir", default=os.environ.get("GHIST_SIM_DIR", "simulation_files"),
                    help="directory holding the GHIST_2025-* run directories (default: %(default)s)")
    ap.add_argument("--out-dir", default=os.path.join(here, "SFS"),
                    help="where to write the spectra (default: %(default)s)")
    ap.add_argument("--popfile-dir", default="vcf_to_sfs_files",
                    help="directory holding popfile.txt and SplitMig.popfile.txt (default: %(default)s)")
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--all", action="store_true", help="process every run directory")
    group.add_argument("--index", type=int, help="process one run directory by index")
    args = ap.parse_args()

    runs = sorted(glob.glob(os.path.join(args.sim_dir, "GHIST_2025-*")))
    runs = [r for r in runs if os.path.isdir(r)]
    if not runs:
        ap.error("no run directories under " + args.sim_dir)
    os.makedirs(args.out_dir, exist_ok=True)

    chosen = runs if args.all else [runs[args.index % len(runs)]]
    for run_dir in chosen:
        print(os.path.basename(run_dir))
        build(run_dir, args.out_dir, args.popfile_dir)


if __name__ == "__main__":
    main()
