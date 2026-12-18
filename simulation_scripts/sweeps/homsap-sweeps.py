import demesdraw
import matplotlib.pyplot as plt
import stdpopsim
import argparse
import numpy as np
import os
import yaml
import json
import hashlib
import tszip
import pysam

from lib.demographic_models import PerturbedOOA, OriginalOOA, ConstantSize


parser = argparse.ArgumentParser(
    "Simulate sweeps at particular locations/times on a human chromosome"
)
parser.add_argument(
    "--chromosome", type=int, default=21,
    help="Chromosome (integer) to use",
)
parser.add_argument(
    "--random-seed", type=int, default=10240142241,
    help="Random seed for simulation",
)
parser.add_argument(
    "--num-samples", type=int, default=25,
    help="Number of diploid samples",
)
parser.add_argument(
    "--sweep-position", type=float, nargs="+", default=None,
    help="Relative position(s) of sweep on chromosome (0 < x < 1)",
)
parser.add_argument(
    "--sweep-onset-time", type=float, nargs="+", default=None,
    help="Sweep onset time, generations ago"
)
parser.add_argument(
    "--selection-coeff", type=float, nargs="+", default=[0.1],
    help="Selection coeff (strength of selection)",
)
parser.add_argument(
    "--background-selection", action="store_true",
    help="Apply background selection to exons",
)
parser.add_argument(
    "--demography", type=str, default="constant",
    help="Which demographic model, one of 'ooa' 'constant' 'ooa-perturb'",
)
parser.add_argument(
    "--population", type=str,
    help="Sample this population (default: use first in model)",
    default=None,
)
parser.add_argument(
    "--output-dir", type=str, default=None,
    help="Path to write VCF/tree sequence, defaults to `../sims/<params>`",
)
# hidden arguments for faster debugging
parser.add_argument(  
    "--scaling-factor", type=float, default=1.0,
    help=argparse.SUPPRESS,
)
parser.add_argument( 
    "--left", type=float, default=None,
    help=argparse.SUPPRESS,
)
parser.add_argument(
    "--right", type=float, default=None,
    help=argparse.SUPPRESS,
)
args = parser.parse_args()

match args.demography:
    case 'constant':
        demography = ConstantSize
    case 'ooa':
        demography = OriginalOOA
    case 'ooa-perturbed':
        demography = PerturbedOOA
    case _:
        raise ValueError(f"Demography {args.demography} not matched")

if args.sweep_position is None:
    args.sweep_position = np.random.default_rng(args.random_seed).uniform(
        0, 1, size=len(args.selection_coeff),
    ).tolist()

if args.sweep_onset_time is None:
    lower_bound = 250
    upper_bound = 1000
    args.sweep_onset_time = np.random.default_rng(args.random_seed).uniform(
        lower_bound, upper_bound, size=len(args.selection_coeff),
    ).tolist()


# output path, yaml with arguments
pars = vars(args)
output_dir = args.output_dir
if output_dir is None:
    uid = hashlib.md5(json.dumps(pars).encode('utf8')).hexdigest()
    output_dir = os.path.join(os.path.dirname(__file__), "../sims", uid)
if not os.path.exists(output_dir): os.makedirs(output_dir)
yaml.dump(pars, open(f"{output_dir}/yml", "w"), default_flow_style=True)


# general settings
homsap = stdpopsim.get_species("HomSap")
demogr = demography
contig = homsap.get_contig(
    f"{args.chromosome}", 
    genetic_map="HapMapII_GRCh38",
    mutation_rate=demogr.mutation_rate,
    left=args.left, 
    right=args.right,
)
selpop = demogr.populations[0].name if args.population is None \
    else args.population
sample = {selpop : f"{args.num_samples}"}
engine = stdpopsim.get_engine("slim")


# plot model
demesdraw.tubes(demogr.model.to_demes())
plt.savefig(os.path.join(output_dir, "dem.png"))


# set up BGS
if args.background_selection:
    dfe = homsap.get_dfe("Gamma_K17")
    exons = homsap.get_annotations("ensembl_havana_104_exons")
    exon_intervals = exons.get_chromosome_annotations(f"chr{args.chromosome}")
    contig.add_dfe(intervals=exon_intervals, DFE=dfe)


# set up sweeps
left = 0 if args.left is None else args.left
right = contig.length if args.right is None else args.right
nonmissing = ~np.isnan(contig.recombination_map.rate)
left = max(
    np.min(contig.recombination_map.position[:-1][nonmissing]),
    left,
)
right = min(
    np.max(contig.recombination_map.position[1:][nonmissing]),
    right,
)
assert len(args.sweep_position) == \
       len(args.selection_coeff) == \
       len(args.sweep_onset_time)
sweep_events = []
for s, t, x in zip(
    args.selection_coeff, 
    args.sweep_onset_time, 
    args.sweep_position,
):
    locus = f"sweep-{s}-{t}-{x}"
    assert 0 < x < 1
    assert 0 < s
    assert 0 < t
    coordinate = np.round(left + (right - left) * x)
    contig.add_single_site(id=locus, coordinate=coordinate)
    sweep_events.extend(
        stdpopsim.selective_sweep(
            single_site_id=locus,
            population=selpop,
            selection_coeff=s,
            mutation_generation_ago=t,
            globally_adaptive=True,
            #min_freq_at_end=0.8, 
        )
    )


# simulate and write out trees / vcf
ts = engine.simulate(
    contig=contig,
    demographic_model=demogr,
    samples=sample,
    slim_burn_in=1.0,
    extended_events=sweep_events,
    seed=args.random_seed,
    slim_scaling_factor=args.scaling_factor,
    logfile=os.path.join(output_dir, "log"),
    logfile_interval=10,
)
tszip.compress(ts, os.path.join(output_dir, "tsz"))
ts.write_vcf(open(os.path.join(output_dir, "vcf"), "w"))
pysam.tabix_index(os.path.join(output_dir, "vcf"), preset="vcf", force=True)
