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
    "Simulate recurrent sweeps in exons on a human chromosome"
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
    "--probability-beneficial", type=float, default=1e-5,
    help="Probability that a mutation in an exon is beneficial rather than "
    "deleterious or neutral"
)
parser.add_argument(
    "--selection-coeff", type=float, nargs="+", default=[0.025, 0.05, 0.075, 0.1],
    help="Selection coefficients (strength of selection); used as a equally-weighted "
    "mixture of point masses for positive DFE",
)
parser.add_argument(
    "--population", type=str,
    help="Sample this population (default: use first in model)",
    default=None,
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


# modify existing DFE to include positive component
dfe = homsap.get_dfe("Gamma_K17")
for s in args.selection_coeff:
    assert s > 0
    dfe.mutation_types.append(
        stdpopsim.MutationType(
            dominance_coeff=0.5,
            distribution_type='f',
            distribution_args=[s],
            convert_to_substitution=True,
        )
    )
if not args.background_selection:  # move all the mass to the neutral component
    dfe.proportions = [1.0, 0.0]
dfe.proportions = np.concatenate([
    np.array(dfe.proportions) * (1 - args.probability_beneficial),
    (args.probability_beneficial * len(args.selection_coeff)) / np.ones(len(args.selection_coeff)),
]).tolist()

exons = homsap.get_annotations("ensembl_havana_104_exons")
exon_intervals = exons.get_chromosome_annotations(f"chr{args.chromosome}")
contig.add_dfe(intervals=exon_intervals, DFE=dfe)

# simulate and write out trees / vcf
ts = engine.simulate(
    contig=contig,
    demographic_model=demogr,
    samples=sample,
    slim_burn_in=1.0,
    seed=args.random_seed,
    slim_scaling_factor=args.scaling_factor,
    logfile=os.path.join(output_dir, "log"),
    logfile_interval=10,
)
tszip.compress(ts, os.path.join(output_dir, "tsz"))
ts.write_vcf(open(os.path.join(output_dir, "vcf"), "w"))
pysam.tabix_index(os.path.join(output_dir, "vcf"), preset="vcf", force=True)
