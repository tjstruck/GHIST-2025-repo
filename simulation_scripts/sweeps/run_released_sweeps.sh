#!/bin/bash
# Regenerate the released GHIST 2025 sweep data: the testing (chromosome 21) and
# final (chromosome 15) VCFs and true sweep positions of the four sweep challenges.
#
# The simulation flags and seeds are those of the runs listed in package.txt, as
# run by scenario-*.sh in nspope/sweep-sims-ghist (commit 35922da). Those scripts
# ran ten seeds per chromosome plus SweepFinder and diagnostic plots; this script
# runs only the eight released runs and the steps the released files need.
#
#   1. simulate each released run          (homsap-sweeps*.py)
#   2. write its true sweep positions       (sweep_truth_bed.py -> <run>/bed)
#   3. make the released files              (package.sh -> package/<name>/<chrom>.{vcf.gz,sweeps.bed})
#
# Run from any directory with the environment from environment_sweeps_2025.yml
# (repository root) active:
#   bash run_released_sweeps.sh
set -euo pipefail
cd "$(dirname "$0")"

pids=()
start() { "$@" & pids+=($!); }

# Single Sweep (scenario-constant-onesweep.sh): constant size, no background selection
for run in "15 700661" "21 294341"; do
  read -r CHROM SEED <<< "$run"
  start python homsap-sweeps.py \
    --selection-coeff 0.1 \
    --random-seed $SEED \
    --chromosome $CHROM \
    --demography "constant" \
    --output-dir "sims-constant/onesweep-no-bgs/chr$CHROM/$SEED"
done

# Single Sweep with Background Selection (scenario-ooa-chb-onesweep.sh):
# constant size, background selection
for CHROM in 15 21; do
  SEED=34000084
  start python homsap-sweeps.py \
    --selection-coeff 0.1 \
    --random-seed $SEED \
    --chromosome $CHROM \
    --demography "constant" \
    --background-selection \
    --output-dir "sims-ooa-chb/onesweep-with-bgs/chr$CHROM/$SEED"
done

# Multiple Sweep (scenario-constant-recurrent.sh): constant size, background selection
for run in "15 7980100" "21 8880009"; do
  read -r CHROM SEED <<< "$run"
  start python homsap-sweeps-au-naturale.py \
    --selection-coeff 0.1 \
    --probability-beneficial 1e-5 \
    --random-seed $SEED \
    --chromosome $CHROM \
    --background-selection \
    --demography "constant" \
    --output-dir "sims-constant/recurrent-with-bgs/chr$CHROM/$SEED"
done

# Multiple Sweep with Background Selection (scenario-ooa-chb-recurrent.sh):
# CHB from OutOfAfrica_4J17, background selection.
# The released runs recorded `perturb_demography: false` instead of a
# `demography` argument: they were made with a version of
# homsap-sweeps-au-naturale.py that is not in the sweep-sims-ghist history.
# `--demography ooa` (stdpopsim's unperturbed OutOfAfrica_4J17) is what
# scenario-ooa-chb-recurrent.sh passes to the committed script.
for run in "15 10240142241" "21 798123"; do
  read -r CHROM SEED <<< "$run"
  start python homsap-sweeps-au-naturale.py \
    --selection-coeff 0.1 \
    --probability-beneficial 1e-5 \
    --random-seed $SEED \
    --chromosome $CHROM \
    --demography "ooa" \
    --background-selection \
    --population CHB \
    --output-dir "sims-ooa-chb/recurrent-with-bgs/chr$CHROM/$SEED"
done

for pid in "${pids[@]}"; do wait "$pid"; done

# True sweep positions of each released run
while read -r INPUT OUTPUT CHROM; do
  python sweep_truth_bed.py --input-dir "$INPUT" --chromosome-id "$CHROM"
done < package.txt

# Released files
bash package.sh
