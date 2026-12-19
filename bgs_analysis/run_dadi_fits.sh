#!/usr/bin/env bash
# Stage 4: fit a demographic model to each spectrum in SFS/ with dadi-cli.
#
# Growth is fitted with two_epoch (nu, T) and Split Migration with split_mig
# (nu1, nu2, T, m). --nomisid leaves out ancestral-state misidentification,
# because simulated ancestral states are known. Relative sizes stay above 1e-2,
# as dadi's guide suggests: below that, one model evaluation can take minutes.
#
# Usage: bash run_dadi_fits.sh [options for dadi-cli InferDM]
#   e.g. bash run_dadi_fits.sh --optimizations 20 --cpus 8

set -euo pipefail
mkdir -p infer_fids

for fs in SFS/sfs_*.fs; do
  name=$(basename "$fs" .fs)
  name=${name#sfs_}
  case $name in
    AfricanGrowth*) model=(--model two_epoch --p0 1 0.1 --lbounds 1e-2 1e-5 --ubounds 100 10) ;;
    SplitMig*) model=(--model split_mig --p0 1 1 0.1 1 --lbounds 1e-2 1e-2 1e-5 1e-5 --ubounds 100 100 10 10) ;;
  esac
  echo "$name"
  dadi-cli InferDM --fs "$fs" "${model[@]}" --nomisid --grids 70 80 100 --maxeval 400 \
    --optimizations 100 --output-prefix "infer_fids/$name" "$@"
done
