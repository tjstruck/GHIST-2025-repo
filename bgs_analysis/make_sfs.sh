#!/usr/bin/env bash
# Stage 3: build frequency spectra from the annotated VCFs with dadi-cli.
#
# Joins the four arms of each run, splits them by Variant_type, and writes
# SFS/sfs_<model>-1xScale-<recombScale>-<shape>-<scale>.<class>.fs. The no-DFE
# runs have no classes and give one spectrum over all sites, labelled "nodfe".
#
# Usage: bash make_sfs.sh <folder of run folders> <folder with the popfiles>

set -euo pipefail
sim_dir=${1:?folder holding the GHIST_2025-* run folders}
pop_dir=${2:?folder holding popfile.txt and SplitMig.popfile.txt}

mkdir -p SFS
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

for run in "$sim_dir"/GHIST_2025-*/; do
  IFS=- read -r _ model shape scale recomb _ <<< "$(basename "$run")"
  case $model in
    AfricanGrowth*) pops=(--pop-ids AFR --projections 64 --pop-info "$pop_dir/popfile.txt") ;;
    SplitMig*) pops=(--pop-ids AFR EUR --projections 24 46 --pop-info "$pop_dir/SplitMig.popfile.txt") ;;
  esac

  bcftools concat -o "$tmp/all.vcf" "$run/$model".{2L,2R,3L,3R}.*.anno.vcf

  classes="syn nonsyn intronic intergenic"
  if [ "$shape" = shape_0 ]; then classes=nodfe; fi
  for class in $classes; do
    vcf=$tmp/$class.vcf
    if [ "$class" = nodfe ]; then mv "$tmp/all.vcf" "$vcf"
    else grep -iE "^#|Variant_type=$class" "$tmp/all.vcf" > "$vcf"; fi
    dadi-cli GenerateFs --vcf "$vcf" --polarized "${pops[@]}" \
      --output "SFS/sfs_$model-1xScale-$recomb-$shape-$scale.$class.fs"
  done
done
