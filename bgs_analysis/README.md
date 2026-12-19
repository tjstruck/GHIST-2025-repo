# Background-selection demography analysis

Reproduces the analysis behind the two GHIST 2025 demographic inference
challenges with background selection, Growth and Split Migration: simulate the
data, annotate variants by class, build frequency spectra, fit demographic
models, and tabulate how far each class of sites moves the inference away from
the truth.

The point of the analysis is to establish that background selection leaves a
detectable mark, and to measure how badly it biases demographic inference made
from sites a competitor would reasonably treat as neutral.

---

## Pipeline

Each stage writes what the next one reads. Stages 0 to 2 live outside this
directory because they are shared with the rest of the repository. Commands below
start from the repository root.

| # | Stage | Script | Reads | Writes |
| --- | --- | --- | --- | --- |
| 0 | Transcript BED | `../processing_scripts/anno_introns/make_introns_bed.sh` | Ensembl release 104 GFF3 | `transcripts.bed` |
| 1 | Simulate | `../simulation_scripts/demography/sim_GHIST_BGS_demography_sims_2025.py` | stdpopsim + `ghist_models` | `simulation_files/GHIST_2025-*/…raw.vcf`, `.trees` |
| 2 | Annotate | `../processing_scripts/bgs_annoPipeLine_python.py` | stage 1 VCFs, stage 0 BED | `…anno.vcf` with `Variant_type` |
| 3 | Spectra | `make_sfs.sh` | stage 2 VCFs | `SFS/sfs_*.fs` |
| 4 | Fit | `run_dadi_fits.sh` | `SFS/*.fs` | `infer_fids/*.InferDM.opts.<N>` |
| 5 | Tables | `make_analysis_tables.py` | `infer_fids/*.InferDM.opts.<N>` | `analysis/table_<model>.tsv` |

`analysis/table_<model>.tsv` is the artifact the paper's RRMSE table is derived
from.

### 0. Transcript BED

```bash
cd processing_scripts/anno_introns && ./make_introns_bed.sh
```

Downloads the Ensembl BDGP6.32.104 GFF3 and builds `transcripts.bed`, the
transcript spans stage 2 uses. Needs `wget` and `gff2bed` (BEDOPS).

### 1. Simulate

```bash
cd simulation_scripts/demography
mkdir -p hpc_output   # for the job logs; Slurm doesn't create it
sbatch sim_GHIST_BGS_demography_sims_2025.py   # array 1-32
```

32 runs: 4 demographic models x 4 chromosome arms x 2 DFE conditions. The second
condition is a **matched control with no DFE**, identical in every other respect,
which is what the treatment runs are compared against. Control run directories
carry `-shape_0-scale_0-` in their name and every later stage keys off that.

Custom models are registered by `import ghist_models` at the top of the script,
so a stock stdpopsim install works — no patched clone required.

### 2. Annotate

```bash
cd processing_scripts/anno_introns
export GHIST_SIM_DIR=../../simulation_scripts/demography/simulation_files
for t in {1..8}; do
  SLURM_ARRAY_TASK_ID=$t python ../bgs_annoPipeLine_python.py
done
```

Each task annotates all four arms of one run. The script reads
`../anno_introns/transcripts.bed` relative to the folder it runs in, so run it
from `processing_scripts/anno_introns/`.

Classifies each variant as `Nonsynonymous`, `Synonymous`, `Intronic` or
`Intergenic` in the INFO field. `Intronic` means inside a transcript but outside
the coding sequence, so it includes UTRs. The control runs get no class. The
script also writes the sample lists to `vcf_to_sfs_files/`, which stage 3 reads.

### 3. Spectra

```bash
cd bgs_analysis
bash make_sfs.sh ../simulation_scripts/demography/simulation_files \
  ../processing_scripts/anno_introns/vcf_to_sfs_files
```

Concatenates the four arms, splits by `Variant_type`, and runs `dadi-cli
GenerateFs` on each class. Control runs give a single all-sites spectrum labelled
`nodfe`. Projections are the full sample sizes: 64 for Growth, and 24 and 46 for
Split Migration. Run it from `bgs_analysis/`: it writes to `SFS/` in the current
folder, replacing spectra already there.

### 4. Fit

```bash
cd bgs_analysis
mv infer_fids infer_fids_committed   # when fitting new simulations
bash run_dadi_fits.sh
bash run_dadi_fits.sh --optimizations 20 --cpus 8   # quicker, on 8 processes
```

Runs `dadi-cli InferDM` on each spectrum in `SFS/`: `two_epoch` for Growth,
`split_mig` for Split Migration, 100 restarts by default. Options given to the
script are passed on to `dadi-cli InferDM`. Each run writes a new numbered file
with one line per restart, and stage 5 reads them all, so runs accumulate rather
than overwrite. Move the committed fits aside before fitting new simulations, or
stage 5 can report an old fit in place of a new one. The committed fits in
`infer_fids/` are 10 restarts per spectrum.

The fits have no ancestral-state misidentification parameter (`--nomisid`),
because the ancestral states of simulated data are known.

**The optimizations are intentionally not deterministic.** Each restart perturbs
its starting parameters randomly, and agreement across restarts is what gives
confidence in the fit. Do not add a seed: it would make the numbers repeat
without making them any better determined. `make_analysis_tables.py` prints how
many restarts came within one log-likelihood unit of the best. If few did, do
not use that fit.

### 5. Tables

```bash
cd bgs_analysis
python make_analysis_tables.py
```

Takes the highest-likelihood restart per spectrum and writes one table per model
with the fitted parameters, their deviations from truth, and the RRMSE. The
formula is the one used to score competitor submissions, in
`../scoring_scripts/scoring_yaml.py`, so one value summarizes the deviation
across all of a model's parameters. It is applied here to dadi's relative
parameters, not to the sizes, generations and migration rates competitors
submitted.

---

## Environments

| Stage | Needs |
| --- | --- |
| 1 | `environment_demog_2025.yml`; see the main README |
| 2 | stdpopsim, tskit, dadi, matplotlib, and `bcftools` on the `PATH` |
| 3 | dadi-cli, and `bcftools` on the `PATH` |
| 4 | dadi-cli |
| 5 | numpy |

The fits here used dadi-cli 0.9.14, dadi 2.4.5 and nlopt 2.10.0.

The simulations use a fixed SLiM seed (248), but the software versions matter
too: with SLiM 5.2, msprime 1.4.1 and tskit 1.0.2, the released VCFs weren't
reproduced.

---

## What the released analysis used

For reference, the settings behind the published tables:

- Growth used the Comeron map unscaled, Split Migration the same map with every
  rate multiplied by 0.5.
- DFE: stdpopsim's *D. melanogaster* `Gamma_H17`, with its deleterious component
  replaced by a gamma of shape 0.21 and mean selection coefficient -1.38e-3,
  applied to CDS only. The published 0.26 / 0.74 neutral-to-deleterious split is
  unchanged.
