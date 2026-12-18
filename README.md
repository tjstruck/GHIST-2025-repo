# GHIST-2025-scripts

Scripts and data for remaking and scoring the GHIST 2025 challenges released on
Synapse (project syn65877330). There are nine challenges:

- **Neutral demography** (msprime): Bottleneck, Secondary Contact, Admixture.
- **Demography with background selection** (stdpopsim + SLiM, *D. melanogaster*
  arms 2L, 2R, 3L, 3R): Growth, Split Migration.
- **Sweeps**: Single Sweep and Multiple Sweep, each with and without background
  selection.

Each challenge has a testing and a final dataset. Submissions were scored on the
final dataset.

## Layout

| Path | Contents |
|---|---|
| `simulation_scripts/demography/` | Simulation scripts for the five demographic challenges, and their stdpopsim models |
| `simulation_scripts/sweeps/` | Simulation and packaging scripts for the four sweep challenges |
| `processing_scripts/` | Turn raw simulated VCFs into the released VCFs |
| `scoring_scripts/` | Standalone copies of the scoring functions, each with an example call |
| `results_analysis/` | Truth files, final submissions, scoring, and the paper's tables and figures |
| `misc/writeup_submissions.txt` | Participants, Synapse usernames and IDs, and links to write-ups |

## Neutral challenges (Bottleneck, Secondary Contact, Admixture)

From an empty working directory on x86-64 Linux:

```bash
for t in 1 2; do
  SLURM_ARRAY_TASK_ID=$t python simulation_scripts/demography/sim_GHIST_bottleneck_2025.py
  SLURM_ARRAY_TASK_ID=$t python simulation_scripts/demography/sim_GHIST_secondary_contact_2025.py
  SLURM_ARRAY_TASK_ID=$t python simulation_scripts/demography/sim_GHIST_admix_2025.py
done
bash processing_scripts/neutral_anno1_rehead-vcfs.sh
python processing_scripts/neutral_anno2_annotate_vcf_files.py   # needs Python >= 3.12
```

- `SLURM_ARRAY_TASK_ID=1` makes the testing data, and `2` makes the final data.
- Each script uses `random_seed=12` for ancestry and `random_seed=5566` for
  mutations, with `discrete_genome=True`.
- The scripts write `GHIST_2025_<challenge>/`. The two processing steps rename
  the samples (`bcftools reheader`), add the `AA` INFO field, and write
  `GHIST_2025_<challenge>.{testing,final}.vcf.gz`.
- `bcftools` and `bgzip` must be on the `PATH`.

Re-run on the HPC that made the release, all three challenges reproduced the
released VCFs' positions, alleles and genotypes, for both testing and final.
Run them on Linux: on macOS, msprime gives samples with equal times different
labels (macOS `qsort` is not stable), so the VCFs don't match.

## Background-selection challenges (Growth, Split Migration)

`simulation_scripts/demography/sim_GHIST_BGS_demography_sims_2025.py` is a SLURM array of
32 tasks:

- 2 challenges × testing and final × 4 arms.
- Each task runs once with stdpopsim's `Gamma_H17` DFE (shape 0.21, scale
  3.28e-3) on the `FlyBase_BDGP6.32.51_CDS` coding sequence, and once as a
  matched replicate with no DFE.
- The recombination map is `ComeronCrossoverV2_dm6`, unscaled for Growth and
  scaled by 0.5 for Split Migration. The SLiM seed is 248.

Each task writes the raw VCF, tree sequence and demes YAML to
`simulation_files/GHIST_2025-<model>-shape_<shape>-scale_<scale>-recombScale_<r>-1xNe/`.
`processing_scripts/bgs_annoPipeLine_python.py` then renames the samples and
chromosomes and annotates the VCFs. It reads run folders from `$GHIST_SIM_DIR`
(default `simulation_files`).

The pipeline also reads `../anno_introns/transcripts.bed`, relative to the
directory it runs in. `processing_scripts/anno_introns/make_introns_bed.sh`
builds that file from the Ensembl release 104 *D. melanogaster* GFF3. It needs
`wget`, `gffread`, BEDOPS `gff2bed` and `bedtools`.

The models are stdpopsim DroMel models named `AfricanGrowth_{testing,final}_10kPop`
and `SplitMig_{testing,final}_20kPop`, in `simulation_scripts/demography/`:

- `ghist_models/` is the package the simulation script imports. Importing it
  registers the GHIST models with a stock stdpopsim install, so no patched
  stdpopsim is needed. Run the script from `simulation_scripts/demography/`, or put that
  folder on `PYTHONPATH`. Under SLURM, the script adds `$SLURM_SUBMIT_DIR` to the
  module path.
- `demographic_models.py` is stdpopsim's DroMel catalog file with the GHIST
  models added.
- `demographic_models_just_models_for_GHIST.py` holds only the GHIST models,
  for pasting into stdpopsim's catalog.

### Split Migration rates

The Split Migration migration rates in all three model files are the ones that
made the released VCFs. The Synapse truth files give different rates:

| Dataset | Model file | Synapse truth file |
|---|---|---|
| Final | 5.239e-5 | 5.239e-4 |
| Testing | 2.458e-5 | 3.378e-4 |

### What has reproduced

- **Split Migration:** with the model-file rates, a re-run on the original HPC
  matched all eight released arms row for row. That run used the July 2025
  software: Python 3.12.6, SLiM 5.0, msprime 1.3.3, tskit 0.6.2, GSL 2.7, numpy
  1.26.4, pyslim 1.0.4.
- **Growth:** not yet re-run with the July 2025 software.
- **Newer software:** with SLiM 5.2, msprime 1.4.1 and tskit 1.0.2, neither Growth
  nor Split Migration matched.

## Sweep challenges (Single Sweep, Multiple Sweep)

`simulation_scripts/sweeps/` holds what is needed to remake the released sweep
data. Most files are copied unchanged from
[nspope/sweep-sims-ghist](https://github.com/nspope/sweep-sims-ghist) at commit
35922da. `sweep_truth_bed.py` and `run_released_sweeps.sh` were added here. The
environment is `environment_sweeps_2025.yml` at the repository root: the packages
these scripts use, at the versions of the HPC environment that reproduced the
released runs. It is separate from `environment_demog_2025.yml`, which has
different SLiM, msprime, Python and numpy versions.

```bash
micromamba env create -f environment_sweeps_2025.yml   # env "ghist2025_sweeps"
bash simulation_scripts/sweeps/run_released_sweeps.sh
```

`run_released_sweeps.sh` works in `simulation_scripts/sweeps/` and runs three
steps:

1. **Simulate** the eight released runs: each challenge on chromosome 21
   (testing) and 15 (final). The flags and seeds are those of the sweep repo's
   `scenario-*.sh` scripts.
   - `homsap-sweeps.py` makes the single-sweep runs and
     `homsap-sweeps-au-naturale.py` the multiple-sweep runs. Both import
     `lib/demographic_models.py`.
   - Each run writes `sims-*/<scenario>/chr<N>/<seed>/`, holding the tree
     sequence (`tsz`), `vcf.gz`, and the run's arguments (`yml`).
2. **Write the true sweep positions** of each run to `bed`, with
   `sweep_truth_bed.py`. Its code is the bed-writing part of the sweep repo's
   `plot-diagnostics.py`, copied verbatim, so SweepFinder isn't needed.
3. **Package** with `package.sh`, which reads `package.txt`. It sets the
   chromosome name, removes variant IDs, drops sites that don't segregate in the
   sample (`sanity-check.py`, `bedtools`), and shifts the bed to 0-based. It
   writes `package/<name>/<chrom>.vcf.gz` and `<chrom>.sweeps.bed`.

| `package/` folder | Challenge | Demography | Background selection | Synapse VCF prefix |
|---|---|---|---|---|
| `constant-onesweep` | Single Sweep | constant | no | `GHIST_2025_singlesweep` |
| `bottleneck-onesweep` | Single Sweep with BGS | constant | yes | `GHIST_2025_singlesweep.growth_bg` |
| `constant-multisweep` | Multiple Sweep | constant | yes | `GHIST_2025_multisweep` |
| `bottleneck-multisweep` | Multiple Sweep with BGS | CHB, OutOfAfrica_4J17 | yes | `GHIST_2025_multisweep.growth_bg` |

- The Synapse VCFs are `<prefix>.21.testing.vcf.gz` and `<prefix>.15.final.vcf.gz`.
  The sweep repo's packaged VCFs are identical to them after decompression.
- Its packaged `sweeps.bed` files are byte-identical to the sweep truth files.
- The demography and background-selection columns come from each released run's
  `yml`. Despite the folder names, only Multiple Sweep with BGS used the CHB
  model, and the plain Multiple Sweep data also have background selection.
- The two released Multiple Sweep with BGS runs recorded
  `perturb_demography: false` instead of a `demography` argument. They were
  made with a version of `homsap-sweeps-au-naturale.py` that isn't in the sweep
  repo's history. The script here uses `--demography ooa`, stdpopsim's
  unperturbed OutOfAfrica_4J17, as the sweep repo's scenario script does. It
  still reproduces their data (below). The other six runs recorded the same
  arguments the script here passes.

### What has reproduced

All eight released runs reproduce with these scripts, re-run with
`run_released_sweeps.sh` on x86-64 Linux:

- **VCFs:** all eight packaged VCFs are identical to the Synapse VCFs after
  decompression. Six are also byte-identical compressed; the two
  `GHIST_2025_singlesweep` VCFs are not.
- **Truth files:** all eight packaged `sweeps.bed` files are byte-identical to
  the Synapse sweep truth files.
- **Software:**
  - Every run's tree sequence records SLiM 4.3, msprime 1.3.4, tskit 0.6.2,
    GSL 2.6 and Python 3.10.0.
  - `environment_sweeps_2025.yml` has that environment's versions of the
    packages the scripts use. SLiM came from the HPC's module system
    (`module load slim`).
  - The released runs' msprime version isn't recorded: their tree sequences
    weren't kept, and the VCF headers name only tskit 0.6.2.

## Truth files

`results_analysis/data/groundtruth/` holds the 18 truth files from Synapse folder
syn66726745: testing and final for each challenge, under Synapse's names.

- 16 are byte-identical to Synapse.
- In the two Split Migration files, `migration_rate` is changed to the rate that
  made the VCFs: `0.00005239` for final and `0.00002458` for testing. Their other
  parameters equal Synapse's.

## Scoring, tables and figures

Run these from `results_analysis/`.

| Script | What it does |
|---|---|
| `scripts/scoring_yaml.py` | RRMSE, for the demographic challenges |
| `scripts/scoring_sweeps.py` | Modified F1, for the sweep challenges |
| `scripts/MakeTables.py` | Scores each final submission against its final truth file. Writes `results/results.bpkl`, and writes `results/latex_tables/<challenge>_res_table.latex` in the paper's format (top three rows shown, the rest commented out). Admixture is scored, but has no table, as in the paper. |
| `scripts/MakePlots_Chal1.py`, `_Chal3.py` | Bottleneck and Growth figures. They read `results/results.bpkl`, so run `MakeTables.py` first. |
| `scripts/MakePlots_Chal2.py`, `_Chal5.py` | Secondary Contact and Admixture figures |
| `scripts/MakePlots_Chal8and9.py` | Multiple Sweep figures, with and without background selection. Uses stdpopsim's HomSap `HapMapII_GRCh38` map and `ensembl_havana_104_exons` annotation, which stdpopsim downloads on first use. |
| `scripts/MakePlots_sweeps_inital.py` | Earlier Multiple Sweep π plot for each submission, made with `vcftools`. Writes `results/out.*` and `results/submission_<user>_multisweep.pdf`. |
| `scripts/table_dicts.py` | Parameter columns, competitor names, approaches and captions for the tables |
| `scripts/GetChallangeSubmissionInfo.py` | Counts submissions and submitters per challenge from `data/all-challenges-info.tsv` |
| `scripts/FileManipulation.py` | Renames submission files from Synapse profile IDs to usernames |

The figure scripts need numpy, matplotlib, PyYAML, demes, demesdraw,
scikit-allel and stdpopsim. With matplotlib 3.10.7, the Bottleneck, Secondary
Contact, Growth, Admixture and Multiple Sweep figures are byte-identical to the
paper's PDFs, apart from creation dates. Newer matplotlib versions place some
axis ticks differently.

Because of the corrected truth files, the Split Migration scores differ from the
paper, which scored against Synapse's rate of 5.239e-4:

| Competitor | RRMSE, corrected truth | RRMSE in the paper |
|---|---|---|
| Daigle, Sloat & Johri | 0.0487 | 0.9006 |
| Rong | 3.5888 | 0.8731 |

The other tables match the paper's numbers.

### Data

| Path | Contents |
|---|---|
| `data/groundtruth/` | Truth files (see above) |
| `data/final_submissions/<challenge>/` | Final submissions. Each is stored under the submitter's Synapse profile ID and copied under their username. |
| `data/all-challenges-info.tsv` | Synapse submission records for all challenges |
| `data/vcf/` | Multiple Sweep VCFs (testing and final, with and without background selection). Their md5s match Synapse. |
| `data/demes_for_paper/` | Demes models drawn in the figures: the true models, laid out for display, and Rong's Secondary Contact model |
| `results/` | `results.bpkl`, the LaTeX tables, and the `MakePlots_sweeps_inital.py` outputs |
| `Notes.md` | Number of final entries and the winner of each challenge |
| `gviz_test.R` | Gviz test plot of the Single Sweep truth against one submission |
