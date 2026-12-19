# GHIST-2025-scripts

Scripts and data for remaking the GHIST 2025 challenge data released on Synapse
(project syn65877330), and the paper's tables and figures. There are nine
challenges:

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
- Run them on Linux: on macOS, msprime labels samples with equal times
  differently (macOS `qsort` is not stable), so the VCFs don't match the
  released ones.

## Background-selection challenges (Growth, Split Migration)

```bash
micromamba env create -f environment_demog_2025.yml   # env "ghist2025"
```

The environment doesn't include stdpopsim, which the simulation script also
needs; the file's header gives the version used. With SLiM 5.2, msprime 1.4.1
and tskit 1.0.2, the released VCFs weren't reproduced.

`simulation_scripts/demography/sim_GHIST_BGS_demography_sims_2025.py` is a SLURM
array of 32 tasks:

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

That leaves one annotated VCF per arm. Join the four arms and compress them to get
the released files, from the folder that holds `simulation_files/`:

```bash
join_arms() {  # model, dataset, challenge
  bcftools concat simulation_files/GHIST_2025-$1-shape_0.21-*/$1.{2L,2R,3L,3R}.$2.anno.vcf |
    bgzip -c > GHIST_2025_$3.$2.vcf.gz
}
join_arms AfricanGrowth_testing_10kPop testing growth
join_arms AfricanGrowth_final_10kPop final growth
join_arms SplitMig_testing_20kPop testing split_migration
join_arms SplitMig_final_20kPop final split_migration
```

The models are stdpopsim DroMel models named `AfricanGrowth_{testing,final}_10kPop`
and `SplitMig_{testing,final}_20kPop`, in `simulation_scripts/demography/`:

- `ghist_models/` is the package the simulation script imports. Importing it
  registers the GHIST models with a stock stdpopsim install, so no patched
  stdpopsim is needed. Run the script from `simulation_scripts/demography/`, or
  put that folder on `PYTHONPATH`. Under SLURM, the script adds
  `$SLURM_SUBMIT_DIR` to the module path.
- `demographic_models.py` is stdpopsim's DroMel catalog file with the GHIST
  models added.
- `demographic_models_just_models_for_GHIST.py` holds only the GHIST models,
  for pasting into stdpopsim's catalog.

## Sweep challenges (Single Sweep, Multiple Sweep)

`simulation_scripts/sweeps/` remakes the released sweep data. Most of its files
come from [nspope/sweep-sims-ghist](https://github.com/nspope/sweep-sims-ghist)
at commit 35922da; `sweep_truth_bed.py` and `run_released_sweeps.sh` were added
here.

```bash
micromamba env create -f environment_sweeps_2025.yml   # env "ghist2025_sweeps"
bash simulation_scripts/sweeps/run_released_sweeps.sh
```

`run_released_sweeps.sh` works in `simulation_scripts/sweeps/` and runs three
steps:

1. **Simulate** the eight released runs, with their flags and seeds: each
   challenge on chromosome 21 (testing) and 15 (final).
   - `homsap-sweeps.py` makes the single-sweep runs and
     `homsap-sweeps-au-naturale.py` the multiple-sweep runs. Both import
     `lib/demographic_models.py`.
   - Each run writes `sims-*/<scenario>/chr<N>/<seed>/`, holding the tree
     sequence (`tsz`), `vcf.gz`, and the run's arguments (`yml`).
2. **Write the true sweep positions** of each run to `bed`, with
   `sweep_truth_bed.py` (the bed-writing part of the sweep repo's
   `plot-diagnostics.py`).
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
- Despite the folder names, only Multiple Sweep with BGS used the CHB model, and
  the plain Multiple Sweep data also have background selection.
- All eight runs reproduce the Synapse VCFs (identical after decompression) and
  sweep truth files (byte-identical).

## Truth files

`results_analysis/data/groundtruth/` holds the 18 truth files from Synapse folder
syn66726745: testing and final for each challenge, under Synapse's names. 16 are
byte-identical to Synapse. The two Split Migration files give the migration rate
that made the VCFs (`0.00005239` final, `0.00002458` testing); their other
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

The tables match the paper's numbers.

The figure scripts need numpy, matplotlib, PyYAML, demes, demesdraw,
scikit-allel and stdpopsim. With matplotlib 3.10.7, the Bottleneck, Secondary
Contact, Growth, Admixture and Multiple Sweep figures are byte-identical to the
paper's PDFs, apart from creation dates. Newer matplotlib versions place some
axis ticks differently.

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
