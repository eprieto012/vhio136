# Longitudinal multiomic profiling and functional TCR library screening in patient VHIO-136

This repository contains the code used to identify and longitudinally track circulating tumor-reactive T cells in a patient with metastatic melanoma (VHIO-136) receiving combined PD-1/LAG-3 blockade. The analyses integrate four complementary data types: bulk TCRβ sequencing of longitudinal peripheral blood samples and a baseline tumor biopsy, flow cytometric profiling of circulating T cells, paired single-cell RNA and TCR sequencing, and functional screening of a library comprising 1,001 candidate TCRs against the autologous tumor cell line.

## Workflow

The analysis is organized into four main steps:

1. **Longitudinal phenotypic and clonal profiling of circulating T cells and TCR prioritization** (section 4). We track circulating CDR3β clonotypes across 12 timepoints and assess their overlap with the baseline tumor biopsy using bulk TCRβ sequencing. In parallel, we characterize treatment-associated phenotypic changes across PD-1-defined CD4+ and CD8+ T-cell subsets by flow cytometry. For TCR prioritization, we integrate bulk TCRβ repertoires with paired single-cell TCRαβ sequences obtained from both bulk CD3+ and PD-1-enriched CD3+ T-cell fractions at baseline (day 0) and post2 (day 42), considering clonotype abundance in peripheral blood, longitudinal dynamics (expansion or contraction), tumor overlap and PD-1 enrichment. The resulting library comprises 1,001 candidate TCRs. The prioritization criteria and functional annotation of each TCR are provided in `resources/tcr-library/TCR-lib-VHIO136-annotated.txt`.
2. **Functional TCR library screening** (section 5). The TCR library is expressed in primary T cells from healthy donors and screened against the autologous tumor cell line (VHIO-136 TCL). Activated (4-1BB+) and non-activated (4-1BB−) T cells are magnetically separated, and TCR sequencing is used to identify clonotypes enriched in the 4-1BB+ fraction relative to the 4-1BB− fraction of the same co-culture. Parallel screens include an unrelated HLA-mismatched melanoma cell line (NCI-3998 TCL in screen 1, VHIO-008 TCL in screen 2) as a negative control and B cells pulsed with cognate epitopes recognized by positive-control TCRs. Screen hits are subsequently tested individually to validate tumor reactivity and assess autoreactivity. The computational workflow comprises sequencing read processing, TCR quantification, differential enrichment analysis with edgeR and visualization using volcano plots.
3. **Single-cell profiling and functional annotation of circulating T cells** (section 6). We process and integrate paired single-cell RNA and TCR sequencing data from four timepoints: baseline (day 0) and post2 (day 42), sequenced by RootPath (`rootpath`), and post1 (day 14) and post6 (day 140), sequenced in-house (`vhio`). We annotate CD4+ and CD8+ T-cell states and link single-cell TCR sequences to functional validation results to track tumor-reactive clonotypes over time and characterize their transcriptional states. We then identify timepoint-specific differentially expressed genes (DEGs) associated with tumor-reactive CD8+ T cells and benchmark the resulting gene sets against two published transcriptional signatures (NeoTCR<sub>PBL</sub> and TRTPBL) for tumor-reactive TCR prioritization in VHIO-136 and in an independent cohort of eight patients (Yossef et al.).
4. **Integration of bulk and single-cell TCR repertoires** (section 7). We map the distinct waves of clonal expansion identified by bulk TCRβ sequencing to the single-cell dataset to characterize their CD4+ and CD8+ T-cell composition, cell states and transcriptional features. We identify DEGs associated with each expansion wave and examine their overlap with those associated with tumor reactivity. We also assess longitudinal changes in T-cell state composition among persistent clonotypes detected at all four single-cell timepoints.

```
1. long-tracking   script-bulk-tcrb ──────────────────┬─► 1,001 candidate TCRs
                   Cell Ranger rootpath (pre, post2) ─┘
                   script-flow-phenotype

2. tcr-library     run-hits.sh ─► script-hit-identification-TCL ─┬─► script-volcano-plots-TCL
                                                                 └─► reactive TCRs ─► script-bulk-tcrb ──┐
                                                                     (validated, by hand)                │
3. single-cell     m01-rootpath ─┐                                                                       │
                   m01-vhio ─────┴─► m02 ◄───────────────────────────────────────────────────────────────┘
                                     ├─► m03
                                     ├─► m04 ─► m05 ◄── m01-yossef
                                     │
                                     └─► m06 ─────────────────┐
                                                              │
4. integration                                                ├─► script-expanding-phenotype (+ script-bulk-tcrb functions, m04 signatures)
                                                              └─► script-long-pheno-shifts
```

## Computational environment and software versions

The computational environment and software versions used throughout the analyses are detailed below.

| Software and dependencies                                                                                          | Version specification                                                                                                         |
| ------------------------------------------------------------------------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------- |
| R 4.4.0 and system libraries                                                                                       | `setup/env-lock/conda_renv_vhio136.explicit.txt` (conda, linux-64)                                                          |
| 350 R packages (CRAN, Bioconductor 3.20, GitHub commits)                                                           | `renv-vhio136/renv.lock` (renv 1.3.1)                                                                                       |
| Python 3.11 for MAGIC (`magic-impute` 3.0.0)                                                                     | `setup/env-lock/conda_magic_env.explicit.txt` and `setup/env-lock/magic_env.pip.txt`                                      |
| TCR library screen alignment: fastp 0.23.2, cutadapt 4.0, seqkit 2.14.0, bowtie2 2.5.5, samtools 1.25 (Python 3.9) | `setup/env-lock/conda_tcrlib_hits.explicit.txt` (conda, linux-64)                                                           |
| Cell Ranger 7.1.0 (VHIO-136) and 9.0.0 (Yossef et al.), 10x references                                             | `scripts/single-cell/cellranger/` (versions and references in each script; not installed by the steps below, see section 2) |

## Repository layout

```
vhio136/
├── scripts/                               # interactive-R.sh, run-rmd.sh (SLURM launcher, section 3)
│   ├── long-tracking/                     # longitudinal profiling, TCR prioritization and bulk/single-cell integration (sections 4 and 7)
│   │   ├── script-bulk-tcrb.Rmd           # bulk TCRβ repertoire and TCR prioritization
│   │   ├── script-flow-phenotype.Rmd      # flow-cytometry phenotyping
│   │   ├── script-expanding-phenotype.Rmd # single-cell description of the expanding clonotypes
│   │   └── script-long-pheno-shifts.Rmd   # T-cell state over time of the clonotypes present at all single-cell timepoints
│   ├── tcr-library/                       # functional TCR library screening (section 5)
│   │   ├── hits/                          # FASTQ → counts per library construct (align_sample.py, run-hits.sh)
│   │   └── rmd/                           # counts → edgeR hit calling and volcano plots
│   └── single-cell/                       # single-cell profiling (section 6)
│       ├── cellranger/                    # Cell Ranger multi: vhio136/ (rootpath and vhio), yossef-cohort/ (FASTQ → data/)
│       └── rmd/                           # R Markdown analyses (m01 → m06)
├── setup/                                 # setup.R (paths, seeds, threads, Python), libraries.R, colors.R, plot-font.R, functions*.R
│   ├── env-lock/                          # conda/pip locks: R base, MAGIC (Python) and TCR library alignment tools
│   ├── fonts/                             # Arimo (metric-compatible with Arial) and its fontconfig file, so every node draws the same font
│   └── refs/                              # ProjecTILs reference maps and Azimuth PBMC reference (not tracked, see section 2)
├── renv-vhio136/                          # renv project: renv.lock, .Rprofile, activate.R, settings.json
├── resources/                             # reference tables and flow-cytometry exports (tracked, see section 2)
├── data/                                  # sequencing-derived input data (not tracked, see section 2)
├── results/                               # outputs (not tracked, except figure-map.tsv; created by run-rmd.sh)
└── logs/                                  # SLURM logs (not tracked; created by run-rmd.sh)
```

## 1. Recreate the environment

Requirements: Linux x86_64 with SLURM, [miniforge/conda](https://github.com/conda-forge/miniforge) and git. The single-cell steps need up to ~150 GB of RAM (`m02`); the other steps run with less than 100 GB.

```bash
git clone git@github.com:eprieto012/vhio136.git
cd vhio136

# R 4.4.0 and system libraries
conda create -p ./envs/renv_vhio136 --file setup/env-lock/conda_renv_vhio136.explicit.txt

# Python environment for MAGIC
conda create -p ./envs/magic_env --file setup/env-lock/conda_magic_env.explicit.txt
./envs/magic_env/bin/pip install -r setup/env-lock/magic_env.pip.txt

# Alignment tools for the TCR library screen (fastp, cutadapt, seqkit, bowtie2, samtools)
conda create -p ./envs/tcrlib_hits --file setup/env-lock/conda_tcrlib_hits.explicit.txt

# Tell the launchers and setup.R where the environments are
export ENV_REPRO="$PWD/envs/renv_vhio136"
export MAGIC_PYTHON="$PWD/envs/magic_env/bin/python"
export ENV_HITS="$PWD/envs/tcrlib_hits"

# Start R inside the renv project and install the exact package versions
./scripts/interactive-R.sh
```

```r
renv::restore()   # installs the 350 packages recorded in renv.lock
renv::status()    # should report: "No issues found"
```

`interactive-R.sh` puts the conda R first on `PATH`, unsets `R_LIBS*` and starts R from `renv-vhio136/`, whose `.Rprofile` activates renv, so only the renv library is used. Always start R through it. The `.yml` files in `setup/env-lock/` (R and MAGIC environments) are human-readable equivalents of the explicit specs, useful on non-Linux systems (versions approximate).

### Starting R

Use VS Code with the [R extension](https://marketplace.visualstudio.com/items?itemName=REditorSupport.r) (REditorSupport). Point the extension to the project launcher in `.vscode/settings.json`:

```json
{
  "r.rterm.linux": "/absolute/path/to/vhio136/scripts/interactive-R.sh",
  "r.sessionWatcher": true,
  "r.plot.backend": "standard"
}
```

Then run **R: Create R Terminal** from the command palette (`Ctrl+Shift+P`). The first time, accept the notification asking to install the helper package `sess` (installed in the extension's own folder, not in the renv library). Run `.Rmd` chunks with `Ctrl+Enter`; plots appear in the R Plot panel. Full runs of a script go through SLURM instead (section 3).

To check that the project environment is active:

```r
renv::project()   # .../vhio136/renv-vhio136
.libPaths()[1]    # .../renv-vhio136/renv/library/...
```

## 2. Input data

| Data                                               | Where                          | Access          |
| -------------------------------------------------- | ------------------------------ | --------------- |
| Single-cell RNA/TCR sequencing (FASTQ), VHIO-136   | EGA, accession **TBD**   | controlled      |
| TCR library screen (FASTQ)                         | EGA, accession **TBD**   | controlled      |
| Bulk TCRβ repertoires (Adaptive), blood and tumor | EGA, accession **TBD**   | controlled      |
| Flow-cytometry exports                             | `resources/flow-phenotype/`  | this repository |
| Single-cell data of Yossef et al.                  | dbGaP, accession **TBD** | controlled      |

The single-cell analysis starts from Cell Ranger outputs (below); the TCR library screen starts from its FASTQ files (section 5).

### From FASTQ to Cell Ranger outputs

`data/single-cell/` was generated with `cellranger multi`. The configuration templates and the run script are in `scripts/single-cell/cellranger/`:

| Output folder                       | Script folder      | Cell Ranger | GEX / VDJ reference                       |
| ----------------------------------- | ------------------ | ----------- | ----------------------------------------- |
| `data/single-cell/rootpath/`      | `vhio136/`       | 7.1.0       | GRCh38-2020-A / GRCh38-alts-ensembl-7.0.0 |
| `data/single-cell/vhio/`          | `vhio136/`       | 7.1.0       | GRCh38-2020-A / GRCh38-alts-ensembl-7.0.0 |
| `data/single-cell/yossef-cohort/` | `yossef-cohort/` | 9.0.0       | GRCh38-2024-A / GRCh38-alts-ensembl-7.1.0 |

Cell Ranger is run once per library with these settings, and its outputs are copied to `data/single-cell/<folder>/<library>/`: the filtered and raw feature-barcode matrices, `filtered_contig_annotations.csv` and `clonotypes.csv`. The matrices and the contig annotations are read by `m01` (and the contig annotations also by `m02` and `script-bulk-tcrb.Rmd`); `clonotypes.csv` is copied but not read. How to run Cell Ranger is described in the header of `run-cellranger-multi.sh`.

Cell Ranger and its references are not included. The references are available from [10x Genomics](https://www.10xgenomics.com/support/software/cell-ranger/downloads); Cell Ranger was run from the public Docker image `litd/docker-cellranger`, at these exact versions:

```bash
singularity build cellranger-7.1.0.sif docker://litd/docker-cellranger@sha256:5b27ba5674db54cb9820d912cef3ba841dc582f137fba7c8353a91881ae1f469  # VHIO-136
singularity build cellranger-9.0.0.sif docker://litd/docker-cellranger@sha256:91fe8317edca1ae48f73738e521b5baf872d2b3be0fd1b4db2707f50ebac22b2  # Yossef et al.
```

### Layout of `data/`

Sequencing-derived input data, not tracked in git:

```
data/
├── bulk-tcrb/                                  # bulk TCRβ repertoires (Adaptive)
│   ├── blood/d<day>.tsv                        # PBLs, one file per timepoint; every .tsv here is read as a timepoint (script-bulk-tcrb, script-expanding-phenotype, m03)
│   ├── healthy/hd<id>/d<day>.tsv               # PBLs of 5 healthy donors (hd106, hd159, hd196, hd197, hd199), healthy-donor control (script-bulk-tcrb)
│   └── tumor/p136-Tfrozen_TCRB_in_frame.tsv    # tumor biopsy (script-bulk-tcrb, m02)
└── single-cell/                                # Cell Ranger outputs
    ├── rootpath/<library>/                     # 8 libraries: pre_* and post2_d42_* (bulk1–3, pd1)
    │   ├── sample_filtered_feature_bc_matrix/  # barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz
    │   ├── raw_feature_bc_matrix/
    │   ├── filtered_contig_annotations.csv
    │   └── clonotypes.csv
    ├── vhio/<library>/                         # 4 libraries: post1_d14_* and post6_d140_* (bulk, pd1); same structure
    └── yossef-cohort/<library>/                # Yossef et al. (dbGaP), 12 libraries from 8 patients; same structure
```

### Layout of `resources/`

Small tables read by the scripts, tracked in git (path set as `resources_dir` in `setup/setup.R`):

```
resources/
├── flow-phenotype/                                # FlowJo exports of the PBL phenotyping (script-flow-phenotype, section 4.2)
│   ├── VHIO136-PD1-cat.csv                        # PD-1 hi/int/neg counts per timepoint
│   ├── VHIO136-CD4-CD8-panel{1,2}.csv             # marker frequencies per PD-1 level
│   └── VHIO136-reanalysis-{CD4,CD8}pan{1,2}.csv   # FlowJo gate exports per marker-positive population
├── tcr-library/
│   ├── TCR-lib-VHIO136-library-TCRb-clono.txt     # TCR library: CDR3β and TCR ID (script-bulk-tcrb, m03)
│   ├── TCR-lib-VHIO136-annotated.txt              # library with selection criteria and reactivity: written by script-bulk-tcrb, read by m02
│   ├── TCR-lib-VHIO136-clonotypes-pre-post2.rds   # library clonotypes, used to keep library cells at doublet removal (m01)
│   ├── TCR-lib-VHIO136-AAV.fasta                  # library sequences (3,011 constructs); bowtie2 index built next to it in bowtie2_indices/ (not tracked)
│   └── TCR-lib-VHIO136-screen-samples.tsv         # the 26 screen samples: FASTQ ↔ analysis ID (section 5)
├── viral-databases/
│   ├── vdjdb/vdjdb-vhio136-{tra,trb,paired}.tsv   # (script-bulk-tcrb, m02)
│   └── iedb/iedb-receptor-export-2024-04-16.xlsx  # (m02)
├── signatures/
│   └── published-signatures.tsv                   # Oliveira, Lowery, Yossef, Hanada and TRTPBL gene sets (m02, m05)
└── yossef-cohort/
    └── yossef-reactive-tcrs.tsv                   # reactive TCRs reported by Yossef et al., for the patients in data/single-cell/yossef-cohort/ (m01-yossef)
```

### Reference maps (`setup/refs/`)

ProjecTILs human reference maps (`CD4T_human_ref_v1.rds`, `CD8T_human_ref_v1.rds`) must be placed in `setup/refs/` before running `m01-data-load-yossef.Rmd` (CD8T) and `m02` (CD4T, CD8T). They are not downloaded automatically: `m02` stops if they are missing. Get them from the [ProjecTILs reference atlases](https://github.com/carmonalab/ProjecTILs#reference-atlases).

`m06` uses the Monaco immune reference from `celldex` (`MonacoImmuneData()`, fetched to the ExperimentHub cache on first use) and, as a check, the Azimuth human PBMC reference 1.0.0 (`ref.Rds`, `idx.annoy`; [Zenodo 4546839](https://zenodo.org/records/4546839)) in `setup/refs/azimuth-pbmc-1.0.0/`; the script checks their md5.

## 3. Running the R Markdown scripts

Every `.Rmd` (sections 4–7) is submitted to SLURM with `run-rmd.sh`, from the project root:

```bash
cd /path/to/vhio136
scripts/run-rmd.sh -J m01-rootpath scripts/single-cell/rmd/m01-data-load-rootpath.Rmd
scripts/run-rmd.sh -J m02-integration --mem=200gb scripts/single-cell/rmd/m02-data-integration.Rmd
```

Options before the `.Rmd` go to `sbatch`; the default is 25 CPUs and 100 GB, except `m02`, which needs `--mem=200gb`. Outputs go to `results/` and the log of each job to `logs/<name>_<jobid>.log`.

### Full run, in order

Each job is submitted on its own, so wait for a step to finish before starting the next one. Times are those of our last runs (25 CPUs, except where noted).

```bash
# 1. Longitudinal profiling and TCR prioritization (section 4)
scripts/run-rmd.sh -J long_tracking scripts/long-tracking/script-bulk-tcrb.Rmd      # ~6 min
scripts/run-rmd.sh -J flow_pheno    scripts/long-tracking/script-flow-phenotype.Rmd # < 1 min

# 2. Functional TCR library screening (section 5)                          ~10 min per sample (16 CPUs)
export RAW_DIR=/path/to/fastq
scripts/tcr-library/hits/run-hits.sh screen-1
scripts/tcr-library/hits/run-hits.sh screen-2
scripts/run-rmd.sh -J tcl_hits    scripts/tcr-library/rmd/script-hit-identification-TCL.Rmd   # < 1 min
scripts/run-rmd.sh -J tcl_volcano scripts/tcr-library/rmd/script-volcano-plots-TCL.Rmd        # < 1 min

# 3. Single-cell profiling (section 6); the three m01 can run in parallel
scripts/run-rmd.sh -J m01-rootpath scripts/single-cell/rmd/m01-data-load-rootpath.Rmd          # ~1.7 h
scripts/run-rmd.sh -J m01-vhio     scripts/single-cell/rmd/m01-data-load-vhio.Rmd              # ~1.4 h
scripts/run-rmd.sh -J m01-yossef   scripts/single-cell/rmd/m01-data-load-yossef.Rmd            # ~3.2 h
scripts/run-rmd.sh -J m02 --mem=200gb scripts/single-cell/rmd/m02-data-integration.Rmd         # ~1.6 h
scripts/run-rmd.sh -J m03 scripts/single-cell/rmd/m03-plots-analyses.Rmd                       # ~3 min
scripts/run-rmd.sh -J m04 scripts/single-cell/rmd/m04-signatures.Rmd                           # ~6 min
scripts/run-rmd.sh -J m05 scripts/single-cell/rmd/m05-signatures-yossef.Rmd                    # ~3 min
scripts/run-rmd.sh -J m06 scripts/single-cell/rmd/m06-tcell-state-annotation.Rmd               # ~9 min

# 4. Bulk × single-cell integration (section 7)
scripts/run-rmd.sh -J expanding_pheno   scripts/long-tracking/script-expanding-phenotype.Rmd   # ~6 min
scripts/run-rmd.sh -J long_pheno_shifts scripts/long-tracking/script-long-pheno-shifts.Rmd     # ~2 min
```

## 4. Longitudinal phenotypic and clonal profiling of circulating T cells and TCR prioritization

### 4.1 Bulk TCRβ repertoire

`script-bulk-tcrb.Rmd` tracks circulating TCRβ clonotypes across 12 timepoints, assessing tumor–blood repertoire overlap, clonal expansion and emergence, putative viral specificity based on VDJdb, and repertoire similarity across timepoints. As a control, the same expansion criteria are applied to five healthy donors sampled on days 0, 46, 131 and 167 (except hd197, for whom day 167 was unavailable), after subsampling all samples to a common sequencing depth. The script also annotates the TCR library candidates (section 4.3).

```bash
scripts/run-rmd.sh -J long_tracking scripts/long-tracking/script-bulk-tcrb.Rmd
```

- **Inputs:** `data/bulk-tcrb/`, `data/single-cell/rootpath/` and `resources/`.
- **Outputs:** figures in `results/long-tracking/repertoire/` and the library annotation (section 4.3).

### 4.2 Flow-cytometry phenotyping

`script-flow-phenotype.Rmd` follows PD-1 levels and activation and differentiation markers of blood CD4+ and CD8+ T cells over 7 timepoints.

```bash
scripts/run-rmd.sh -J flow_pheno scripts/long-tracking/script-flow-phenotype.Rmd
```

- **Inputs:** the FlowJo exports in `resources/flow-phenotype/`.
- **Outputs:** 6 PDFs in `results/long-tracking/phenotype/`.

### 4.3 TCR prioritization and functional annotation

The TCR library was designed using single-cell TCR sequences from baseline (day 0) and post2 (day 42). `script-bulk-tcrb.Rmd` (run in section 4.1) reconstructs the prioritization criteria for each TCR included in the library. CDR3β sequences recovered from bulk CD3+ and PD-1-enriched single-cell libraries at both timepoints are annotated according to the following criteria:

- **PD-1:** detected in a PD-1-enriched library.
- **Tumor:** detected in the baseline tumor biopsy.
- **Dynamic:** ≥10-fold increase or decrease in relative frequency between baseline and day 42 by bulk TCRβ sequencing.
- **Frequent:** ≥3 bulk TCRβ templates at either timepoint, provided none of the above criteria are met.

In `TCR-lib-VHIO136-annotated.txt` these criteria are labeled `PD1`, `Tumor`, `Expanding` (dynamic in the manuscript) and `Frequent`; TCRs that meet none of them are labeled `None` (other in the manuscript).

The script also incorporates manually curated functional annotations from the TCR library screening and individual validation experiments (section 5), including extended validation and assessment of autoreactivity.

- **Inputs:** `data/single-cell/rootpath/` (TCR contigs of the 8 baseline and post2 libraries), `data/bulk-tcrb/` and `resources/tcr-library/TCR-lib-VHIO136-library-TCRb-clono.txt`.
- **Outputs:** `resources/tcr-library/TCR-lib-VHIO136-annotated.txt` (selection criteria and reactivity of each TCR), read by `m02`, and the library figures in `results/long-tracking/repertoire/`. If the reactive TCR IDs change, re-run `script-bulk-tcrb.Rmd` and then `m02` and every script after it (sections 6 and 7).

## 5. Functional TCR library screening

The library of 1,001 TCRs was expressed in primary T cells from two healthy donors and screened for reactivity against different target cells. Following co-culture, activated (4-1BB+) and non-activated (4-1BB−) T cells were magnetically separated. Candidate reactive TCRs were identified based on their enrichment in the 4-1BB+ fraction relative to the 4-1BB− fraction of the same co-culture (section 5.2).

Both donors were included in two independent screens (screen 1 and screen 2) against the following targets:

- **Relevant:** the autologous tumor cell line (VHIO-136 TCL), included in both screens.
- **Irrelevant:** unrelated tumor cell lines used as negative controls for specificity (NCI-3998 TCL in screen 1 and VHIO-008 TCL in screen 2).
- **B cells:** HLA-compatible B cells from patient VHIO-008 pulsed with the cognate epitopes of the positive-control TCRs. Only screen 1 was included in this analysis, as the corresponding 4-1BB− fractions were unavailable for screen 2.

All 26 samples, including the 4-1BB+ and 4-1BB− fractions from each co-culture and the unsorted bulk T cells from each donor and screen, are listed in `resources/tcr-library/TCR-lib-VHIO136-screen-samples.tsv`.

**Note:** FASTQ filenames and analysis IDs differ (e.g., `Screen1_TCR_1` corresponds to `TCR_8`). Use this table to map FASTQ files to their analysis IDs.

### 5.1 Alignment: FASTQ → counts

`run-hits.sh` counts the reads of each library TCR in every sample (one SLURM array task per sample), using the `tcrlib_hits` environment (section 1).

```bash
export RAW_DIR=/path/to/fastq ENV_HITS=/path/to/envs/tcrlib_hits
scripts/tcr-library/hits/run-hits.sh screen-1
scripts/tcr-library/hits/run-hits.sh screen-2
```

- **Inputs:** the FASTQs in `<RAW_DIR>/<screen>/<sample>_{1,2}.fastq.gz` (names from the sample table) and the library sequences in `resources/tcr-library/`.
- **Outputs:** one `<sample>.counts.txt` per sample in `results/tcr-library/<screen>/<sample>/`.

### 5.2 Hit calling and volcano plots

`script-hit-identification-TCL.Rmd` uses edgeR to assess TCR enrichment in the 4-1BB+ relative to the 4-1BB− fraction for each target. A TCR is classified as a hit if at least two of its three synonymous variants meet both criteria (logFC > 1.5 and FDR ≤ 0.05).

`script-volcano-plots-TCL.Rmd` visualizes the differential enrichment results and highlights candidate tumor-specific hits, defined as TCRs enriched against the autologous TCL after excluding those also classified as hits against both control targets (the irrelevant TCL and the B cells).

```bash
scripts/run-rmd.sh -J tcl_hits    scripts/tcr-library/rmd/script-hit-identification-TCL.Rmd
scripts/run-rmd.sh -J tcl_volcano scripts/tcr-library/rmd/script-volcano-plots-TCL.Rmd
```

- **Inputs:** the TCR counts (section 5.1) and the sample table.
- **Outputs:** `results/tcr-library/`, including the volcano plots (`volcano.pdf`) and the list of candidate tumor-specific hits (`relevant_hits_specific.txt`).

Screen hits were subsequently tested individually to confirm tumor reactivity and assess autoreactivity. Functional annotations from both the initial screening and extended validation are manually incorporated into `script-bulk-tcrb.Rmd` (section 4.3) for downstream single-cell analyses.

## 6. Single-cell profiling and functional annotation of circulating T cells

Run the scripts in `scripts/single-cell/rmd/` in the order indicated below, following the instructions in section 3. All outputs are stored in `results/single-cell/`.

| Step | Script                             | What it does                                                                                                                                                    | Needs                                                         |
| ---- | ---------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------- |
| 1a   | `m01-data-load-rootpath.Rmd`     | Quality control (QC) and normalization of the RootPath dataset (days 0 and 42)                                                                                  | `data/single-cell/rootpath/`                                |
| 1b   | `m01-data-load-vhio.Rmd`         | QC and normalization of the in-house dataset (days 14 and 140)                                                                                                  | `data/single-cell/vhio/`                                    |
| 1c   | `m01-data-load-yossef.Rmd`       | QC and CD8+ T-cell annotation of the independent cohort of Yossef et al.                                                                                        | `data/single-cell/yossef-cohort/`                           |
| 2    | `m02-data-integration.Rmd`       | Integration of both VHIO-136 datasets and annotation of individual cells according to TCR reactivity                                                            | Steps 1a and 1b, and the TCR library annotation (section 4.3) |
| 3    | `m03-plots-analyses.Rmd`         | Single-cell figure panels, including UMAPs, alluvial plots, clonal trajectories, pie charts and dot plots                                                       | Step 2                                                        |
| 4    | `m04-signatures.Rmd`             | Timepoint-specific DEGs of tumor-reactive CD8+ T cells, gene set scoring and visualization of gene overlap and expression patterns                              | Step 2                                                        |
| 5    | `m05-signatures-yossef.Rmd`      | Evaluation of the timepoint-specific gene sets in the independent cohort of Yossef et al. (eight patients)                                                      | Steps 1c and 4                                                |
| 6    | `m06-tcell-state-annotation.Rmd` | Reference-based annotation of T-cell states: SingleR with the Monaco reference for CD4+ and ProjecTILs (from `m02`) for CD8+ T cells, with Azimuth as a check | Step 2                                                        |

`m04` and `m05` evaluate the ability of the timepoint-specific gene sets to prioritize experimentally validated tumor-reactive TCRs in VHIO-136 and in the independent cohort of Yossef et al., respectively. Both analyses include two previously published transcriptional signatures of circulating tumor reactivity, NeoTCR<sub>PBL</sub> and TRTPBL, for comparison.

**Important considerations:**

- Re-running `m02` requires re-running `m04`, as the latter adds gene set scores to the integrated single-cell objects generated by `m02`.
- CD8+ T-cell clusters are manually annotated in `m02`. If the integration changes, verify the correspondence between cluster IDs and cell-state annotations before running steps 3–5.

## 7. Integration of bulk and single-cell TCR repertoires

Run the scripts in this section after completing section 6. Both scripts require the T-cell state annotations generated by `m06`; `script-expanding-phenotype.Rmd` also requires the timepoint-specific gene sets generated by `m04`.

### 7.1 Phenotypic and transcriptional characterization of expanding clonotypes

`script-expanding-phenotype.Rmd` maps the clonotypes belonging to the expansion waves identified by bulk TCRβ sequencing (section 4.1) to the single-cell dataset. Four expansion trajectories are considered: day 14, day 42, day 14 → day 42 and day 140.

For each trajectory, the script characterizes the CD4+/CD8+ distribution, T-cell state composition (SingleR/Monaco for CD4+ and ProjecTILs for CD8+ T cells) and differential gene expression relative to non-expanding cells of the same lineage. Differential expression is assessed using the Wilcoxon rank-sum test, with robustness evaluated by limiting the contribution of each clonotype to a maximum of 10 cells.

The script also evaluates published transcriptional signatures of tumor reactivity across expansion waves and compares the DEGs associated with each CD8+ expansion trajectory with the timepoint-specific gene sets derived from experimentally validated tumor-reactive T cells (`m04`). For this comparison, tumor-reactive cells are excluded from both expanding and non-expanding populations before repeating the differential expression analyses, and gene overlap is assessed considering only genes differentially expressed in the same direction in both comparisons.

```bash
scripts/run-rmd.sh -J expanding_pheno scripts/long-tracking/script-expanding-phenotype.Rmd
```

- **Inputs:** `data/bulk-tcrb/blood/` (through the functions in `setup/functions-long-tracking.R`, section 4.1), the integrated single-cell objects (`m02`), the T-cell state annotations (`m06`) and the timepoint-specific tumor-reactive gene sets (`m04`, `itag_signatures.rds`).
- **Outputs:** `figures/` and `tables/` in `results/long-tracking/expanding-phenotype/`.

| Figure                                   | Description                                                                                                  |
| ---------------------------------------- | ------------------------------------------------------------------------------------------------------------ |
| `lineage_barplot.pdf`                  | Relative distribution of CD4+ and CD8+ cells and clonotypes across expansion trajectories                    |
| `tcell_state_umap.pdf`                 | UMAP embeddings showing T-cell states across expansion trajectories                                          |
| `tcell_state_barplot.pdf`              | T-cell state composition of each expansion trajectory                                                        |
| `volcano_by_group.pdf`                 | Differential gene expression between expanding and non-expanding cells, stratified by lineage and trajectory |
| `wave_genes_dotplot.pdf`               | Expression of representative genes associated with each expansion wave                                       |
| `signature_scores.pdf`                 | Published tumor-reactivity signature scores in expanding and non-expanding cells                             |
| `signatures_waves_shared_fraction.pdf` | Reciprocal proportions of DEGs shared between CD8+ expansion trajectories and tumor-reactive gene sets       |
| `signatures_waves_upset.pdf`           | UpSet plot showing gene overlap between each expansion trajectory and tumor-reactive gene set                |

### 7.2 Longitudinal phenotypic changes in persistent clonotypes

`script-long-pheno-shifts.Rmd` tracks the T-cell state composition of persistent clonotypes, defined as those detected at all four single-cell timepoints after pooling bulk and PD-1-enriched libraries within each timepoint.

The analysis summarizes longitudinal changes in T-cell state composition across persistent CD4+ and CD8+ clonotypes and highlights the six individual clonotypes exhibiting the largest changes relative to baseline. Individual comparisons require at least six cells per clonotype at both baseline and the corresponding follow-up timepoint.

Each selected clonotype is labeled with its TCR library ID and functional reactivity. These analyses are descriptive, with no statistical testing performed.

```bash
scripts/run-rmd.sh -J long_pheno_shifts scripts/long-tracking/script-long-pheno-shifts.Rmd
```

- **Inputs:** the integrated single-cell objects (`m02`) and the T-cell state annotations (`m06`).
- **Outputs:** `figures/` and `tables/` in `results/long-tracking/long-pheno-shifts/`.

| Figure                            | Description                                                                  |
| --------------------------------- | ---------------------------------------------------------------------------- |
| `persistent_state_pooled.pdf`   | Longitudinal T-cell state composition of persistent CD4+ and CD8+ clonotypes |
| `persistent_state_examples.pdf` | Longitudinal phenotypic changes in six selected persistent clonotypes        |

## Results

```
results/
├── figure-map.tsv                         # every figure panel: file, script, or external source
├── long-tracking/
│   ├── repertoire/                        # bulk TCRβ and TCR library figures (sections 4.1 and 4.3)
│   ├── phenotype/                         # flow-cytometry figures (section 4.2)
│   ├── expanding-phenotype/               # single-cell description of the expanding clonotypes (section 7.1)
│   └── long-pheno-shifts/                 # T-cell state over time of the clonotypes at all single-cell timepoints (section 7.2)
├── tcr-library/                           # screen counts, edgeR results and volcano plots (section 5)
└── single-cell/                           # section 6
    ├── rootpath/, vhio/, yossef-cohort/   # Seurat objects and QC per batch (m01)
    ├── integrated/                        # integrated objects and QC (m02), figure panels (m03, plots-manuscript/),
    │                                      #   T-cell state annotation (m06, tcell-state-annotation/)
    └── DEG-signatures/                    # iTAG signatures (m04) and their performance in Yossef et al. (m05)
```

`results/figure-map.tsv` maps each figure panel to its corresponding output file and the script used to generate it. Figure numbering is maintained exclusively in this table. Scripts, section titles and filenames use descriptive names, so changes to the figure order require updating only this table.

Panels labeled `external` were generated outside R (e.g., schematics, FlowJo plots and validation heatmaps). The table includes only panels used in the manuscript (`main` or `external`). Additional quality control plots generated under `results/` are excluded.

## Reproducibility notes

- **TCR library counts.** Minor differences may occur when re-running the alignment due to the non-deterministic nature of UMI deduplication by fastp. Repeated runs on `Screen1_TCR_1` resulted in differences of 1–3 reads in 30–40 of the 2,790 constructs.
- **Random seeds.** Random seeds are fixed in R through `setup/setup.R` (`SEED = 123`, `RNGkind("L'Ecuyer-CMRG")`) and in Python through NumPy and `random`.
- **Figure fonts.** Figures use Arial, as specified in `setup/plot-font.R`. The standard PDF device references Arial (ArialMT) without embedding it, relying on the PDF reader for rendering. The Cairo device, used for figures containing Greek characters, retrieves fonts through fontconfig. As Arial is unavailable on our cluster, `scripts/interactive-R.sh` configures fontconfig to use Arimo, an Arial-compatible font distributed under the SIL Open Font License and provided in `setup/fonts/`, ensuring consistent rendering across compute nodes.
- **Numerical reproducibility.** BLAS and OpenMP are restricted to a single thread. Results are expected to be identical on the same platform, although minor numerical differences (e.g., UMAP coordinates) may occur across CPU architectures.
- **Package compatibility.** `renv.lock` specifies future 1.70.0 and future.apply 1.21.0, although the latter declares a dependency on future >= 1.80.0. This combination was used successfully throughout the analyses and is intentionally retained to preserve the original computational environment.

## Citation

If you use this code, please cite: **TBD** (manuscript in preparation).

## Contact

Questions about the code: Endika Prieto-Fernández (endikaprieto@vhio.net). Data access is described in section 2.

## License

The code is released under the [MIT License](LICENSE).
