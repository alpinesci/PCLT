# PCLT: Population level mapping of routine blood physiology

Analysis code for:

> Royall L, Su Y, Baechle JJ, Stankovic A. **Population level mapping of routine blood physiology resolves developmental, reproductive and ageing transitions.** Submitted to *Nature Aging* (Analysis), 2026.

An earlier version of this work is available as a bioRxiv preprint under the title "The Principal Component Life Trajectory (PCLT): Mapping Sex-Specific Physiological Change Across the Human Lifespan". This repository contains the code for the journal version; it supersedes all earlier code.

Archived release: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)

## Overview

We mapped how routine blood physiology changes across life, from age 12 to 79, in ten cycles of the US National Health and Nutrition Examination Survey (NHANES, 1999 to 2018). Forty routinely measured blood biomarkers were standardised within survey cycle and summarised by principal component analysis of age and sex specific means, which places every age and sex on a population level curve, the Principal Component Life Trajectory (PCLT). Segmented regression of the distance between the male and female curves identifies inflection points that divide life into four physiological stages, defined by the divergence and convergence of the sexes. Each participant's position relative to the curve is decomposed into two components, displacement and dysregulation, which are related to all cause and cause specific mortality (NHANES Linked Mortality Files), to blood chemistry and DNA methylation ageing clocks, to menopause, and to behavioural, psychosocial and environmental exposures. The structure of the PCLT and its menopause findings are reproduced in the Korea National Health and Nutrition Examination Survey (KNHANES, 1998 to 2020) on 12 shared biomarkers.

Every result, figure and table in the paper is produced by the code in this repository. A validation suite compares 176 reported values with the values the code produces.

## Repository structure

```
PCLT/
├── run_all.R                 single entry point: runs every module in order
├── R/
│   ├── 00_setup.R            paths, constants and shared helpers
│   ├── 01 to 05              data assembly: file index, core panel, assay check, covariates, exposures
│   ├── 10 to 16              trajectory, life stage boundaries, rates, drivers and robustness
│   ├── 20 to 26              mortality, ageing axis checks, clocks, displacement by age
│   ├── 30 to 33              exposure screen and follow up
│   ├── 40 to 45              menopause, chronic disease and population subsets
│   ├── 50 to 53              KNHANES reproduction; decomposition of the menopausal shift
│   ├── 60 to 61              54 biomarker panel, 2013 to 2016 (Supplementary Information)
│   ├── 70_descriptives.R     aggregated descriptive tables
│   ├── 91 to 94              figures and Supplementary Tables, drawn from saved results only
│   ├── 98_validate.R         validation suite
│   └── fig_theme.R           shared figure theme and font
├── inst/dependencies/        fixed inputs (biomarker list, chronic condition items, 2013 to 2016 analyte list)
├── data/                     raw data go here (not included, see Data access)
├── output/
│   ├── results/              aggregated result objects (.rds); INDEX.csv describes each object
│   ├── figures/              all figures, PDF and PNG
│   ├── tables/               Supplementary Tables 1 to 11 (CSV)
│   ├── validation.csv        validation results
│   └── session_info.txt      R session used for the reported run
├── validation/               copy of the validated results and session from the authors' run
├── renv.lock                 package versions
├── LICENSE                   MIT licence (code only)
└── CITATION.cff              citation metadata
```

Participant level files are written to `output/derived/` and are never committed. The committed files in `output/results/` contain only aggregated quantities (estimates, intervals, binned counts and bootstrap replicates of summary statistics) and no participant identifiers.

## Data access

No survey data are included in this repository. All data are freely available from the original providers. Download them and place them as follows (paths are relative to the repository root).

| Data | Where to place | Source |
|---|---|---|
| **NHANES 1999 to 2018**, ten cycles: demographics, all laboratory and questionnaire files used, body measures (BMX), blood pressure (BPX), dietary supplement totals (DSQTOT, 2011 to 2016), and the 2013 to 2014 surplus serum PFAS file (SSPFAS_H) | `data/nhanes/<cycle>/*.xpt`, one folder per cycle named exactly `1999-2000`, `2001-2002`, ..., `2017-2018`, containing the `.xpt` files as downloaded | https://wwwn.cdc.gov/nchs/nhanes/ (Data and Documentation, select each cycle) |
| **NHANES Public Use Linked Mortality Files**, 2019 release, follow up to 31 December 2019 | `data/mortality/NHANES_<cycle>_MORT_2019_PUBLIC.dat`, the ten files for 1999_2000 to 2017_2018, file names unchanged | https://www.cdc.gov/nchs/data-linkage/mortality-public.htm (files: https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/) |
| **NHANES 1999 to 2002 DNA methylation epigenetic biomarkers** (public use file DNMEPI) | `data/dnam/DNMEPI.xpt` (or `dnmepi.sas7bdat`) | https://wwwn.cdc.gov/nchs/nhanes/dnam |
| **KNHANES 1998 to 2020** raw SAS files containing the 12 shared biomarkers and, from 2010, the menopause items | `data/knhanes/*.sas7bdat`, file names as downloaded | https://knhanes.kdca.go.kr (Korea Disease Control and Prevention Agency). Free of charge; requires registration and acceptance of the KDCA data use terms. Survey years without all 12 biomarkers are skipped automatically. |
| **KDM reference data** (BioAge implementation of Klemera and Doubal biological age, NHANES III training data) | install `BioAge` at commit `b1f9fc0` (2 April 2026): `remotes::install_github("dayoonkwon/BioAge@b1f9fc0")`, or place `R/kdm_calc.R` and `data/NHANES3.rda` from that commit in `data/bioage/`. Later versions (0.2.0 and 0.2.1, December 2026) changed the KDM code and give slightly different KDM values | https://github.com/dayoonkwon/BioAge |
| **CDC 2000 growth reference** (BMI for age, LMS parameters) | install `cdcanthro` version 0.1.3, the package archive `cdcanthro_0.1.3.tar.gz` in the repository at commit `47a3a34` (31 August 2026): `install.packages("cdcanthro_0.1.3.tar.gz", repos = NULL, type = "source")`, or place `data/cdc__ref__data.rda` from that archive in `data/cdcanthro/`. Later versions (from 0.5.1, November 2026) renamed and restructured the reference data and do not work with this code | https://github.com/CDC-DNPAO/CDCAnthro |

The NHANES files used by each module are listed in the header of that module and in `inst/dependencies/`. NHANES data are used under the NCHS Data User Agreement (https://www.cdc.gov/nchs/data_access/restrictions.htm). KNHANES data may not be redistributed; each user must obtain them from KDCA.

## Software requirements

* R 4.3.3 (the reported run used R 4.3.3 on Ubuntu 24.04; see `output/session_info.txt`).
* Package versions are pinned in `renv.lock`. To install them:

  ```r
  install.packages("renv")
  renv::restore()
  ```

  Main packages and versions: survey 4.2-1, survival 3.5-8, segmented 2.0-3, vegan 2.6-4, haven 2.5.4, dplyr 1.1.4, tidyr 1.3.1, ggplot2 3.4.4, patchwork 1.2.0, ggrepel 0.9.5, hexbin 1.28.3, mgcv 1.9-1.
* Three packages are used but are not pinned in `renv.lock`; install them separately:
  * `systemfonts` (CRAN), used to detect whether Arial is installed; without it, figures use Liberation Sans;
  * `BioAge` at commit `b1f9fc0` (GitHub, see Data access), only for the KDM clock in `R/22_clocks_blood.R`;
  * `cdcanthro` 0.1.3 (GitHub, see Data access), only for youth obesity in `R/32_obesity_youth.R`.
  The last two can be replaced by the reference files in `data/bioage/` and `data/cdcanthro/`. Use exactly these versions: they are not on CRAN, are not pinned by `renv.lock`, and their later versions give different KDM values (BioAge) or fail (cdcanthro).
* Font: the Liberation Sans font (on Debian or Ubuntu, `sudo apt install fonts-liberation`), or Arial.

### Figure font

All figure text uses one font, set by the environment variable `PCLT_FONT` (default Arial). If Arial is not installed, Liberation Sans is used. **The figures in this repository were rendered in Liberation Sans, because Arial was not available on the analysis machine. The figures submitted with the article were set in Arial.** The two fonts have identical metrics, so text size, positions and layout are the same.

## Running the analysis

From the repository root, with the data in place:

```
Rscript run_all.R
```

`run_all.R` runs every numbered module in `R/` in order (01 to 98), writes all derived data, result objects, figures and tables to `output/`, runs the validation suite, and records the session in `output/session_info.txt`.

Options (environment variables):

| Variable | Default | Purpose |
|---|---|---|
| `PCLT_NBOOT` | 1000 | Number of bootstrap replicates. Lower values (for example 100) give a quick test run; bootstrap intervals will then differ from the reported ones and the corresponding validation checks will fail. |
| `PCLT_STRICT` | 1 | Structural checks inside modules (participant counts, false discovery rate family sizes) stop the run when they fail; set to 0 to report them as warnings, for example if NHANES releases revised files. |
| `PCLT_MAX_CHUNKS` | none | Long bootstraps save their progress in `output/results/chunks_*` and resume automatically; `PCLT_MAX_CHUNKS=n` stops a module cleanly after n new chunks. |
| `PCLT_FONT` | Arial | Figure font (see above). |

### Reproducing figures and tables without the raw data

The committed result objects are sufficient to redraw every figure and table and to run the validation suite, with no survey data and no participant level derived files (tested on a clean copy: identical figures, tables and 176/176):

```r
Sys.setenv(PCLT_ROOT = getwd())
for (m in c("91_figures_main", "92_extended_data", "93_tables", "94_supplementary", "98_validate"))
  source(file.path("R", paste0(m, ".R")), local = new.env())
```

## Scripts and outputs

Figures and tables are drawn by `R/91` to `R/94` only from the saved result objects in `output/results/`. The table lists, for each output, the drawing script, the main result objects it uses and the analysis modules that produce them. `output/results/INDEX.csv` describes the contents of each result object.

| Output in the paper | File | Drawn by | Main result objects (produced by module) |
|---|---|---|---|
| Figure 1 | `Figure1.pdf` | `91_figures_main.R` | e1 (10), knhanes_compare (51) |
| Figure 2 | `Figure2.pdf` | `91_figures_main.R` | e1 (10), boundaries (11), rates (12), drivers (13), distance_band (14), menopause (40) |
| Figure 3 | `Figure3.pdf` | `91_figures_main.R` | boundaries (11), menopause (40), knhanes_compare (51), knhanes_meno (52) |
| Figure 4 | `Figure4.pdf` | `91_figures_main.R` | e1 (10), fig4b_density (16), mortality (20), mortality_crossclass (25) |
| Figure 5 | `Figure5.pdf` | `91_figures_main.R` | clocks_dnam (23) |
| Figure 6 | `Figure6.pdf` | `91_figures_main.R` | screen (30), screen_followup (31), obesity_youth (32) |
| Extended Data Fig. 1 | `ED1.pdf` | `92_extended_data.R` | e1 (10) |
| Extended Data Fig. 2 | `ED2.pdf` | `92_extended_data.R` | e0_assay (03), e1 (10) |
| Extended Data Fig. 3 | `ED3.pdf` | `92_extended_data.R` | knhanes_compare (51) |
| Extended Data Fig. 4 | `ED4.pdf` | `92_extended_data.R` | e1 (10), boundaries (11) |
| Extended Data Fig. 5 | `ED5.pdf` | `92_extended_data.R` | menopause (40), electrolyte_check (44), meno_offplane (45) |
| Extended Data Fig. 6 | `ED6.pdf` | `92_extended_data.R` | axis_checks (21) |
| Extended Data Fig. 7 | `ED7.pdf` | `92_extended_data.R` | mortality (20), mortality_cboot (24) |
| Extended Data Fig. 8 | `ED8.pdf` | `92_extended_data.R` | clocks_blood (22), clocks_dnam (23) |
| Extended Data Fig. 9 | `ED9.pdf` | `92_extended_data.R` | chronic (41) |
| Extended Data Fig. 10 | `ED10.pdf` | `92_extended_data.R` | screen (30), screen_followup (31), obesity_youth (32) |
| Supplementary Fig. 1 | `S1.pdf` | `94_supplementary.R` | e0_assay (03) |
| Supplementary Fig. 2 | `S2.pdf` | `94_supplementary.R` | rates (12) |
| Supplementary Figs 3 to 5 | `S3.pdf` to `S5.pdf` | `94_supplementary.R` | panel54 (60) |
| Supplementary Fig. 6 | `S6.pdf` | `94_supplementary.R` | chronic (41) |
| Supplementary Fig. 7 | `S7.pdf` | `94_supplementary.R` | meno_decomposition (53) |
| Supplementary Fig. 8 | `S8.pdf` | `94_supplementary.R` | boundaries (11), uniform_null (15), displacement_age (26) |
| Supplementary Table 1 | `T1_characteristics.csv` | `93_tables.R` | descriptives (70) |
| Supplementary Table 2 | `T2_core_panel.csv` | `93_tables.R` | e0_assay (03) |
| Supplementary Table 3 | `T3_harmonisation.csv` | `93_tables.R` | none (harmonisation rules written in the script) |
| Supplementary Table 4 | `T4_subsets.csv` | `93_tables.R` | descriptives (70) |
| Supplementary Table 5 | `T5_tier1_definitions.csv` | `93_tables.R` | descriptives (70), screen (30) |
| Supplementary Table 6 | `T6_tier2_chemicals.csv` | `93_tables.R` | descriptives (70) |
| Supplementary Table 7 | `T7_exposure_screen.csv` | `93_tables.R` | screen (30) |
| Supplementary Table 8 | `T8_exposure_screen_2013_2016.csv` | `93_tables.R` | screen2013 (61) |
| Supplementary Table 9 | `T9_menopause_decomposition.csv` | `93_tables.R` | meno_decomposition (53) |
| Supplementary Table 10 (a, b) | `T10_displacement_dysregulation_thirds.csv`, `T10b_crossclass_contrasts.csv` | `93_tables.R` | mortality_crossclass (25) |
| Supplementary Table 11 | `T11_footprints_by_sex.csv` | `93_tables.R` | footprint_sex (33) |
| Supplementary Table 12 (in Supplementary Note 3) | values in `output/results/meno_clocks.rds` | `42_meno_clocks.R` | meno_clocks (42) |

Figure files are in `output/figures/` (PDF with embedded text, and PNG); table files are in `output/tables/`. The Supplementary Tables submitted with the article are formatted versions of these CSV files.

## Validation

`R/98_validate.R` compares the reported values in the paper with the values obtained from the result objects and writes `output/validation.csv`. Each row gives the check, its type (estimate, interval or count), the reported value, the value obtained, the tolerance and whether it passed. Tolerances: point estimates must agree to the reported number of decimals (absolute difference at most half a unit of the last reported decimal); bootstrap interval limits within 0.01, or half a unit of the reported decimal where that is coarser; counts exactly.

Run it on its own with

```
Rscript R/98_validate.R
```

**Expected result: 176 of 176 checks pass** (118 estimates, 22 intervals, 36 counts). The validated file from the authors' run is included as `validation/validation.csv` for comparison, with the session in `validation/session_info.txt`.

## Licence

The code is released under the MIT licence (see `LICENSE`), copyright 2026 Alpine Institute. The licence covers the code only. It does not cover any data: NHANES files remain subject to the NCHS Data User Agreement, and KNHANES data remain subject to the KDCA terms of use.

## How to cite

Please cite the article and the archived code release:

* Royall L, Su Y, Baechle JJ, Stankovic A. Population level mapping of routine blood physiology resolves developmental, reproductive and ageing transitions. *Nature Aging* (submitted), 2026.
* Royall L, Su Y, Baechle JJ, Stankovic A. PCLT analysis code, version 1.0.0. Zenodo, 2026. https://doi.org/10.5281/zenodo.XXXXXXX

Citation metadata are in `CITATION.cff` (GitHub shows them under "Cite this repository").

Please also cite the data sources: NHANES (National Center for Health Statistics), the 2019 Public Use Linked Mortality Files (National Center for Health Statistics, 2022) and KNHANES (Korea Disease Control and Prevention Agency).

## Contact

Corresponding author: Ana Stankovic, Alpine Institute. Please use the GitHub issue tracker of this repository for questions about the code.
