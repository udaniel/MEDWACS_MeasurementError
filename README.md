# Code for Figures 2 to 5

This folder reproduces Figures 2 to 5 of the paper on measurement error in the self-measured inputs of MEDWACS
(Machineborne Early Diabetic Warning And Control System). Figure 1 is a study-design diagram and has no code.

| Figure | What it shows | Files in `figures/` |
|---|---|---|
| 2 | ROCAUC of MEDWACS and MEDWACS-6 without error, overall and in 19 subgroups of the internal test set | `Figure2_subgroup_rocauc` |
| 3 | Change in calibration-in-the-large under systematic bias in height (A) and in upper leg length (ULL) and arm circumference (AC) (B) | `Figure3_calibration_heatmap` |
| 4 | ROCAUC lost under random error in height and in ULL and AC | `Figure4_discrimination_random_error` |
| 5 | Decision curves without error and under ULL and AC error | `Figure5_dca` |

Each figure is saved as PNG (300 dpi) and PDF. The `figures/` folder holds the output of a full run.

## Contents

| Path | What it is |
|---|---|
| `reproduce_figures.R` | The script: packages, settings, data and models, helper functions, then one section per figure |
| `data/analysis_data.rds` | The cleaned data that the figures need (see Data) |
| `models/warning_system_all.rds` | MEDWACS, the published model (age, gender, systolic blood pressure, waist circumference, BMI, ULL, AC) |
| `models/warning_system_6param.rds` | MEDWACS-6, the comparator (height instead of ULL and AC), trained with the training data, folds and algorithm of MEDWACS |
| `figures/` | The figures from a full run |

## Requirements

R 4.6.2 and these CRAN packages (the versions used for the paper):

| Package | Version | Used for |
|---|---|---|
| dplyr, tidyr, purrr | 1.2.1, 1.3.2, 1.2.2 | Data handling |
| ggplot2, patchwork | 4.0.3, 1.3.2 | Figures |
| ragg | 1.5.2 | PNG files |
| caret, nnet | 7.0-1, 7.3-21 | Predictions of the two models (nnet 7.3-21 comes with R 4.6.2) |
| rsample | 1.3.2 | The bootstrap resamples of the paper |

The script installs missing packages from CRAN and prints a note when an installed version differs from this list.
Other versions usually work, but they can change the numbers or the look of a figure. The simulations run on several
R processes (package `parallel`, part of R).

## How to run

The easiest way is RStudio. On the GitHub page of this repository, click Code, then Download ZIP, and unzip the folder.
Open `reproduce_figures.R` in RStudio and run it line by line, or click Source to run it all at once. For the quick
test, set `QUICK <- TRUE` in section 2 of the script first.

When you run the script line by line, it finds its folder from the file in the active editor tab, using the
`rstudioapi` package. If that package is not installed, install it with `install.packages("rstudioapi")`, or choose
Session > Set Working Directory > To Source File Location before you start. VS Code with the R extension works the
same way. In other editors, set the working directory to this folder first.

You can also run the script from a terminal, from any folder. It switches to its own folder, where `data/` and
`models/` are, and saves the figures there.

```sh
Rscript reproduce_figures.R            # full run, as in the paper
Rscript reproduce_figures.R --quick    # quick test
```

Section 2 of the script also sets the number of bootstrap resamples (`N_BOOT`, 1,000 in the paper), the number of
random-error replicates per dataset (`N_REPS`, 1,000 in the paper) and the number of parallel R processes (`N_WORKERS`,
the number of cores minus 2, up to 16).

On the development machine (Windows 11, 22 logical cores, 16 parallel processes), the full run takes about 17 minutes
and the quick test about 1 minute. With fewer parallel processes the full run takes longer, but the numbers do not
change. The quick test uses 20 resamples and 20 replicates and saves its figures in `figures_quick/`, so it leaves
`figures/` untouched. It only checks that the script runs; its numbers are noisy and differ from the paper's.

With the default settings the script reproduces the numbers in the paper. It uses the paper's seeds: seed 27 for the
bootstrap resamples (`rsample::bootstraps`), as in the original MEDWACS paper, and a separate seed for each random-error
replicate and resample, so the results do not depend on the number of parallel processes. On the development machine,
with R 4.6.2 and the package versions above, the four PNG files are identical to the paper's figures. Other operating
systems or package versions can give very small numerical differences, and other fonts can change the look of the
figures slightly.

## Data

- NHANES (National Health and Nutrition Examination Survey), US Centers for Disease Control and Prevention (CDC); public
  data. Internal test set: the 30% of the NHANES 1988-2018 derivation data of the original MEDWACS paper that was held
  out (n=5,236). External dataset #1: NHANES 2021-2023 (n=3,043).
- KNHANES 2023 (Korea National Health and Nutrition Examination Survey), Korea Disease Control and Prevention Agency.
  External dataset #2 (n=5,492).
- The cleaned datasets and the published MEDWACS model are those of the original MEDWACS repository,
  <https://github.com/udaniel/MEDWACS> (`nhanes_all_prep.rds`, `NHANES_2023_final.rds`, `knhanes_2023_final.rds`,
  `warning_system_all.rds`; the files used for the paper are identical to those in the repository).

`data/analysis_data.rds` is a reduced copy of the paper's analysis data: a list of three data frames (`test`,
`nhanes2023`, `knhanes2023`) with only the columns that the figures need, in the row order of the analysis (the
bootstrap resamples and the random errors depend on the row order). It leaves out the training set, which the figures do
not use, and the respondent identifiers. The internal test set has four extra columns for the subgroups of Figure 2,
taken from the NHANES derivation data of the original repository.

| Column | Meaning |
|---|---|
| `RIDAGEYR` | Age (years) |
| `RIAGENDR` | Gender (1 male, 2 female) |
| `VNAVEBPXSY` | Systolic blood pressure (mmHg) |
| `BMXARMC` | Arm circumference, AC (cm) |
| `BMXBMI` | Body mass index (kg/m2) |
| `BMXLEG` | Upper leg length, ULL (cm); estimated in KNHANES, which did not measure it |
| `BMXWAIST` | Waist circumference (cm) |
| `BMXHT` | Height (cm) |
| `binarize_diab` | Outcome: `X1` prediabetes or diabetes (fasting plasma glucose >= 100 mg/dL or glycohemoglobin >= 5.7%), `X0` neither |
| `RIDRETH1` | Test set only. Ethnicity: 1 Mexican American, 2 Other Hispanic, 3 Non-Hispanic White, 4 Non-Hispanic Black, 5 Other race, including multiracial |
| `LBXCOT` | Test set only. Serum cotinine (ng/mL) |
| `INDFMPIR` | Test set only. Poverty income ratio |
| `DMDEDUC2` | Test set only. Education: 1 to 3 up to high school graduation, 4 and 5 higher education |

## Not included

Data cleaning and model training are not part of this folder. The analysis data were made from the files of the
original repository: the 70/30 split of the NHANES derivation data as in the original paper (seed 123); height for
NHANES 2021-2023 added from the NHANES body measures file (BMX_L); and ULL for KNHANES 2023 estimated with the linear
regression of the original paper (age, gender, systolic blood pressure, AC, waist circumference, BMI and height), so the
error added to ULL in KNHANES is error on an estimated value. MEDWACS-6 was trained once for the paper; this folder
holds the trained model. The tables, the supplementary figures and Figure 1 are not made here.

## License

The code is released under the MIT License (see `LICENSE`). The data in `data/` come from NHANES and KNHANES and remain
under the terms of those sources (see Data).
