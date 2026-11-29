# Meaning-based guidance of attention in rhesus monkeys during naturalistic scene viewing

This repository contains the code used to extract fixations from the eye-tracking recordings,
build the model inputs, fit the Bayesian GLMMs, and generate all figures, tables and statistics
for the manuscript listed below. The data are on Zenodo (see [Data](#data)).

## Citation

Soyuhos, O., Hayes, T. R., Hu, W., Hamel, T. P., Sevak, B., Henderson, J. M., & Chen, X. (2026).
Meaning-based guidance of attention in rhesus monkeys during naturalistic scene viewing.
*eLife*. https://doi.org/10.7554/eLife.111311

Correspondence: Xiaomo Chen (xmch@ucdavis.edu)

## Data

The data are available on Zenodo (https://doi.org/10.5281/zenodo.24639928). Download
`data.zip` and unzip it in the root of this repository, so that `data/` sits beside `code/`;
`data/README.md` describes the files.
The data include the raw EyeLink recordings, every derived table and the fitted models, so the
analyses run without refitting.

The photographs and maps of the 100 familiar scenes are not shared, because they show the
animals' housing and laboratory rooms. They are available from the corresponding author on
request. Every statistic and table can be reproduced without them; the Figure 3 and Figure S7
chunks, which draw the scenes, then keep the figures already in `figures/`.

## Repository Structure

```
├── code/
│   ├── 0_extract_fixations/     # MATLAB: EyeLink .edf files → fixation and trial tables
│   ├── 1_create_GLMM_data/      # Python: model inputs, predictor grids, scene covariates
│   └── 2_GLMM_analyses/
│       ├── GLMM_analysis.Rmd    # Main notebook: run this to reproduce the paper
│       ├── GLMM_analysis.html   # Report of the last full knit, with every figure and statistic
│       ├── helper_fun/          # io/, modeling/ and plotting/ functions
│       └── renv.lock            # Exact versions of the R packages
├── figures/                     # All generated figures (PNG and PDF)
└── data/                        # From Zenodo (not in this repository)
```

Folders and notebooks use the animals' names: `Vennie` is Monkey V and `Isaac` is Monkey I.

## How to Run

Only stage 2 needs to be run; the outputs of stages 0 and 1 are included in the data.

1. Clone this repository and unzip the data into it (see [Data](#data)).
2. Install the R packages listed under [Requirements](#requirements), or restore the exact
   environment: from `code/2_GLMM_analyses/`, run `renv::activate()` and `renv::restore()`.
   Do not run `renv::snapshot()`, which would drop the packages the notebook loads from the
   lockfile.
3. Open `code/2_GLMM_analyses/GLMM_analysis.Rmd` in RStudio and click Knit, or run
   `rmarkdown::render("GLMM_analysis.Rmd")` from that folder. The knit loads the fitted models
   instead of refitting them and takes about 5 to 20 minutes. Figures are written to `figures/`
   and the report to `GLMM_analysis.html`.

To read the results without running anything, open `code/2_GLMM_analyses/GLMM_analysis.html`.

Stages 0 and 1 can be rerun from their own folders: the MATLAB scripts `cclab_edf_to_csv.m` and
`extract_trial_state.m` in `code/0_extract_fixations/`, then, in `code/1_create_GLMM_data/`, the
notebooks `create_GLMM_data_<Monkey>.ipynb` followed by the scripts in `whole_image/`,
`sampling_sensitivity/` and `scene_covariates/`. Stage 1 reads the photographs or maps of every
scene, so it needs the familiar scenes.

## Figures and Tables

| File in `figures/` | Figure | Content |
|---|---|---|
| `figure_1b` | 1B | Example scene with fixated and non-fixated samples and the predictor maps |
| `figure_1_cd` | 1C–D | Predictor distributions |
| `figure_2_abcd` | 2A–D | Fixation model coefficients and marginal effects |
| `figure_2_efgh` | 2E–H | Model fit and incremental R² |
| `figure_3` | 3 | Meaning × salience interaction, with example 3° windows |
| `figure_4_bc` | 4B–C | Familiarity model coefficients |
| `figure_4_defghi` | 4D–I | Familiarity interactions |
| `figure_5` | 5 | Engagement |
| `figure_S1` | S1 | Scene-inclusion diagnostics |
| `figure_S2` | S2 | Predictor multicollinearity |
| `figure_S3` | S3 | Fixation model across sampling scales |
| `figure_S4` | S4 | Fixation density over the whole image |
| `figure_S5` | S5 | Temporal model across fixation order |
| `figure_S6` | S6 | Held-out prediction: cross-validation over scenes |
| `figure_S7` | S7 | Example scenes: fixation density and model prediction |
| `figure_S8` | S8 | Dominance analysis |
| `figure_S9` | S9 | Matching the familiar and unfamiliar scene sets |
| `figure_S10` | S10 | Familiarity model before and after content matching |
| `figure_S11` | S11 | Engagement by familiarity |
| `figure_S12` | S12 | Engagement effects in the first 10 fixations of each trial |

Tables 1, S1, S2 and S5–S7 are printed in the report; Tables S3 and S4 are also written to
`data/recordings/pooled/secondary_data/`. Figures 1A (task) and 4A (example scenes) are not made
by the code. Figure 1B is drawn by a block of the notebook that is disabled by default, because
it reads the maps through Python (`reticulate`) and shows a familiar scene.

## Requirements

- R (tested with 4.4.1) and RStudio (recommended; it includes pandoc, which knitting needs).

```r
install.packages(c(
  "bayestestR", "brms", "car", "cowplot", "forcats", "ggforce", "ggsignif",
  "highs", "imager", "knitr", "magick", "MatchIt", "patchwork", "png",
  "posterior", "RColorBrewer", "reshape2", "reticulate", "rmarkdown",
  "stringr", "tidybayes", "tidyverse", "viridis"
))
```

- Stage 1 (optional): Python with numpy, pandas, opencv, scipy, matplotlib, seaborn and tqdm;
  `clutter_rosenholtz.py` also needs pyrtools and scikit-image. `GLMM_data.csv` is reproduced
  byte for byte under numpy 1.26.4, pandas 2.3.1, opencv 4.12.0 and scipy 1.12.0.
- Stage 0 (optional): MATLAB (tested with R2023a). The bundled Edf2Mat converter needs the
  Visual C++ 2008 and 2015 redistributables on Windows (see its README) and a folder path
  shorter than 260 characters.

## License

Copyright © 2026 the authors of the article. This repository is licensed under the GNU General
Public License v3.0; see `LICENSE`. Third-party code and the data keep their own terms:

- `code/0_extract_fixations/edf-converter-master/` (Edf2Mat) and
  `code/1_create_GLMM_data/scene_covariates/visual-clutter-main/` (visual-clutter): MIT License,
  see their LICENSE files.
- The data on Zenodo are shared so that the results can be reproduced and verified; any other use
  requires prior written permission from the authors (see `data/LICENSE`).
- The figures in `figures/` can be reused under the license of the published article.
