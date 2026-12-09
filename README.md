# Cucumber phyllosphere microbiome — R plotting scripts

This repository contains the R scripts used to generate the quantitative panels
of the main figures in our manuscript, together with the source-data workbook.
All plotting code is written in R.

## Repository layout

```
.
├── data/
│   └── Supplementary Data 11.xlsx     # source data (sheets used by the scripts)
├── R/
│   ├── common.R                       # shared helpers, colours, themes
│   ├── Figure2.R ... Figure8.R        # one script per main figure
│   └── run_all.R                      # source all figure scripts
├── README.md                          # this file
└── RESPONSE_TO_REVIEWER.md            # point-by-point response (Reviewer #1)
```

Figure 6a, 6c and 6d are all contained in `R/Figure6.R`.

| Script | Panels produced |
|---|---|
| `Figure2.R` | 2a–e (alpha diversity, PCoA, Bray–Curtis, gamma diversity, variance partitioning) |
| `Figure3.R` | 3a–c (phylum composition, genera, assembly processes) |
| `Figure4.R` | 4b, 4d (OTU Venn diagrams, OTU pie charts) |
| `Figure5.R` | 5a–d (alpha diversity, PCoA, genus abundance with CI, assembly) |
| `Figure6.R` | 6a, 6c, 6d (regression with diversity, module pies, module–disease regression) |
| `Figure7.R` | 7d, 7e (white spot ratio, disease incidence after transplantation) |
| `Figure8.R` | 8a–j (composition, diversity, PCoA, distances, *Alternaria*, correlation) |

Panels that are photographs, schematic drawings, or networks built from
interaction tables (e.g. Fig. 1, Fig. 4a/4c/4e/4f, Fig. 6b, Fig. 7a–7c) are not
code-generated and therefore have no plotting script here.

## Requirements

R (tested with R ≥ 4.0) with the following packages:

- `readxl`
- `dplyr`
- `tidyr`
- `ggplot2`
- `gridExtra`

Missing packages are installed automatically when the scripts are sourced.

## How to run

The scripts locate `data/Supplementary Data 11.xlsx` relative to the repository
root, so no path editing is needed if the folder structure is kept intact.
Set the working directory to the repository root first:

```r
setwd("/path/to/Cucumber_Phyllosphere_Analysis")
source("R/run_all.R", encoding = "UTF-8")
```

To run a single figure, source its script directly, e.g.:

```r
source("R/Figure6.R", encoding = "UTF-8")
```

Generated images are written to the `figures/` directory (created
automatically). You can change the output directory with the `FIG_OUT`
environment variable, and the input workbook with `SUPP_DATA_11`:

```r
Sys.setenv(FIG_OUT = "/path/to/output")
Sys.setenv(SUPP_DATA_11 = "/path/to/other.xlsx")
source("R/run_all.R", encoding = "UTF-8")
```

## Notes

- Significance letters and several axis labels follow the original published
  figures. Regression statistics in Figure 6a/6d are recomputed from the current
  workbook, so they may differ slightly from the values in the article if the
  underlying data were updated.
- All computation uses standard, publicly available open-source R packages;
  the scripts contain no proprietary functions.
