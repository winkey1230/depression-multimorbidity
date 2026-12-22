# Depression multimorbidity network analysis

Core analysis code for the manuscript **"Bidirectional multimorbidity networks and accelerated disease transitions in people with depression"**.

## Data access

The analyses use UK Biobank data accessed through the UK Biobank Research Analysis Platform (RAP). Individual-level data are not included in this repository. The scripts expect an analysis-ready dataset named `analysis_data.Rdata` in the directory specified by `UKB_DATA_DIR` (default: `/mnt/project`). This dataset was constructed from UK Biobank phenotypes, baseline covariates, and outcome dates as described in the manuscript Methods and Supplementary Methods.

## Requirements

R (tested with R 4.5.0) and the following packages:

- `MASS`, `Rcpp`, `data.table`, `doSNOW`, `dplyr`, `glmnet`, `gtools`, `igraph`, `openxlsx`, `pbapply`, `readxl`, `snow`, `survival`, `tidyr`, `tidyverse`, `writexl`
- Base packages: `parallel`, `tools`
- A C++ compiler for `Rcpp::sourceCpp`, used by `functions/eds_rcpp.cpp` and `functions/trajectory_kernel.cpp`

Install the CRAN packages with:

```r
install.packages(c(
  "MASS", "Rcpp", "data.table", "doSNOW", "dplyr", "glmnet", "gtools",
  "igraph", "openxlsx", "pbapply", "readxl", "snow", "survival", "tidyr",
  "tidyverse", "writexl"
))
```

## Configuration

`config.R` defines the project paths:

- `data_dir`: `Sys.getenv("UKB_DATA_DIR", "/mnt/project")`
- `results_dir`: `Sys.getenv("UKB_RESULTS_DIR", "results")`
- `temp_dir`: `file.path(results_dir, "temp")`
- `metadata_dir`: `"metadata"`

Run all commands from the repository root. For example, on the RAP:

```bash
export UKB_DATA_DIR=/mnt/project
export UKB_RESULTS_DIR=/home/dnanexus/results
Rscript scripts/01_get_depression_effects.R
```

`results_dir` and `temp_dir` are created automatically when `config.R` is sourced.

## Repository layout

```
.
|-- README.md
|-- LICENSE
|-- .gitignore
|-- config.R
|-- scripts/
|   |-- 01_get_depression_effects.R
|   |-- 02_get_pair_effects.R
|   |-- 03_identify_clusters.R
|   |-- 04_mortality_decomposition_incident.R
|   |-- 05_mortality_decomposition_cumulative.R
|   |-- 06_cluster_mortality.R
|   |-- 07_multistate_cluster.R
|   |-- 08_pathway_interaction.R
|   |-- 09_extract_trajectories.R
|   `-- 10_get_mtpi.R
|-- functions/
|   |-- comorbidity-fun.R
|   |-- utils.R
|   |-- eds_rcpp.cpp
|   |-- extract-trajectories-fun.R
|   `-- trajectory_kernel.cpp
`-- metadata/
    |-- design.xlsx
    `-- cluster_names.xlsx
```

## Workflow

Run the scripts in numerical order from the repository root. Scripts read inputs from `data_dir`, `metadata_dir`, and `results_dir`, and write outputs to `results_dir`.

| Step | Script | Original script | Purpose | Main inputs | Main outputs |
|---|---|---|---|---|---|
| 01 | `scripts/01_get_depression_effects.R` | `2.get-depression-effects.R` | Estimate associations between depression and each disease | `analysis_data.Rdata` | `effect_depression_overall.Rdata`, `effect_depression_overall.csv` |
| 02 | `scripts/02_get_pair_effects.R` | `3.get-pair-effects.R` | Estimate directed disease-pair effects in the depressed (`exposure_status = 1`) or non-depressed (`exposure_status = 0`) population | `analysis_data.Rdata`, `effect_depression_overall.Rdata` | `effect_pairs_exposure1_overall.Rdata` / `.csv` (and exposure0 when requested) |
| 03 | `scripts/03_identify_clusters.R` | `4.identify_cluster.R` | Multi-resolution consensus clustering of the disease network | `effect_pairs_exposure1_overall.Rdata`, `metadata/design.xlsx` | `cluster_result.xlsx` |
| 04 | `scripts/04_mortality_decomposition_incident.R` | `4.depression-cluster-mortality-explained-by-incident.R` | Decomposition of the depression-death association (incident-disease specification) | `analysis_data.Rdata`, `cluster_result.xlsx`, `metadata/cluster_names.xlsx` | `depression-cluster-mortality-explained-by-incident.xlsx` |
| 05 | `scripts/05_mortality_decomposition_cumulative.R` | `4.depression-cluster-mortality-explained-by-baseline-incident.R` | Decomposition of the depression-death association (cumulative-disease specification) | `analysis_data.Rdata`, `cluster_result.xlsx`, `metadata/cluster_names.xlsx` | `depression-cluster-mortality-explained-by-baseline-incident.xlsx` |
| 06 | `scripts/06_cluster_mortality.R` | `5.cluster-mortality-in-depression.R` | Cluster disease-count Cox models for death within the depression population | `analysis_data.Rdata`, `cluster_result.xlsx`, `metadata/cluster_names.xlsx` | `effect_cluster_mortality.xlsx` |
| 07 | `scripts/07_multistate_cluster.R` | `6.depression-cluster-mstate.R` | Multistate models for 0-to-1 and 1-to-2 transitions within clusters | `analysis_data.Rdata`, `cluster_result.xlsx`, `metadata/cluster_names.xlsx` | `effect_depression_cluster_mstate.csv` |
| 08 | `scripts/08_pathway_interaction.R` | `6.depression-pathway-driven-interaction-BH.R` | Depression-driven pathway and interaction analysis | `analysis_data.Rdata`, `effect_pairs_exposure1_overall.Rdata` | `depression-pathway-driven-interaction.xlsx` |
| 09 | `scripts/09_extract_trajectories.R` | `7.extract-trajectories.R` | Extract disease trajectories | `analysis_data.Rdata`, `effect_depression_overall.Rdata`, `effect_pairs_exposure1_overall.Rdata` | `data_trajectory.xlsx` |
| 10 | `scripts/10_get_mtpi.R` | `7.get-mtpi.R` | Compute the Multimorbidity Trajectory Position Index (MTPI) | `analysis_data.Rdata`, `effect_pairs_exposure1_overall.Rdata`, `cluster_result.xlsx`, `metadata/design.xlsx`, `metadata/cluster_names.xlsx` | `mtpi.xlsx` |

### Notes on individual scripts

- `scripts/02_get_pair_effects.R` accepts optional command-line arguments: `Rscript scripts/02_get_pair_effects.R [sex] [exposure_status] [ncores]`. Defaults: `overall 1 10`. Use `exposure_status = 0` to analyze the non-depressed population.
- `scripts/04_mortality_decomposition_incident.R` and `scripts/05_mortality_decomposition_cumulative.R` accept optional command-line arguments: `[DEBUG_N] [N_BOOT]`.
- `scripts/08_pathway_interaction.R` accepts optional command-line arguments: `[DEBUG_N] [ncore] [variant|assemble]`. Run the `exclude` (default) and `include` variants, then run `Rscript scripts/08_pathway_interaction.R assemble` to create the combined xlsx file.

## License

Released under the MIT License. See `LICENSE`.
