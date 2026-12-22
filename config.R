# config.R
# Default locations follow the UK Biobank Research Analysis Platform (RAP).
# Override with environment variables when needed:
#   UKB_DATA_DIR    directory containing analysis_data.Rdata
#   UKB_RESULTS_DIR directory for analysis outputs
data_dir     <- Sys.getenv("UKB_DATA_DIR", "/mnt/project")
results_dir  <- Sys.getenv("UKB_RESULTS_DIR", "results")
temp_dir     <- file.path(results_dir, "temp")
metadata_dir <- "metadata"

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(temp_dir, recursive = TRUE, showWarnings = FALSE)
