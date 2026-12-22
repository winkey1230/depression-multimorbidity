###############################################################################
############### Extract disease trajectories
## Updated October 2026: rerun with the updated analysis_data and effect files; methods and parameters unchanged
##   - Output the number of trajectories and elapsed time for each trajectory length
##   - Removed unused summary code at the end of the previous version
###############################################################################
library(tidyverse)
library(writexl)
source("config.R")
source("functions/extract-trajectories-fun.R")
load(file.path(data_dir, "analysis_data.Rdata"))

sex <- "overall"
n_at_least <- 100
exposure_status <- 1

coef_type_target <- "coef_BIC_lambda"
data_effect_pair <- load(file = file.path(results_dir, paste0("effect_pairs_exposure", exposure_status, "_", sex, ".Rdata"))) %>% get %>%
  filter(coef_type == coef_type_target | is.na(coef_type)) %>%
  filter(n_event >= n_at_least & !is.na(coef_type)) %>%
  rename(p_effect = `Pr(>|z|)`, HR = `exp(coef)`) %>%
  filter(p_effect < 0.05/nrow(.)) %>%
  filter(HR > 1) %>%
  select(first_D, second_D)

data_effect_exposure <- load(file = file.path(results_dir, paste0("effect_depression_", sex, ".Rdata"))) %>% get %>%
  filter(coef_type == coef_type_target | is.na(coef_type)) %>%
  filter(n_event >= n_at_least & !is.na(coef_type)) %>%
  rename(p_effect = `Pr(>|z|)`, HR = `exp(coef)`) %>%
  filter(p_effect < 0.05/nrow(.)) %>%
  filter(HR > 1) %>%
  select(first_D, second_D)

data_target_pair <- rbind(data_effect_exposure, data_effect_pair)

edges_all <- unique(data_target_pair)
cat(sprintf("Edges: %d | nodes: %d | depression out-degree: %d\n",
            nrow(edges_all),
            length(unique(c(edges_all$first_D, edges_all$second_D))),
            sum(edges_all$first_D == "depression")))

# ----------------------------------------------------------------------------
# Run trajectory lengths 2, 3, 4 and 5 sequentially
# ----------------------------------------------------------------------------
start_disease <- "depression"
n_minimum <- 10
trace_step <- 200
max_trajectories <- Inf

# Shift the start date to retain participants with baseline depression
analysis_data$start_date <- analysis_data$date_recruitment-1

run_traj <- function(L, prev = NULL) {
  t0 <- Sys.time()
  cat(sprintf("\n=== length %d ===\n", L))
  args <- list(Ddata = data_target_pair, idata = analysis_data, length = L,
               start_date = "start_date",
               max_trajectories = max_trajectories,
               n_minimum = n_minimum, trace_step = trace_step,
               start_disease = start_disease)
  if (!is.null(prev)) args$data_traj_previous <- prev[, paste0("D", 1:(L - 1))]
  res <- do.call(extract_trajectory, args)
  cat(sprintf("[length %d] kept = %d rows | elapsed = %.1f min\n",
              L, nrow(res),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (nrow(res) == 0) stop(sprintf("length %d returned 0 trajectories", L))
  res
}

data_trajectory2 <- run_traj(2)
data_trajectory3 <- run_traj(3, data_trajectory2)
data_trajectory4 <- run_traj(4, data_trajectory3)
data_trajectory5 <- run_traj(5, data_trajectory4)

write_xlsx(x = list(length2 = data_trajectory2, length3 = data_trajectory3,
                    length4 = data_trajectory4, length5 = data_trajectory5),
           path = file.path(results_dir, "data_trajectory.xlsx"))
cat(sprintf("\nSaved: %s\n", file.path(results_dir, "data_trajectory.xlsx")))
