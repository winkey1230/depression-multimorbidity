################################################################################
## Association between cumulative cluster disease counts and death in people with depression
## Time-varying Cox model: cluster disease counts accumulate over time from recruitment
## Restricted to people with depression (depression_event == 1, including prevalent depression at recruitment)
## Sensitivity analysis: mutual adjustment for clusters (pairwise models)
## ---------------------------------------------------------------------------
## October 2026 update:
##   - Cluster definitions now come from results/cluster_result.xlsx (M1-M9 + U), plus global
##   - Estimate effects within the depression population only; non-depressed participants are no longer included
##   - Removed the depression variable and the depression x cluster-count interaction term
##   - Output: results/effect_cluster_mortality.xlsx (single_cluster + pairwise)
##   - Renamed from 5.cluster-mortality.R
################################################################################
library(tidyverse)
library(data.table)
library(survival)
library(readxl)
library(writexl)

source("config.R")

DEBUG_N <- Inf  # Debug sample size; set to Inf to run the full sample
# Optional command-line override: Rscript scripts/06_cluster_mortality.R [DEBUG_N]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1 && !is.na(suppressWarnings(as.numeric(args[1]))))
  DEBUG_N <- as.numeric(args[1])

load(file.path(data_dir, "analysis_data.Rdata"))
dt <- as.data.table(analysis_data)

ps_vars <- c("age_at_recruitment","alcohol_status","Townsend_deprivation",
             "household_income","education","ethnic","smoking_status","smoking_positive",
             "met_minutes","BMI","waist","diet_total_score")

# ---- 0. Restrict to the depression population ----
n_all <- nrow(dt)
dt <- dt[depression_event == 1]
cat(sprintf("Depression population: %d of %d participants (%.1f%%)\n",
    nrow(dt), n_all, 100 * nrow(dt) / n_all))

# Debug sampling
if (is.finite(DEBUG_N) && nrow(dt) > DEBUG_N) {
  set.seed(42)
  dt <- dt[sample(.N, DEBUG_N)]
  cat(sprintf("DEBUG: sampled %d participants\n", nrow(dt)))
}

# ---- 1. Load cluster definitions (M1-M9 + U) ----
cluster_def <- as.data.frame(read_xlsx(file.path(results_dir, "cluster_result.xlsx"), sheet = "clusters"))
clusters <- split(cluster_def$disease, cluster_def$cluster)
global_id <- "global"
clusters[[global_id]] <- unique(cluster_def$disease)   # global = union of all clustered diseases

mod_ids  <- sort(unique(cluster_def$cluster[cluster_def$status == "module"]))
uncl_ids <- sort(unique(cluster_def$cluster[cluster_def$status != "module"]))
cox_clusters <- c(mod_ids, uncl_ids)   # 10 clusters (excluding global)

# Readable cluster names
name_tbl  <- as.data.frame(read_xlsx(file.path(metadata_dir, "cluster_names.xlsx"), sheet = "cluster_names"))
label_map <- setNames(name_tbl$name_en, name_tbl$cluster)
label_map[[global_id]] <- "Global"

# Disease -> cluster assignment (each disease belongs to one cluster)
disease_to_cluster <- setNames(cluster_def$cluster, cluster_def$disease)

all_clusters <- sort(unique(cluster_def$cluster))
single_cl <- names(which(lengths(clusters) == 1))
if (length(single_cl) > 0)
  cat(sprintf("Single-disease clusters (skipped in Cox): %s\n",
      paste(single_cl, collapse = ", ")))
cox_clusters <- setdiff(cox_clusters, single_cl)

cat(sprintf("Clusters: %s (+ global)\n", paste(cox_clusters, collapse = ", ")))

# ---- 2. Melt disease events into a long-format event stream ----
cat("Melting disease events...\n")
all_diseases <- names(disease_to_cluster)
event_cols <- paste0(all_diseases, "_event")
date_cols  <- paste0(all_diseases, "_date")

valid <- event_cols %in% names(dt) & date_cols %in% names(dt)
event_cols <- event_cols[valid]
date_cols  <- date_cols[valid]
diseases_valid <- gsub("_event$", "", event_cols)

event_list <- vector("list", length(event_cols))
for (i in seq_along(event_cols)) {
  ec <- event_cols[i]; dc <- date_cols[i]
  rows <- which(dt[[ec]] == 1)
  if (length(rows) == 0) next
  event_list[[i]] <- data.table(
    Participant_ID = dt$Participant_ID[rows],
    diag_day = as.numeric(difftime(dt[[dc]][rows],
                                   dt$date_recruitment[rows], units = "days")),
    disease = diseases_valid[i]
  )
}
events <- rbindlist(event_list, use.names = TRUE)
events <- events[!is.na(diag_day)]           # Includes diseases diagnosed at recruitment
events[, cluster := disease_to_cluster[disease]]
events <- events[!is.na(cluster)]
setorder(events, Participant_ID, diag_day)
cat(sprintf("Events: %d\n", nrow(events)))

# ---- 3. Build time intervals for each person ----
cat("Building intervals...\n")
keep_vars <- c("Participant_ID", "region", "is_urban", "is_female", ps_vars,
               "death_date", "death_event", "date_recruitment")
surv <- dt[, ..keep_vars]
surv[, `:=`(
  end_day = as.numeric(difftime(death_date, date_recruitment, units = "days")),
  death   = death_event
)]
surv <- surv[end_day > 0 & !is.na(end_day)]
cat(sprintf("Analytic participants: %d, deaths: %d\n", nrow(surv), sum(surv$death)))

# Split points = diagnosis dates (depression status is no longer a time-varying variable, so no split at dep_day)
splits <- events[Participant_ID %in% surv$Participant_ID,
                 .(Participant_ID, split_day = diag_day)]
splits <- splits[split_day > 0 &
                 split_day < surv$end_day[match(splits$Participant_ID, surv$Participant_ID)]]
splits <- unique(splits)

int_points <- rbind(
  splits[, .(Participant_ID, t = split_day)],
  surv[, .(Participant_ID, t = 0)],
  surv[, .(Participant_ID, t = end_day)]
)
int_points <- unique(int_points)
setorder(int_points, Participant_ID, t)
int_points[, `:=`(
  tstart = t,
  tstop  = shift(t, type = "lead")
), by = Participant_ID]
intervals <- int_points[!is.na(tstop) & tstop > tstart]
intervals[, t := NULL]

# Merge covariates and death indicator
cov_cols <- c("region", "is_urban", "is_female", ps_vars)
surv_cov <- surv[, c("Participant_ID", "end_day", "death", cov_cols), with = FALSE]
intervals <- merge(intervals, surv_cov, by = "Participant_ID", all.x = TRUE)
intervals[, death_event_interval := 0L]
intervals[tstop == end_day & death == 1, death_event_interval := 1L]
cat(sprintf("Intervals: %d\n", nrow(intervals)))

# ---- 4. Compute cumulative cluster counts for each interval ----
cat("Computing cumulative cluster counts...\n")
for (ci in all_clusters) {
  ccol <- paste0("C_", ci)
  ci_events <- events[cluster == ci, .(Participant_ID, diag_day)]
  cnt <- ci_events[intervals, on = .(Participant_ID, diag_day <= tstart),
                   .N, by = .EACHI]
  intervals[, (ccol) := cnt$N]
}
cluster_cols <- paste0("C_", all_clusters)
intervals[, C_global := rowSums(.SD), .SDcols = cluster_cols]

# ---- 5. Cluster-specific Cox models (depression population only, no interaction terms) ----
cat("\nRunning Cox models (depression population)...\n")
ps_formula <- paste(ps_vars, collapse = " + ")
strata_formula <- "strata(region, is_urban, is_female)"
# Multiple intervals per person are correlated; use person-clustered robust standard errors
robust_term <- " + cluster(Participant_ID)"
dt_fit <- as.data.frame(intervals)

extract_fit <- function(fit, term) {
  sm <- summary(fit)$coefficients
  ci_fit <- tryCatch(confint(fit), error = function(e) NULL)
  if (!(term %in% rownames(sm))) return(c(NA, NA, NA, NA))
  hr <- unname(exp(sm[term, "coef"]))
  p  <- unname(sm[term, "Pr(>|z|)"])
  ci <- if (!is.null(ci_fit) && term %in% rownames(ci_fit))
    unname(exp(ci_fit[term, ])) else c(NA, NA)
  c(hr, ci[1], ci[2], p)
}

results <- data.frame()

fit_one <- function(ccol, ci_label, nd) {
  form <- as.formula(paste0(
    "Surv(tstart, tstop, death_event_interval) ~ ", ccol,
    " + ", ps_formula, " + ", strata_formula, robust_term))
  fit <- tryCatch(coxph(form, data = dt_fit), error = function(e) NULL)
  if (is.null(fit)) {
    cat(sprintf("  %s: model failed\n", ccol))
    return(data.frame(cluster = ci_label$id, cluster_label = ci_label$label,
                      n_diseases = nd, HR = NA, CI_low = NA, CI_high = NA, p = NA,
                      stringsAsFactors = FALSE))
  }
  v <- extract_fit(fit, ccol)
  cat(sprintf("  %-10s HR=%.3f [%.3f-%.3f] p=%.4g\n",
              ci_label$id, v[1], v[2], v[3], v[4]))
  data.frame(cluster = ci_label$id, cluster_label = ci_label$label, n_diseases = nd,
             HR = unname(round(v[1], 3)), CI_low = unname(round(v[2], 3)),
             CI_high = unname(round(v[3], 3)), p = unname(round(v[4], 4)),
             stringsAsFactors = FALSE)
}

for (ci in cox_clusters) {
  lab <- unname(label_map[ci]); if (is.na(lab)) lab <- ci
  results <- rbind(results, fit_one(paste0("C_", ci),
                                    list(id = ci, label = lab),
                                    length(clusters[[ci]])))
}

# global cluster
results <- rbind(results, fit_one("C_global",
                                  list(id = global_id, label = "Global"),
                                  length(unique(cluster_def$disease))))

# ---- 6. Pairwise mutual adjustment of two clusters (same depression population) ----
cat("\nPairwise-adjusted models (depression population)...\n")
results_pair <- data.frame()
K <- length(cox_clusters)
cat(sprintf("Fitting %d pairwise models...\n", K * (K - 1) / 2))

add_pair <- function(target, adjust, fit, term) {
  if (is.null(fit) || !(term %in% rownames(summary(fit)$coefficients))) {
    return(data.frame(target_cluster = target, adjust_cluster = adjust,
                      coef = NA, SE = NA, HR = NA, CI_low = NA, CI_high = NA,
                      p_value = NA, stringsAsFactors = FALSE))
  }
  sm <- summary(fit)$coefficients
  ci_fit <- tryCatch(confint(fit), error = function(e) NULL)
  ci <- if (!is.null(ci_fit) && term %in% rownames(ci_fit))
    unname(exp(ci_fit[term, ])) else c(NA, NA)
  # With robust variance, summary() provides a "robust se" column, consistent with CI/p
  se_val <- if ("robust se" %in% colnames(sm)) sm[term, "robust se"] else sm[term, "se(coef)"]
  data.frame(target_cluster = target, adjust_cluster = adjust,
             coef = unname(sm[term, "coef"]), SE = unname(se_val),
             HR = unname(round(exp(sm[term, "coef"]), 3)),
             CI_low = unname(round(ci[1], 3)), CI_high = unname(round(ci[2], 3)),
             p_value = unname(round(sm[term, "Pr(>|z|)"], 4)),
             stringsAsFactors = FALSE)
}

for (i_idx in seq_len(K - 1)) {
  for (j_idx in (i_idx + 1):K) {
    ci <- cox_clusters[i_idx]; cj <- cox_clusters[j_idx]
    ccol_i <- paste0("C_", ci); ccol_j <- paste0("C_", cj)
    form_pair <- as.formula(paste0(
      "Surv(tstart, tstop, death_event_interval) ~ ", ccol_i, " + ", ccol_j,
      " + ", ps_formula, " + ", strata_formula, robust_term))
    fit <- tryCatch(coxph(form_pair, data = dt_fit), error = function(e) NULL)
    if (is.null(fit)) cat(sprintf("  pair %s-%s failed\n", ci, cj))
    results_pair <- rbind(results_pair,
                          add_pair(ci, cj, fit, ccol_i),
                          add_pair(cj, ci, fit, ccol_j))
  }
}

# Unadjusted rows (adjust_cluster = NA)
cat("Fitting unadjusted models...\n")
for (ci in cox_clusters) {
  ccol <- paste0("C_", ci)
  form_unadj <- as.formula(paste0(
    "Surv(tstart, tstop, death_event_interval) ~ ", ccol,
    " + ", ps_formula, " + ", strata_formula, robust_term))
  fit <- tryCatch(coxph(form_unadj, data = dt_fit), error = function(e) NULL)
  results_pair <- rbind(results_pair, add_pair(ci, NA, fit, ccol))
}

# ---- 7. Output ----
print(results)
if (is.finite(DEBUG_N)) {
  dir.create(temp_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(temp_dir, "effect_cluster_mortality_debug.xlsx")
} else {
  out_file <- file.path(results_dir, "effect_cluster_mortality.xlsx")
}
write_xlsx(list(single_cluster = results, pairwise = results_pair), out_file)
cat(sprintf("\nSaved: %s\n", out_file))
