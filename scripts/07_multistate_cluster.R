################################################################################
## Multistate model: effect of depression on 0->1 and 1->2 transitions within clusters
## Following Qiao et al. (2022, J Affect Disord), counting-process Cox model
## Exclude participants with depression before or at recruitment
## Exclude participants who already had a disease-state transition at recruitment, i.e., had a disease in the cluster
## ---------------------------------------------------------------------------
## October 2026 update (aligned with the new data and cluster results):
##   - Cluster definitions now come from results/cluster_result.xlsx (sheet clusters): M1-M9 + U
##   - U (unclassified, 59 diseases) is included as the 10th cluster
##   - global = union of all clustered diseases (135 diseases)
##   - Added cluster_label to the output (from results/cluster_names.xlsx; global is labeled Global)
##   - DEBUG_N defaults to Inf (full sample); a small-sample validation run can be set from the command line
##   - Seed for same-day diagnosis perturbation is fixed per cluster for reproducibility
##   - Person-clustered robust standard errors: cluster(Participant_ID)
################################################################################
library(data.table)
library(readxl)
library(survival)

source("config.R")

DEBUG_N <- Inf
# Optional command-line override: Rscript scripts/07_multistate_cluster.R [DEBUG_N]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1 && !is.na(suppressWarnings(as.numeric(args[1]))))
  DEBUG_N <- as.numeric(args[1])

# ---- 1. Load data ----
cat("Loading data...\n")
load(file.path(data_dir, "analysis_data.Rdata"))
dt <- as.data.table(analysis_data)
if (is.finite(DEBUG_N) && nrow(dt) > DEBUG_N) {
  set.seed(42); dt <- dt[sample(.N, DEBUG_N)]
  cat(sprintf("DEBUG: sampled %d participants\n", nrow(dt)))
}

# Exclude participants with depression before or at recruitment (new-user design)
n_before <- nrow(dt)
dt <- dt[depression_date > date_recruitment | depression_event == 0]
cat(sprintf("Excluded %d prevalent depression cases, %d remaining\n",
    n_before - nrow(dt), nrow(dt)))

# ---- 2. Load cluster definitions (M1-M9 + U) ----
cluster_def <- as.data.frame(read_xlsx(
  file.path(results_dir, "cluster_result.xlsx"), sheet = "clusters"))
clusters <- split(cluster_def$disease, cluster_def$cluster)

# global = union of all clustered diseases
global_id <- "global"
clusters[[global_id]] <- unique(cluster_def$disease)

# Row order: M1..M9 (module) -> U (unclassified) -> global
mod_ids <- sort(unique(cluster_def$cluster[cluster_def$status == "module"]))
uncl_ids <- sort(unique(cluster_def$cluster[cluster_def$status != "module"]))
cox_clusters <- c(mod_ids, uncl_ids, global_id)

# Readable cluster names (cluster_names.xlsx: cluster + name_en)
name_tbl <- as.data.frame(read_xlsx(
  file.path(metadata_dir, "cluster_names.xlsx"), sheet = "cluster_names"))
label_map <- setNames(name_tbl$name_en, name_tbl$cluster)
label_map[[global_id]] <- "Global"

cat(sprintf("Loaded %d clusters (%s), %d clustered diseases\n",
    length(cox_clusters), paste(cox_clusters, collapse = ", "),
    length(unique(cluster_def$disease))))

# ---- 3. Censoring dates ----
dt[, date_censor := fcase(
  region == "England",  as.Date("2023-03-31"),
  region == "Scotland", as.Date("2022-08-31"),
  region == "Wales",    as.Date("2016-12-31"))]

ps_vars <- c("age_at_recruitment","alcohol_status","Townsend_deprivation",
             "household_income","education","ethnic","smoking_status",
             "smoking_positive","met_minutes","BMI","waist","diet_total_score")
ps_formula <- paste(ps_vars, collapse = " + ")
strata_formula <- "strata(region, is_urban, is_female)"

# Follow-up end day and depression day (independent of cluster; computed once outside the loop)
end_day_vec <- as.numeric(difftime(
  pmin(dt$date_censor, dt$death_date, na.rm = TRUE),
  dt$date_recruitment, units = "days"))
dep_day_vec <- ifelse(dt$depression_event == 1,
  as.numeric(difftime(dt$depression_date, dt$date_recruitment, units = "days")),
  Inf)

# ---- 4. Exclude single-disease clusters (none in the current version; retained as a safeguard) ----
single_cl <- names(which(lengths(clusters) == 1))
cox_clusters <- setdiff(cox_clusters, single_cl)
if (length(single_cl) > 0)
  cat(sprintf("Skipping single-disease clusters: %s\n", paste(single_cl, collapse = ", ")))

# ---- 5. Build the multistate model for each cluster ----
results <- data.frame()

for (ci_idx in seq_along(cox_clusters)) {
  ci <- cox_clusters[ci_idx]
  set.seed(42 + ci_idx)   # Fixed seed per cluster for same-day diagnosis perturbation
  diseases_ci <- clusters[[ci]]
  ci_label <- unname(label_map[ci])
  if (is.na(ci_label)) ci_label <- ci
  cat(sprintf("\n=== %s (%s, %d diseases) ===\n", ci, ci_label, length(diseases_ci)))

  event_cols <- paste0(diseases_ci, "_event")
  date_cols <- paste0(diseases_ci, "_date")
  valid <- event_cols %in% names(dt) & date_cols %in% names(dt)
  event_cols <- event_cols[valid]
  date_cols <- date_cols[valid]

  # Exclude participants with disease before or at recruitment (new-user design, per cluster)
  # Mask sentinel dates with the event flag (disease-free dates store the censoring date rather than NA)
  n_diag_at_recruit <- integer(nrow(dt))
  for (j in seq_along(date_cols)) {
    d <- as.numeric(difftime(dt[[date_cols[j]]], dt$date_recruitment, units = "days"))
    n_diag_at_recruit <- n_diag_at_recruit +
      as.integer(!is.na(d) & dt[[event_cols[j]]] == 1 & d <= 0)
  }
  at_risk <- which(n_diag_at_recruit == 0)
  cat(sprintf("  Excluding %d with prevalent disease, %d at risk\n",
      nrow(dt) - length(at_risk), length(at_risk)))

  # Diagnosis-day matrix: at-risk rows only (event=0 set to NA)
  date_mat <- matrix(NA_real_, length(at_risk), length(date_cols))
  for (j in seq_along(date_cols)) {
    d <- as.numeric(difftime(dt[[date_cols[j]]][at_risk],
                             dt$date_recruitment[at_risk], units = "days"))
    date_mat[, j] <- ifelse(dt[[event_cols[j]]][at_risk] == 1, d, NA_real_)
  }

  id_at      <- dt$Participant_ID[at_risk]
  dep_day_at <- dep_day_vec[at_risk]
  end_day_at <- end_day_vec[at_risk]

  # Build intervals for each person
  build_rows <- function(ii) {
    diag_days <- sort(na.omit(date_mat[ii, ]))
    # Perturb same-day diagnoses
    dups <- duplicated(diag_days)
    if (any(dups)) {
      diag_days[dups] <- diag_days[dups] + runif(sum(dups), 0.1, 0.5)
      diag_days <- sort(diag_days)
    }
    dep_day <- dep_day_at[ii]
    end_day <- end_day_at[ii]
    n_diag <- length(diag_days)

    if (n_diag == 0) {
      list(data.frame(
        Participant_ID = id_at[ii],
        tstart = 0, tstop = end_day,
        from = 0L, to = 0L, trans = "0to1", event = 0L,
        dep_day = dep_day, depression = as.integer(0 >= dep_day),
        stringsAsFactors = FALSE))
    } else if (n_diag == 1) {
      d1 <- diag_days[1]
      rows <- list()
      rows[[1]] <- data.frame(
        Participant_ID = id_at[ii],
        tstart = 0, tstop = d1, from = 0L, to = 1L,
        trans = "0to1", event = 1L,
        dep_day = dep_day, depression = as.integer(0 >= dep_day),
        stringsAsFactors = FALSE)
      rows[[2]] <- data.frame(
        Participant_ID = id_at[ii],
        tstart = d1, tstop = ifelse(d1 >= end_day, d1 + 0.1, end_day),
        from = 1L, to = 1L, trans = "1to2", event = 0L,
        dep_day = dep_day, depression = as.integer(d1 >= dep_day),
        stringsAsFactors = FALSE)
      rows
    } else {
      d1 <- diag_days[1]; d2 <- diag_days[2]
      rows <- list()
      rows[[1]] <- data.frame(
        Participant_ID = id_at[ii],
        tstart = 0, tstop = d1, from = 0L, to = 1L,
        trans = "0to1", event = 1L,
        dep_day = dep_day, depression = as.integer(0 >= dep_day),
        stringsAsFactors = FALSE)
      rows[[2]] <- data.frame(
        Participant_ID = id_at[ii],
        tstart = d1, tstop = d2, from = 1L, to = 2L,
        trans = "1to2", event = 1L,
        dep_day = dep_day, depression = as.integer(d1 >= dep_day),
        stringsAsFactors = FALSE)
      rows
    }
  }

  mstate_data <- rbindlist(
    unlist(lapply(seq_along(at_risk), build_rows), recursive = FALSE),
    use.names = TRUE)

  # Split intervals crossed by dep_day: tstart < dep_day < tstop -> split into two rows
  split_idx <- which(mstate_data$dep_day > mstate_data$tstart &
                     mstate_data$dep_day < mstate_data$tstop &
                     is.finite(mstate_data$dep_day))
  if (length(split_idx) > 0) {
    after_rows <- mstate_data[split_idx]
    mstate_data$tstop[split_idx] <- mstate_data$dep_day[split_idx]
    mstate_data$event[split_idx] <- 0L  # Censor the split segment; keep the event at the true diagnosis date
    after_rows$tstart <- after_rows$dep_day
    after_rows$depression <- 1L
    mstate_data <- rbind(mstate_data, after_rows)
    setorder(mstate_data, Participant_ID, tstart)
  }
  mstate_data$depression <- as.integer(mstate_data$tstart >= mstate_data$dep_day)
  mstate_data[, dep_day := NULL]

  mstate_data$trans <- factor(mstate_data$trans, levels = c("0to1", "1to2"))

  # Merge covariates
  cov_cols <- c("region", "is_urban", "is_female", ps_vars)
  dt_cov <- dt[, c("Participant_ID", cov_cols), with = FALSE]
  mstate_data <- merge(mstate_data, dt_cov, by = "Participant_ID", all.x = TRUE)

  cat(sprintf("  Rows: %d, 0to1 events: %d, 1to2 events: %d\n",
      nrow(mstate_data),
      sum(mstate_data$trans == "0to1" & mstate_data$event == 1),
      sum(mstate_data$trans == "1to2" & mstate_data$event == 1)))

  n_01 <- sum(mstate_data$trans == "0to1" & mstate_data$event == 1)
  n_12 <- sum(mstate_data$trans == "1to2" & mstate_data$event == 1)

  empty_row <- data.frame(
    cluster = ci, cluster_label = ci_label, n_diseases = length(diseases_ci),
    HR_0to1 = NA, CI_low_0to1 = NA, CI_high_0to1 = NA, p_0to1 = NA,
    HR_1to2 = NA, CI_low_1to2 = NA, CI_high_1to2 = NA, p_1to2 = NA,
    n_0to1_events = n_01, n_1to2_events = n_12,
    stringsAsFactors = FALSE)

  # ---- Multistate Cox model ----
  if (n_12 < 5) {
    cat(sprintf("  %s: insufficient 1to2 events, skipping\n", ci))
    results <- rbind(results, empty_row)
    next
  }

  # Multiple intervals per person are correlated; use person-clustered robust standard errors
  form <- as.formula(paste0(
    "Surv(tstart, tstop, event) ~ depression:trans + ",
    ps_formula, " + ", strata_formula, " + strata(trans)",
    " + cluster(Participant_ID)"
  ))
  fit <- tryCatch(coxph(form, data = mstate_data), error = function(e) NULL)
  if (is.null(fit)) {
    cat(sprintf("  %s: model failed\n", ci))
    results <- rbind(results, empty_row)
    next
  }

  sm <- summary(fit)$coefficients
  ci_fit <- tryCatch(confint(fit), error = function(e) NULL)

  # Extract 0to1
  term_01 <- "depression:trans0to1"
  if (term_01 %in% rownames(sm)) {
    hr_01 <- exp(sm[term_01, "coef"]); p_01 <- sm[term_01, "Pr(>|z|)"]
    ci_01 <- if (!is.null(ci_fit) && term_01 %in% rownames(ci_fit))
      exp(ci_fit[term_01, ]) else c(NA, NA)
  } else { hr_01 <- NA; p_01 <- NA; ci_01 <- c(NA, NA) }

  # Extract 1to2
  term_12 <- "depression:trans1to2"
  if (term_12 %in% rownames(sm)) {
    hr_12 <- exp(sm[term_12, "coef"]); p_12 <- sm[term_12, "Pr(>|z|)"]
    ci_12 <- if (!is.null(ci_fit) && term_12 %in% rownames(ci_fit))
      exp(ci_fit[term_12, ]) else c(NA, NA)
  } else { hr_12 <- NA; p_12 <- NA; ci_12 <- c(NA, NA) }

  results <- rbind(results, data.frame(
    cluster = ci, cluster_label = ci_label, n_diseases = length(diseases_ci),
    HR_0to1 = unname(round(hr_01, 3)), CI_low_0to1 = unname(round(ci_01[1], 3)),
    CI_high_0to1 = unname(round(ci_01[2], 3)), p_0to1 = unname(round(p_01, 4)),
    HR_1to2 = unname(round(hr_12, 3)), CI_low_1to2 = unname(round(ci_12[1], 3)),
    CI_high_1to2 = unname(round(ci_12[2], 3)), p_1to2 = unname(round(p_12, 4)),
    n_0to1_events = n_01, n_1to2_events = n_12,
    stringsAsFactors = FALSE))
  cat(sprintf("  %s 0to1: HR=%.2f [%.2f-%.2f] p=%.4f\n",
              ci, hr_01, ci_01[1], ci_01[2], p_01))
  cat(sprintf("  %s 1to2: HR=%.2f [%.2f-%.2f] p=%.4f\n",
              ci, hr_12, ci_12[1], ci_12[2], p_12))
}

# ---- 6. Output ----
print(results)
if (is.finite(DEBUG_N)) {
  # Do not write small-sample validation results to the final output file
  dir.create(temp_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(temp_dir, "effect_depression_cluster_mstate_debug.csv")
} else {
  out_file <- file.path(results_dir, "effect_depression_cluster_mstate.csv")
}
write.csv(results, out_file, row.names = FALSE)
cat(sprintf("\nSaved: %s\n", out_file))
