################################################################################
## Mediation analysis of the depression-death association by other diseases
## Updated October 2026: cluster definitions now come from results/cluster_result.xlsx (M1-M9 + U + global),
##   cluster is a string and a cluster_label column has been added
## Difference-in-coefficients mediation analysis: depression -> cluster -> death
## Mediator = time-varying disease count after index (start_time), modeled with linear and quadratic terms
## TE/DE both adjust for the pre-index disease count C_pre, entered linearly
## EDS matching via getAB (exposure density sampling, time origin aligned)
## Bootstrap: resample from the original data and repeat the entire getAB matching procedure
## Exclude participants with prevalent depression at recruitment
################################################################################
library(data.table)
library(survival)
library(readxl)
library(writexl)

source("config.R")
source("functions/comorbidity-fun.R")

DEBUG_N   <- Inf   
N_BOOT    <- 100      
SEED      <- 42
RATIO     <- 4
WINDOW    <- 90
# Optional command-line overrides: Rscript scripts/04_mortality_decomposition_incident.R [DEBUG_N] [N_BOOT]
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1 && !is.na(suppressWarnings(as.numeric(args[1]))))
  DEBUG_N <- as.numeric(args[1])
if (length(args) >= 2 && !is.na(suppressWarnings(as.numeric(args[2]))))
  N_BOOT <- as.numeric(args[2])
set.seed(SEED)

ps_vars <- c("alcohol_status","Townsend_deprivation","household_income",
             "education","ethnic","smoking_status","smoking_positive",
             "met_minutes","BMI","waist","diet_total_score")

# ---- 1. Load data and exclude prevalent depression ----
cat("Loading data...\n")
load(file.path(data_dir, "analysis_data.Rdata"))
dt <- as.data.table(analysis_data)
if (is.finite(DEBUG_N) && nrow(dt) > DEBUG_N)
  dt <- dt[sample(.N, DEBUG_N)]
n0 <- nrow(dt)
dt <- dt[depression_date > date_recruitment | depression_event == 0]
cat(sprintf("Excluded %d prevalent depression, %d remaining\n", n0 - nrow(dt), nrow(dt)))

# ---- 2. Load cluster definitions (M1-M9 + U) and global ----
cluster_def <- as.data.frame(read_xlsx(file.path(results_dir, "cluster_result.xlsx"), sheet = "clusters"))
clusters <- split(cluster_def$disease, cluster_def$cluster)

# global = union of all clustered diseases (also the disease set for C_pre)
global_id <- "global"
clusters[[global_id]] <- unique(cluster_def$disease)
global_diseases <- clusters[[global_id]]

# Disease -> cluster assignment (each disease belongs to one cluster)
disease_to_cluster <- setNames(cluster_def$cluster, cluster_def$disease)

# Row order: M1..M9 (module) -> U (unclassified) -> global
mod_ids  <- sort(unique(cluster_def$cluster[cluster_def$status == "module"]))
uncl_ids <- sort(unique(cluster_def$cluster[cluster_def$status != "module"]))
cox_clusters <- c(mod_ids, uncl_ids, global_id)

# Readable cluster names
name_tbl  <- as.data.frame(read_xlsx(file.path(metadata_dir, "cluster_names.xlsx"), sheet = "cluster_names"))
label_map <- setNames(name_tbl$name_en, name_tbl$cluster)
label_map[[global_id]] <- "Global"

n_dis_per_cl <- setNames(lengths(clusters), names(clusters))
single_cl <- names(which(lengths(clusters) == 1))
cox_clusters <- setdiff(cox_clusters, single_cl)
if (length(single_cl) > 0)
  cat(sprintf("Skipping single-disease clusters: %s\n", paste(single_cl, collapse=", ")))
cat(sprintf("Clusters for mediation: %s\n", paste(cox_clusters, collapse=", ")))

# Days from recruitment to diagnosis (precomputed for all 116 diseases)
disease_names <- unique(unlist(clusters))
date_cols_all <- paste0(disease_names, "_date")
dt_days <- dt[, .(Participant_ID)]
for (j in seq_along(disease_names)) {
  dt_days[, (disease_names[j]) :=
    as.numeric(difftime(dt[[date_cols_all[j]]], dt$date_recruitment, units = "days"))]
}

# ---- 3. getAB matching (A = depression, B = death) ----
run_getAB <- function(dat, seed_i) {
  dat <- copy(dat)
  dat[, bid := seq_len(.N)]  # Unique ID (safe under bootstrap resampling)
  fit <- getAB(
    data = as.data.frame(dat), id = "bid",
    A = "depression", B = "death", adjusted_D = NULL,
    start_date = "date_recruitment",
    matchvar_exact = c("region","is_urban","is_female"),
    matchvar_fuzzy = "age_at_recruitment", caliper_fuzzy = 4,
    covariates_ps = ps_vars, caliper_ps_sd = 0.2,
    ratio = RATIO, window_time = WINDOW,
    output_match = TRUE, trace = FALSE, seed = seed_i)
  list(fit = fit, dat = dat)
}

# ---- 4. Build mediation analysis data on the matched set (built once, reused for all clusters) ----
# Rows contain the time-varying count C_<cluster> for each cluster and the total disease count C_all;
# At fitting, C_in = C_<ci> and C_out = C_all - C_in for the target cluster.
build_mediation_rows <- function(matched, dat, cluster_ids, all_diseases, use_pre, incident) {
  md <- as.data.table(matched)
  day_map <- dat[, c("bid", all_diseases), with = FALSE]
  md <- merge(md, day_map, by = "bid", all.x = TRUE)

  if (use_pre) {
    # C_pre = pre-index global disease count (confounder; adjusted in both TE and DE)
    md[, C_pre := rowSums(.SD <= md$start_time, na.rm = TRUE), .SDcols = all_diseases]
  }

  md[, has_case := any(exposure == 1), by = strata]
  md[, has_ctrl := any(exposure == 0), by = strata]
  md <- md[has_case & has_ctrl]
  if (nrow(md) == 0) return(NULL)

  mat <- as.matrix(md[, ..all_diseases])
  cl_idx <- split(seq_along(all_diseases), disease_to_cluster[all_diseases])
  cl_idx[["global"]] <- seq_along(all_diseases)
  c_cols <- paste0("C_", cluster_ids)

  build_rows <- function(ii) {
    st <- md$start_time[ii]; et <- md$end_time[ii]
    v <- mat[ii, ]
    all_d <- sort(unique(v[!is.na(v) & v < et]))
    post_d <- all_d[all_d > st]
    pts <- sort(unique(c(st, post_d, et)))
    n_int <- length(pts) - 1
    t0 <- pts[-length(pts)]
    out <- data.table(
      tstart = t0, tstop = pts[-1],
      status = c(rep(0L, n_int - 1), md$status[ii]),
      exposure = md$exposure[ii], strata = md$strata[ii])
    for (j in seq_along(cluster_ids)) {
      d <- v[cl_idx[[cluster_ids[j]]]]
      d <- d[!is.na(d) & d < et]
      if (incident) d <- d[d > st]
      out[, (c_cols[j]) := findInterval(t0, sort(unique(d)))]
    }
    # C_all and C_in use the same time window: incident-disease version counts only post-index disease; cumulative version includes pre-index disease
    d_all_count <- if (incident) all_d[all_d > st] else all_d
    out[, C_all := findInterval(t0, d_all_count)]
    if (use_pre) out[, C_pre := md$C_pre[ii]]
    out
  }
  rows <- rbindlist(lapply(seq_len(nrow(md)), build_rows), use.names = TRUE)
  list(rows = rows, n_strata = uniqueN(md$strata), n_case = sum(md$exposure == 1))
}

# ---- 4b. Fit each cluster: b0 / b_in / b_out / b_out_and_in ----
fit_cluster <- function(rows, ci, use_pre) {
  rows[, C_in := get(paste0("C_", ci))]
  rows[, C_out := C_all - C_in]
  base <- if (use_pre) " + C_pre" else ""
  f0   <- as.formula(paste0("Surv(tstart,tstop,status) ~ exposure", base, " + strata(strata)"))
  f_in <- as.formula(paste0("Surv(tstart,tstop,status) ~ exposure", base, " + C_in + strata(strata)"))
  f_in2<- as.formula(paste0("Surv(tstart,tstop,status) ~ exposure", base, " + C_in + I(C_in^2) + strata(strata)"))
  f_out<- as.formula(paste0("Surv(tstart,tstop,status) ~ exposure", base, " + C_out + strata(strata)"))
  f_oi <- as.formula(paste0("Surv(tstart,tstop,status) ~ exposure", base, " + C_out + C_in + strata(strata)"))
  f_oi2<- as.formula(paste0("Surv(tstart,tstop,status) ~ exposure", base, " + C_out + C_in + I(C_in^2) + strata(strata)"))

  fit0 <- tryCatch(coxph(f0, data = rows), error = function(e) NULL)
  if (is.null(fit0)) return(NULL)
  b0 <- unname(coef(fit0)["exposure"])
  if (is.na(b0) || b0 == 0) return(NULL)

  coef_of <- function(f) {
    fit <- tryCatch(coxph(f, data = rows), error = function(e) NULL)
    if (is.null(fit)) NA_real_ else unname(coef(fit)["exposure"])
  }
  b_in  <- coef_of(f_in)
  b_in2 <- coef_of(f_in2)

  # For the global cluster C_out is always 0 (C_in = C_all), so b_out = b0 and b_out_and_in = b_in
  if (length(unique(rows$C_out)) < 2) {
    b_out <- b0; b_oi <- b_in; b_oi2 <- b_in2
  } else {
    b_out <- coef_of(f_out)
    fit_oi <- tryCatch(coxph(f_oi, data = rows), error = function(e) NULL)
    b_oi  <- if (!is.null(fit_oi)) unname(coef(fit_oi)["exposure"]) else NA_real_
    fit_oi2 <- tryCatch(coxph(f_oi2, data = rows,
                              init = if (!is.null(fit_oi)) c(unname(coef(fit_oi)), 0) else NULL,
                              control = coxph.control(iter.max = 50)),
                        error = function(e) NULL)
    b_oi2 <- if (!is.null(fit_oi2)) unname(coef(fit_oi2)["exposure"]) else NA_real_
  }

  pm_lin   <- if (!is.na(b_in))  (b0 - b_in)  / b0 else NA_real_
  pm_quad  <- if (!is.na(b_in2)) (b0 - b_in2) / b0 else NA_real_
  net_lin  <- if (!is.na(b_out) && !is.na(b_oi))  (b_out - b_oi)  / b0 else NA_real_
  net_quad <- if (!is.na(b_out) && !is.na(b_oi2)) (b_out - b_oi2) / b0 else NA_real_

  list(TE = b0, DE_lin = b_in, DE_quad = b_in2,
       b_out = b_out, b_oi_lin = b_oi, b_oi_quad = b_oi2,
       pm = c(lin = unname(pm_lin), quad = unname(pm_quad)),
       pm_net = c(lin = unname(net_lin), quad = unname(net_quad)))
}

# ---- 5. Point estimates ----
cat("\n=== Point estimate (getAB matching) ===\n")
r0 <- run_getAB(dt, SEED)
matched0 <- r0$fit$data_matched
# Data after merging bid (including diagnosis dates)
dat_pt <- merge(r0$dat, dt_days[, c("Participant_ID", disease_names), with = FALSE],
                by = "Participant_ID", all.x = TRUE)

results_lin  <- data.frame()
results_quad <- data.frame()
boot_lin_all      <- matrix(NA_real_, length(cox_clusters), N_BOOT)
boot_quad_all     <- matrix(NA_real_, length(cox_clusters), N_BOOT)
boot_net_lin_all  <- matrix(NA_real_, length(cox_clusters), N_BOOT)
boot_net_quad_all <- matrix(NA_real_, length(cox_clusters), N_BOOT)
boot_TE_all       <- matrix(NA_real_, length(cox_clusters), N_BOOT)
boot_DElin_all    <- matrix(NA_real_, length(cox_clusters), N_BOOT)
boot_DEquad_all   <- matrix(NA_real_, length(cox_clusters), N_BOOT)
pm_pt_lin   <- rep(NA_real_, length(cox_clusters))
pm_pt_quad  <- rep(NA_real_, length(cox_clusters))
net_pt_lin  <- rep(NA_real_, length(cox_clusters))
net_pt_quad <- rep(NA_real_, length(cox_clusters))
TE_pt       <- rep(NA_real_, length(cox_clusters))
DElin_pt    <- rep(NA_real_, length(cox_clusters))
DEquad_pt   <- rep(NA_real_, length(cox_clusters))
bout_pt     <- rep(NA_real_, length(cox_clusters))
boi_lin_pt  <- rep(NA_real_, length(cox_clusters))
boi_quad_pt <- rep(NA_real_, length(cox_clusters))

built0 <- build_mediation_rows(matched0, dat_pt, cox_clusters, global_diseases,
                               use_pre = TRUE, incident = TRUE)
if (is.null(built0)) stop("no matched strata after filter")

for (ci_idx in seq_along(cox_clusters)) {
  ci <- cox_clusters[ci_idx]
  r <- fit_cluster(built0$rows, ci, use_pre = TRUE)
  if (is.null(r)) { cat(sprintf("%-8s: model failed\n", ci)); next }
  TE_pt[ci_idx]       <- r$TE
  DElin_pt[ci_idx]    <- r$DE_lin
  DEquad_pt[ci_idx]   <- r$DE_quad
  bout_pt[ci_idx]     <- r$b_out
  boi_lin_pt[ci_idx]  <- r$b_oi_lin
  boi_quad_pt[ci_idx] <- r$b_oi_quad
  pm_pt_lin[ci_idx]   <- r$pm["lin"]
  pm_pt_quad[ci_idx]  <- r$pm["quad"]
  net_pt_lin[ci_idx]  <- r$pm_net["lin"]
  net_pt_quad[ci_idx] <- r$pm_net["quad"]
  cat(sprintf("%-8s: %d strata, %d cases | TE=%.3f DE=%.3f b_out=%.3f b_oi=%.3f | PM=%.3f PM_net=%.3f\n",
    ci, built0$n_strata, built0$n_case, r$TE, r$DE_lin, r$b_out, r$b_oi_lin,
    r$pm["lin"], r$pm_net["lin"]))
}

# ---- Bootstrap: after each resample, call getAB once and reuse it for all clusters ----
cat(sprintf("\n=== Bootstrap (B=%d, getAB x %d) ===\n", N_BOOT, N_BOOT))
for (b in 1:N_BOOT) {
  boot_dt <- dt[sample(.N, .N, replace = TRUE)]
  r_b0 <- tryCatch(run_getAB(boot_dt, SEED + b), error = function(e) NULL)
  if (!is.null(r_b0)) {
    boot_dt2 <- merge(r_b0$dat, dt_days[, c("Participant_ID", disease_names), with = FALSE],
                      by = "Participant_ID", all.x = TRUE)
    built_b <- tryCatch(build_mediation_rows(r_b0$fit$data_matched, boot_dt2,
                                             cox_clusters, global_diseases,
                                             use_pre = TRUE, incident = TRUE),
                        error = function(e) NULL)
    if (!is.null(built_b)) {
      for (ci_idx in seq_along(cox_clusters)) {
        ci <- cox_clusters[ci_idx]
        r_b <- tryCatch(fit_cluster(built_b$rows, ci, use_pre = TRUE),
                        error = function(e) NULL)
        if (!is.null(r_b)) {
          boot_TE_all[ci_idx, b]       <- r_b$TE
          boot_DElin_all[ci_idx, b]    <- r_b$DE_lin
          boot_DEquad_all[ci_idx, b]   <- r_b$DE_quad
          boot_lin_all[ci_idx, b]      <- r_b$pm["lin"]
          boot_quad_all[ci_idx, b]     <- r_b$pm["quad"]
          boot_net_lin_all[ci_idx, b]  <- r_b$pm_net["lin"]
          boot_net_quad_all[ci_idx, b] <- r_b$pm_net["quad"]
        }
      }
    }
  }
  if (b %% 1 == 0) cat(sprintf("  Bootstrap %d/%d\n", b, N_BOOT))
}

# ---- 6. Assemble output ----
for (ci_idx in seq_along(cox_clusters)) {
  ci <- cox_clusters[ci_idx]
  nm <- ci
  nd <- unname(n_dis_per_cl[ci])
  ci_label <- unname(label_map[ci]); if (is.na(ci_label)) ci_label <- ci

  results_lin <- rbind(results_lin, data.frame(
    cluster = nm, cluster_label = ci_label, n_diseases = nd,
    TE_coef = round(TE_pt[ci_idx], 4),
    DE_coef = round(DElin_pt[ci_idx], 4),
    b_out = round(bout_pt[ci_idx], 4),
    b_out_and_in = round(boi_lin_pt[ci_idx], 4),
    TE_boot_mean = round(mean(boot_TE_all[ci_idx, ], na.rm = TRUE), 4),
    DE_boot_mean = round(mean(boot_DElin_all[ci_idx, ], na.rm = TRUE), 4),
    PM_point = round(pm_pt_lin[ci_idx], 4),
    PM_boot_mean = round(mean(boot_lin_all[ci_idx, ], na.rm = TRUE), 4),
    CI_low = round(quantile(boot_lin_all[ci_idx, ], 0.025, na.rm = TRUE), 4),
    CI_high = round(quantile(boot_lin_all[ci_idx, ], 0.975, na.rm = TRUE), 4),
    n_boot_ok = sum(!is.na(boot_lin_all[ci_idx, ])),
    PM_net_point = round(net_pt_lin[ci_idx], 4),
    PM_net_boot_mean = round(mean(boot_net_lin_all[ci_idx, ], na.rm = TRUE), 4),
    CI_net_low = round(quantile(boot_net_lin_all[ci_idx, ], 0.025, na.rm = TRUE), 4),
    CI_net_high = round(quantile(boot_net_lin_all[ci_idx, ], 0.975, na.rm = TRUE), 4),
    n_boot_net_ok = sum(!is.na(boot_net_lin_all[ci_idx, ])),
    stringsAsFactors = FALSE))
  results_quad <- rbind(results_quad, data.frame(
    cluster = nm, cluster_label = ci_label, n_diseases = nd,
    TE_coef = round(TE_pt[ci_idx], 4),
    DE_coef = round(DEquad_pt[ci_idx], 4),
    b_out = round(bout_pt[ci_idx], 4),
    b_out_and_in = round(boi_quad_pt[ci_idx], 4),
    TE_boot_mean = round(mean(boot_TE_all[ci_idx, ], na.rm = TRUE), 4),
    DE_boot_mean = round(mean(boot_DEquad_all[ci_idx, ], na.rm = TRUE), 4),
    PM_point = round(pm_pt_quad[ci_idx], 4),
    PM_boot_mean = round(mean(boot_quad_all[ci_idx, ], na.rm = TRUE), 4),
    CI_low = round(quantile(boot_quad_all[ci_idx, ], 0.025, na.rm = TRUE), 4),
    CI_high = round(quantile(boot_quad_all[ci_idx, ], 0.975, na.rm = TRUE), 4),
    n_boot_ok = sum(!is.na(boot_quad_all[ci_idx, ])),
    PM_net_point = round(net_pt_quad[ci_idx], 4),
    PM_net_boot_mean = round(mean(boot_net_quad_all[ci_idx, ], na.rm = TRUE), 4),
    CI_net_low = round(quantile(boot_net_quad_all[ci_idx, ], 0.025, na.rm = TRUE), 4),
    CI_net_high = round(quantile(boot_net_quad_all[ci_idx, ], 0.975, na.rm = TRUE), 4),
    n_boot_net_ok = sum(!is.na(boot_net_quad_all[ci_idx, ])),
    stringsAsFactors = FALSE))
}

colnames(boot_lin_all)      <- paste0("PM_boot_", 1:N_BOOT)
colnames(boot_quad_all)     <- paste0("PM_boot_", 1:N_BOOT)
colnames(boot_net_lin_all)  <- paste0("PM_net_boot_", 1:N_BOOT)
colnames(boot_net_quad_all) <- paste0("PM_net_boot_", 1:N_BOOT)
results_lin  <- cbind(results_lin,  as.data.frame(boot_lin_all),
                      as.data.frame(boot_net_lin_all))
results_quad <- cbind(results_quad, as.data.frame(boot_quad_all),
                      as.data.frame(boot_net_quad_all))

if (is.finite(DEBUG_N)) {
  # Do not write small-sample validation results to the final output file
  dir.create(temp_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- file.path(temp_dir, "depression-cluster-mortality-explained-by-incident_debug.xlsx")
} else {
  out_file <- file.path(results_dir, "depression-cluster-mortality-explained-by-incident.xlsx")
}
write_xlsx(
  list(linear = results_lin, quadratic = results_quad),
  out_file)
cat(sprintf("\nSaved: %s\n", out_file))
