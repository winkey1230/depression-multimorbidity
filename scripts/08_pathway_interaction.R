################################################################################
## Interaction model: decomposition of the depression-driven effect on disease pathways (A -> B)
## Model (time-dependent Cox, outcome B):
##   Surv(tstart, tstop, event_B) ~ A(t) * D(t) + ps_vars + strata(region, is_urban, is_female)
##   A(t)/D(t): time-varying indicators for disease A and depression (each switches on at diagnosis); A(t):D(t) is the interaction term
## Decomposition of the driving effect:
##   Effect modification = exp(beta_AD)        -- depression amplifies the A->B association
##   Progression = exp(beta_D + beta_AD)  -- total effect of depression on B among participants with A
##     (CI/p by the vcov delta method: Var = Var(beta_D)+Var(beta_AD)+2Cov(beta_D,beta_AD); do not add the two CIs)
##   Auxiliary: HR_A = exp(beta_A) (A on B in the non-depressed population), HR_D = exp(beta_D) (depression on B in the absence of A)
## Cohort (same as the multistate model): full-cohort new-user design
##   Exclude participants with depression before or at recruitment and those with A or B at recruitment; time starts at recruitment; censor at death or administrative end of follow-up
##     Same-day A and B are randomly ordered with a perturbation (path-specific seed for reproducibility)
## Standardized 5- and 10-year cumulative progression risks (g-formula, population with A): counterfactual risks
##   Everyone depressed: eta = beta_A+beta_D+beta_AD+gammaX; everyone non-depressed: eta = beta_A+gammaX
##   Baseline = manual Efron baseline over the full risk set (stratified by stratum, uncentered, consistent with exp(eta));
##   Window starts at A diagnosis; individual risks are averaged over participants with A and without B preceding A;
##   CIs use multivariate normal sampling of coefficients (MASS::mvrnorm, 200 draws)
## Candidate pathways (same criteria as the global network):
##   coef_type = coef_BIC_lambda, n_event >= 100, Bonferroni P<0.05, HR>1, retaining death
## Compact output (30 columns, produced for both variants):
##   HR_prog and CI (progression, HR scale);
##   5- and 10-year standardized progression risks (CIF_dep/nodep, g-formula, with CI);
##   Instantaneous excess risk (HR scale, reference = neither A nor depression): ExcessHR_nodep = HR_A - 1,
##     ExcessHR_dep = HR_A*HR_D*HR_AD - 1, difference ExcessHR_diff = difference between the two
##     (= RR11 - RR10, the denominator of DAPI);
##   DAPI (driving attributable proportion due to interaction) = RERI/(RR11-RR10) and its CI
##     (stability criterion: >=97.5% of denominator draws have the same sign and the point estimate is >0; unstable denominators get NA CI) + DAPI_stable
##   All CIs use percentile intervals from MVN coefficient draws (baseline fixed): HR scale 5000 draws (three exposure coefficients only);
##   CIF scale 200 draws
## variant: exclude (default; remove baseline A/depression/B) | include (retain baseline A and depression,
##          both set to 1 from recruitment; baseline B is still removed)
## Output: temp_dir/depression-pathway-driven-interaction-<variant>.csv (intermediate)
##       assemble mode -> results_dir/depression-pathway-driven-interaction.xlsx
##       (sheets: exclude_prevalent / include_prevalent); results_dir keeps only this xlsx
## Usage: Rscript scripts/08_pathway_interaction.R [DEBUG_N] [ncore] [variant|assemble]
##       Defaults: DEBUG_N=Inf (full cohort), ncore=1; 845 pathways take about 4.5 h per variant; run both variants in parallel
################################################################################
library(data.table)
library(survival)

source("config.R")

# ========================== Parameters ==========================
DEBUG_N          <- Inf   # Debug sample cap (Inf = full cohort)
ncore            <- 1     # Local PSOCK workers (serial recommended for the full run)
sex              <- "overall"
n_at_least       <- 100
coef_type_target <- "coef_BIC_lambda"
CHECKPOINT_N     <- 10    # Write a checkpoint after every N pathways
H5               <- 5 * 365.25   # Window for standardized cumulative progression risk: 5 years after A diagnosis
H10              <- 10 * 365.25  # 10-year window
MIN_A1_EVENTS    <- 5     # Minimum number of B events while A=1 (skip if below)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1 && !is.na(suppressWarnings(as.numeric(args[1]))))
  DEBUG_N <- as.numeric(args[1])
if (length(args) >= 2 && !is.na(suppressWarnings(as.integer(args[2]))))
  ncore <- as.integer(args[2])
variant <- if (length(args) >= 3) args[3] else "exclude"
if ("assemble" %in% args) variant <- "assemble"   # Allow Rscript ... assemble (as a positional argument)
MAX_PATHS <- Inf
if (length(args) >= 4 && !is.na(suppressWarnings(as.numeric(args[4]))))
  MAX_PATHS <- as.numeric(args[4])

# ---- assemble mode: two variant CSVs -> xlsx (two sheets) ----
if (variant == "assemble") {
  f_ex <- file.path(temp_dir, "depression-pathway-driven-interaction-exclude.csv")
  f_in <- file.path(temp_dir, "depression-pathway-driven-interaction-include.csv")
  miss <- c(f_ex, f_in)[!file.exists(c(f_ex, f_in))]
  if (length(miss) > 0) stop("Missing variant CSV: ", paste(miss, collapse = ", "))
  library(writexl)
  write_xlsx(list(exclude_prevalent = read.csv(f_ex),
                  include_prevalent = read.csv(f_in)),
             file.path(results_dir, "depression-pathway-driven-interaction.xlsx"))
  cat(sprintf("Saved: %s\n", file.path(results_dir, "depression-pathway-driven-interaction.xlsx")))
  quit(save = "no")
}
if (!variant %in% c("exclude", "include"))
  stop("variant must be exclude | include | assemble")
cat(sprintf("DEBUG_N=%s, ncore=%d, variant=%s\n", DEBUG_N, ncore, variant))

# ========================== 1. Load data ==========================
cat("Loading data...\n")
load(file.path(data_dir, "analysis_data.Rdata"))
dt <- as.data.table(analysis_data)
rm(analysis_data)
if (is.finite(DEBUG_N) && nrow(dt) > DEBUG_N) {
  set.seed(42); dt <- dt[sample(.N, DEBUG_N)]
  cat(sprintf("DEBUG: sampled %d participants\n", nrow(dt)))
}

# Exclude participants with depression before or at recruitment (new-user design; include variant retains them with D=1 from recruitment)
if (variant == "exclude") {
  n_before <- nrow(dt)
  dt <- dt[depression_date > date_recruitment | depression_event == 0]
  cat(sprintf("Excluded %d prevalent depression cases, %d remaining\n",
      n_before - nrow(dt), nrow(dt)))
} else {
  cat(sprintf("include variant: retained %d participants with baseline depression (D=1 from recruitment)\n",
      sum(dt$depression_date <= dt$date_recruitment & dt$depression_event == 1,
          na.rm = TRUE)))
}

# ========================== 2. Censoring dates and precomputed vectors ==========================
dt[, date_censor := fcase(
  region == "England",  as.Date("2023-03-31"),
  region == "Scotland", as.Date("2022-08-31"),
  region == "Wales",    as.Date("2016-12-31"))]

end_day_vec <- as.numeric(difftime(
  pmin(dt$date_censor, dt$death_date, na.rm = TRUE),
  dt$date_recruitment, units = "days"))
dep_day_vec <- ifelse(dt$depression_event == 1,
  as.numeric(difftime(dt$depression_date, dt$date_recruitment, units = "days")),
  Inf)

ps_vars <- c("age_at_recruitment","alcohol_status","Townsend_deprivation",
             "household_income","education","ethnic","smoking_status",
             "smoking_positive","met_minutes","BMI","waist","diet_total_score")
ps_formula <- paste(ps_vars, collapse = " + ")
strata_formula <- "strata(region, is_urban, is_female)"
cov_cols <- c("region", "is_urban", "is_female", ps_vars)
dt_cov <- dt[, c("Participant_ID", cov_cols), with = FALSE]
# Covariate design matrix for the full cohort (reused for each pathway; matches coxph factor coding)
xform_all <- as.formula(paste0("~ ", ps_formula))
Xp_all <- model.matrix(xform_all, data = as.data.frame(dt_cov))
Xp_all <- Xp_all[, colnames(Xp_all) != "(Intercept)", drop = FALSE]

# ========================== 3. Disease pathways (same filtering as the global network) ==========================
e <- local({load(file.path(results_dir, paste0("effect_pairs_exposure1_", sex, ".Rdata"))); get(ls()[1])})
e <- e[(e$coef_type == coef_type_target | is.na(e$coef_type)) &
       e$n_event >= n_at_least & !is.na(e$coef_type), ]
e <- transform(e, p_effect = `Pr(>|z|)`, HR = `exp(coef)`)
e <- e[e$p_effect < 0.05 / nrow(e) & e$HR > 1, ]
edges <- e[e$first_D != e$second_D, c("first_D", "second_D")]
edges <- edges[order(edges$first_D, edges$second_D), ]
if (is.finite(MAX_PATHS) && nrow(edges) > MAX_PATHS)
  edges <- head(edges, MAX_PATHS)
n_paths <- nrow(edges)
cat(sprintf("Disease pathways to model: %d\n", n_paths))

# ========================== 4. Single pathway: time-dependent interaction Cox model ==========================
OUT_COLS <- c("first_D", "second_D",
              "HR_prog", "CI_low_prog", "CI_high_prog",
              "CIF_nodep_5y", "CIF_nodep_5y_lo", "CIF_nodep_5y_hi",
              "CIF_dep_5y", "CIF_dep_5y_lo", "CIF_dep_5y_hi",
              "CIF_nodep_10y", "CIF_nodep_10y_lo", "CIF_nodep_10y_hi",
              "CIF_dep_10y", "CIF_dep_10y_lo", "CIF_dep_10y_hi",
              "ExcessHR_nodep", "ExcessHR_nodep_lo", "ExcessHR_nodep_hi",
              "ExcessHR_dep", "ExcessHR_dep_lo", "ExcessHR_dep_hi",
              "ExcessHR_diff", "ExcessHR_diff_lo", "ExcessHR_diff_hi",
              "DAPI", "DAPI_lo", "DAPI_hi", "DAPI_stable",
              "p_erd", "p_dapi")

na_row <- function(A, B, n_B = NA, n_A1 = NA) {
  v <- as.list(rep(NA_real_, length(OUT_COLS)))
  names(v) <- OUT_COLS
  v$first_D <- A; v$second_D <- B
  # Note: n_B_events/n_events_A1 are no longer appended (removed from OUT_COLS; assigning them would add columns and break the column count)
  as.data.frame(v, stringsAsFactors = FALSE)
}

# Segment time points: observation window [0, t_end]; A and depression switch on at their diagnosis dates (only if <= t_end)
#   t_end = B event date (if before censoring), otherwise the censoring date; at most 3 segments: [0,s1) [s1,s2) [s2,t_end]
#   A and depression on the same day: treated as starting at the same time (a single split)
fit_pathway <- function(k) {
  set.seed(1000 + k)   # Reproducible seed for same-day A-B perturbation (path-specific)
  A <- edges$first_D[k]; B <- edges$second_D[k]
  A_date_col <- paste0(A, "_date"); A_event_col <- paste0(A, "_event")
  B_date_col <- paste0(B, "_date"); B_event_col <- paste0(B, "_event")
  if (!all(c(A_date_col, A_event_col, B_date_col, B_event_col) %in% names(dt)))
    stop(sprintf("Missing columns for pathway %s -> %s", A, B))

  # Exclude participants with baseline B (B is the outcome and cannot contribute an incident event);
  # exclude variant also removes baseline A (include variant: A=1 from recruitment)
  prevalent_B <- !is.na(dt[[B_date_col]]) & dt[[B_date_col]] <= dt$date_recruitment
  prevalent_A <- !is.na(dt[[A_date_col]]) & dt[[A_date_col]] <= dt$date_recruitment
  prevalent <- prevalent_B | (variant == "exclude" & prevalent_A)
  idx <- which(!prevalent)

  A_day <- as.numeric(difftime(dt[[A_date_col]][idx], dt$date_recruitment[idx], units = "days"))
  B_day <- as.numeric(difftime(dt[[B_date_col]][idx], dt$date_recruitment[idx], units = "days"))
  A_ev  <- dt[[A_event_col]][idx] == 1
  B_ev  <- dt[[B_event_col]][idx] == 1
  A_day[!A_ev] <- NA_real_
  B_day[!B_ev] <- NA_real_

  # A and B on the same day: randomly perturb one to order them (unbiased; same idea as the multistate model)
  same <- which(is.finite(A_day) & is.finite(B_day) & A_day == B_day)
  if (length(same) > 0) {
    flip <- runif(length(same)) < 0.5
    A_day[same[flip]]  <- A_day[same[flip]]  + runif(sum(flip),  0.1, 0.5)
    B_day[same[!flip]] <- B_day[same[!flip]] + runif(sum(!flip), 0.1, 0.5)
  }

  end_day <- end_day_vec[idx]
  dep_day <- dep_day_vec[idx]
  pid     <- dt$Participant_ID[idx]

  # End of observation: B event (if before censoring) or censoring
  has_B <- is.finite(B_day) & B_day <= end_day
  t_end <- ifelse(has_B, B_day, end_day)
  # Switch points within the window (A and depression)
  a <- ifelse(is.finite(A_day)   & A_day   < t_end, A_day,   Inf)
  d <- ifelse(is.finite(dep_day) & dep_day < t_end, dep_day, Inf)

  s1 <- pmin(a, d)
  s2 <- pmax(a, d)
  s2[s2 == s1] <- Inf          # A and depression on the same day -> same time point, so only two segments
  b1 <- ifelse(is.finite(s1), s1, t_end)
  b2 <- ifelse(is.finite(s2), s2, t_end)

  i2 <- which(is.finite(s1))
  i3 <- which(is.finite(s2))

  rows <- data.table(Participant_ID = pid,
                     tstart = 0, tstop = b1,
                     a = a, d = d, t_end = t_end, has_B = has_B)
  if (length(i2) > 0)
    rows <- rbind(rows, data.table(Participant_ID = pid[i2],
                                   tstart = b1[i2], tstop = b2[i2],
                                   a = a[i2], d = d[i2],
                                   t_end = t_end[i2], has_B = has_B[i2]))
  if (length(i3) > 0)
    rows <- rbind(rows, data.table(Participant_ID = pid[i3],
                                   tstart = b2[i3], tstop = t_end[i3],
                                   a = a[i3], d = d[i3],
                                   t_end = t_end[i3], has_B = has_B[i3]))

  rows[, `:=`(A_t = as.integer(tstart >= a), D_t = as.integer(tstart >= d))]
  rows[, event := as.integer(tstop == t_end & has_B)]
  rows <- rows[tstop > tstart]
  rows[, c("a", "d", "t_end", "has_B") := NULL]

  rows <- merge(rows, dt_cov, by = "Participant_ID", all.x = TRUE)
  setorder(rows, Participant_ID, tstart)

  n_B  <- sum(rows$event == 1)
  n_A1 <- sum(rows$A_t == 1 & rows$event == 1)
  cat(sprintf("  [%d/%d] %s -> %s: rows=%d, B events=%d (A=1: %d, A=0: %d)\n",
      k, n_paths, A, B, nrow(rows), n_B, n_A1, n_B - n_A1))

  if (n_A1 < MIN_A1_EVENTS) {
    cat("    insufficient B events after A, skipping\n")
    return(na_row(A, B, n_B, n_A1))
  }

  form <- as.formula(paste0(
    "Surv(tstart, tstop, event) ~ A_t * D_t + ", ps_formula, " + ", strata_formula))
  fit <- tryCatch(coxph(form, data = rows), error = function(err) NULL)
  if (is.null(fit)) { cat("    model failed\n"); return(na_row(A, B, n_B, n_A1)) }

  b <- coef(fit); V <- vcov(fit)
  nm_A <- "A_t"; nm_D <- "D_t"; nm_AD <- "A_t:D_t"
  if (!all(c(nm_A, nm_D, nm_AD) %in% names(b))) return(na_row(A, B, n_B, n_A1))
  z <- qnorm(0.975)
  se1 <- function(x) sqrt(V[x, x])
  wald <- function(est, se) {  # Return a list to avoid name concatenation from c(HR = named_vec)
    est <- unname(est); se <- unname(se)
    list(HR = exp(est), CI_low = exp(est - z * se),
         CI_high = exp(est + z * se), p = 2 * pnorm(-abs(est / se)))
  }
  # Effect modification = exp(beta_AD)
  r_ad <- wald(b[nm_AD], se1(nm_AD))
  # Progression = exp(beta_D + beta_AD)  (delta method, including the 2 x covariance term)
  est_pr <- b[nm_D] + b[nm_AD]
  se_pr <- sqrt(V[nm_D, nm_D] + V[nm_AD, nm_AD] + 2 * V[nm_D, nm_AD])
  r_pr <- wald(est_pr, se_pr)
  # Auxiliary: A effect (in the non-depressed population) and direct D effect (without A)
  r_a <- wald(b[nm_A], se1(nm_A))
  r_d <- wald(b[nm_D], se1(nm_D))

  # ---- 5-year standardized cumulative progression risk (g-formula, population with A) ----
  # Manual Efron baseline over the full risk set (stratified by stratum, uncentered, consistent with exp(eta))
  xform <- as.formula(paste0("~ ", ps_formula))
  r_all <- rows[complete.cases(rows[, ..ps_vars])]
  X_all <- model.matrix(xform, data = as.data.frame(r_all))
  X_all <- X_all[, colnames(X_all) != "(Intercept)", drop = FALSE]
  bps_x <- b[colnames(X_all)]
  r_all$eta <- as.vector(X_all %*% bps_x) +
               b[nm_A] * r_all$A_t + b[nm_D] * r_all$D_t +
               b[nm_AD] * r_all$A_t * r_all$D_t
  r_all$key <- paste(r_all$region, r_all$is_urban, r_all$is_female)
  keys <- unique(r_all$key)
  lam0 <- lapply(keys, function(kk) {
    s <- r_all[r_all$key == kk]
    w <- exp(s$eta)
    ev <- sort(unique(s$tstop[s$event == 1]))
    if (length(ev) == 0) return(list(ev = ev, lam = numeric(0)))
    d_t <- as.numeric(table(s$tstop[s$event == 1]))
    ts_t <- as.numeric(tapply(w[s$event == 1], s$tstop[s$event == 1],
                              sum)[as.character(ev)])
    add <- sort(s$tstart); del <- sort(s$tstop)
    cum_add <- c(0, cumsum(w[order(s$tstart)]))
    cum_del <- c(0, cumsum(w[order(s$tstop)]))
    risk <- cum_add[findInterval(ev, add, left.open = TRUE) + 1] -
            cum_del[findInterval(ev, del, left.open = TRUE) + 1]
    inc <- vapply(seq_along(ev), function(j)
      sum(1 / (risk[j] - (0:(d_t[j] - 1)) / d_t[j] * ts_t[j])), numeric(1))
    list(ev = ev, lam = cumsum(inc))
  })
  names(lam0) <- keys

  # Target population: participants with A and without B before A; 5-year window from A diagnosis
  a2 <- which(is.finite(A_day) & (is.na(B_day) | B_day > A_day))
  cif_dep <- NA_real_; cif_nodep <- NA_real_; cif_ci <- rep(NA_real_, 4)
  cif_dep10 <- NA_real_; cif_nodep10 <- NA_real_; cif_ci10 <- rep(NA_real_, 4)
  rr_prog <- NA_real_; rr_prog_ci <- c(NA_real_, NA_real_)
  if (length(a2) > 0) {
    key_a2 <- paste(dt$region[idx][a2], dt$is_urban[idx][a2], dt$is_female[idx][a2])
    Xa2 <- model.matrix(xform, data = as.data.frame(
      dt_cov[match(pid[a2], dt_cov$Participant_ID)]))
    Xa2 <- Xa2[, colnames(Xa2) != "(Intercept)", drop = FALSE]
    keep_a2 <- complete.cases(Xa2)
    t0_a2 <- A_day[a2]
    dL <- numeric(length(a2)); dL10 <- numeric(length(a2))
    for (kk in keys) {
      if (length(lam0[[kk]]$ev) == 0) next
      ii <- which(key_a2 == kk & keep_a2)
      if (length(ii) == 0) next
      lam_c <- c(0, lam0[[kk]]$lam)
      base_i <- lam_c[findInterval(t0_a2[ii], lam0[[kk]]$ev) + 1]
      dL[ii]   <- lam_c[findInterval(t0_a2[ii] + H5,  lam0[[kk]]$ev) + 1] - base_i
      dL10[ii] <- lam_c[findInterval(t0_a2[ii] + H10, lam0[[kk]]$ev) + 1] - base_i
    }
    if (any(keep_a2)) {
      eta_x <- as.vector(Xa2 %*% bps_x)
      bA <- unname(b[nm_A]); bD <- unname(b[nm_D]); bAD <- unname(b[nm_AD])
      eta_nodep <- eta_x + bA
      eta_dep   <- eta_x + bA + bD + bAD
      cif_nodep <- 1 - mean(exp(-dL[keep_a2] * exp(eta_nodep[keep_a2])))
      cif_dep   <- 1 - mean(exp(-dL[keep_a2] * exp(eta_dep[keep_a2])))
      cif_nodep10 <- 1 - mean(exp(-dL10[keep_a2] * exp(eta_nodep[keep_a2])))
      cif_dep10   <- 1 - mean(exp(-dL10[keep_a2] * exp(eta_dep[keep_a2])))
      # 5-year progression risk ratio: depression vs non-depression among participants with A
      if (is.finite(cif_nodep) && cif_nodep > 0 && is.finite(cif_dep))
        rr_prog <- unname(cif_dep / cif_nodep)

      cif_ci <- tryCatch({
        draws <- MASS::mvrnorm(200, b, V)
        B_ps <- draws[, colnames(X_all), drop = FALSE]
        Xk <- Xa2[keep_a2, , drop = FALSE]
        dLk <- dL[keep_a2]
        dL10k <- dL10[keep_a2]
        nk <- nrow(Xk)
        M_A  <- matrix(draws[, nm_A],  nrow = nk, ncol = 200, byrow = TRUE)
        M_D  <- matrix(draws[, nm_D],  nrow = nk, ncol = 200, byrow = TRUE)
        M_AD <- matrix(draws[, nm_AD], nrow = nk, ncol = 200, byrow = TRUE)
        LR0 <- exp(Xk %*% t(B_ps) + M_A)
        LR1 <- exp(Xk %*% t(B_ps) + M_A + M_D + M_AD)
        cif0_m <- 1 - colMeans(exp(-dLk * LR0))
        cif1_m <- 1 - colMeans(exp(-dLk * LR1))
        cif0_m10 <- 1 - colMeans(exp(-dL10k * LR0))
        cif1_m10 <- 1 - colMeans(exp(-dL10k * LR1))
        rrp_m <- cif1_m / cif0_m  # kept for RR_prog CI; not output
        rrp_m <- rrp_m[is.finite(rrp_m)]
        if (length(rrp_m) >= 20)
          rr_prog_ci <- unname(quantile(rrp_m, c(0.025, 0.975)))
        cif_ci10 <- c(unname(quantile(cif0_m10, 0.025)), unname(quantile(cif0_m10, 0.975)),
                      unname(quantile(cif1_m10, 0.025)), unname(quantile(cif1_m10, 0.975)))
        c(unname(quantile(cif0_m, 0.025)), unname(quantile(cif0_m, 0.975)),
          unname(quantile(cif1_m, 0.025)), unname(quantile(cif1_m, 0.975)))
      }, error = function(err) rep(NA_real_, 4))
    }
  }

  # ---- DAPI and instantaneous excess risk (all on the HR scale, no CIF) ----
  # Excess: instantaneous excess relative to neither A nor depression (HR - 1)
  #   non-depressed population = HR_A - 1; depressed population = HR_A*HR_D*HR_AD - 1
  #   difference = the difference between the two = RR11 - RR10 (denominator of DAPI)
  # DAPI = RERI/(RR11-RR10), RERI = RR11 - RR10 - RR01 + 1
  # Stability criterion (data-driven, no arbitrary threshold): >=97.5% of denominator draws have the same sign and the point estimate is >0;
  # DAPI CI is reported only when the denominator sign is stable; otherwise NA
  hr_a <- unname(r_a$HR); hr_d <- unname(r_d$HR); hr_ad <- unname(r_ad$HR)
  rr11_h <- hr_a * hr_d * hr_ad
  rer_h  <- rr11_h - hr_a - hr_d + 1
  denp_h <- rr11_h - hr_a
  dapi_h <- unname(rer_h / denp_h)
  ex_nodep_h <- hr_a - 1
  ex_dep_h   <- rr11_h - 1
  ex_diff_h  <- denp_h
  flag_h     <- NA_integer_
  p_erd      <- NA_real_
  p_dapi     <- NA_real_
  dapi_ci    <- c(NA_real_, NA_real_)
  ex_n_ci    <- c(NA_real_, NA_real_)
  ex_d_ci    <- c(NA_real_, NA_real_)
  ex_diff_ci <- c(NA_real_, NA_real_)

  # CI: 5000 MVN draws of coefficients (depends only on the three exposure coefficients, not on baseline/individual data)
  dr_h <- tryCatch(MASS::mvrnorm(5000, b, V), error = function(e) NULL)
  if (!is.null(dr_h)) {
    bA_m <- dr_h[, nm_A]; bD_m <- dr_h[, nm_D]; bAD_m <- dr_h[, nm_AD]
    rr11_m <- exp(bA_m + bD_m + bAD_m)
    re_m  <- rr11_m - exp(bA_m) - exp(bD_m) + 1
    denp_m <- rr11_m - exp(bA_m)
    dapi_m <- re_m / denp_m
    same_frac <- function(x, pt) {
      x <- x[is.finite(x)]
      if (length(x) == 0 || !is.finite(pt)) return(NA_real_)
      mean(sign(x) == sign(pt))
    }
    fr_p <- same_frac(denp_m, denp_h)
    d_erd  <- denp_m[is.finite(denp_m)]
    if (length(d_erd) >= 200) p_erd <- mean(d_erd <= 0)
    d_dapi <- dapi_m[is.finite(dapi_m)]
    if (isTRUE(fr_p >= 0.975) && length(d_dapi) >= 200) p_dapi <- mean(d_dapi <= 0)
    flag_h <- if (!is.finite(denp_h)) NA_integer_ else
              if (denp_h > 0 && isTRUE(fr_p >= 0.975)) 1L else 0L
    q <- function(x) { x <- x[is.finite(x)]
      if (length(x) >= 200) unname(quantile(x, c(0.025, 0.975))) else c(NA_real_, NA_real_) }
    ex_n_ci    <- q(exp(bA_m) - 1)
    ex_d_ci    <- q(rr11_m - 1)
    ex_diff_ci <- q(denp_m)
    if (isTRUE(fr_p >= 0.975)) dapi_ci <- q(dapi_m)
  }
  # (Additive interaction on the CIF scale was removed in the compact output: excess risk uses instantaneous excess HR)

  cat(sprintf("    prog: HR=%.3f [%.3f-%.3f] | ExcessHR: nodep=%.3f dep=%.3f diff=%.3f | DAPI=%.3f (stable=%s)\n",
      r_pr$HR, r_pr$CI_low, r_pr$CI_high, ex_nodep_h, ex_dep_h, ex_diff_h, dapi_h, flag_h))
  cat(sprintf("    CIF5y: nodep=%.4f [%.4f-%.4f], dep=%.4f [%.4f-%.4f] | CIF10y: nodep=%.4f, dep=%.4f\n",
      cif_nodep, cif_ci[1], cif_ci[2], cif_dep, cif_ci[3], cif_ci[4], cif_nodep10, cif_dep10))

  data.frame(first_D = A, second_D = B,
             HR_prog = round(r_pr$HR, 3),
             CI_low_prog = round(r_pr$CI_low, 3),
             CI_high_prog = round(r_pr$CI_high, 3),
             CIF_nodep_5y = round(cif_nodep, 4),
             CIF_nodep_5y_lo = round(cif_ci[1], 4),
             CIF_nodep_5y_hi = round(cif_ci[2], 4),
             CIF_dep_5y = round(cif_dep, 4),
             CIF_dep_5y_lo = round(cif_ci[3], 4),
             CIF_dep_5y_hi = round(cif_ci[4], 4),
             CIF_nodep_10y = round(cif_nodep10, 4),
             CIF_nodep_10y_lo = round(cif_ci10[1], 4),
             CIF_nodep_10y_hi = round(cif_ci10[2], 4),
             CIF_dep_10y = round(cif_dep10, 4),
             CIF_dep_10y_lo = round(cif_ci10[3], 4),
             CIF_dep_10y_hi = round(cif_ci10[4], 4),
             ExcessHR_nodep = round(ex_nodep_h, 3),
             ExcessHR_nodep_lo = round(ex_n_ci[1], 3),
             ExcessHR_nodep_hi = round(ex_n_ci[2], 3),
             ExcessHR_dep = round(ex_dep_h, 3),
             ExcessHR_dep_lo = round(ex_d_ci[1], 3),
             ExcessHR_dep_hi = round(ex_d_ci[2], 3),
             ExcessHR_diff = round(ex_diff_h, 3),
             ExcessHR_diff_lo = round(ex_diff_ci[1], 3),
             ExcessHR_diff_hi = round(ex_diff_ci[2], 3),
             DAPI = round(dapi_h, 3),
             DAPI_lo = round(dapi_ci[1], 3),
             DAPI_hi = round(dapi_ci[2], 3),
             DAPI_stable = flag_h,
             p_erd = p_erd,
             p_dapi = p_dapi)
}

# ========================== 5. Fit pathway by pathway (checkpoints + optional local parallel) ==========================
# Overwriting in a synchronized directory may be temporarily locked; retry on failure
safe_fwrite <- function(x, path, retries = 6) {
  for (i in seq_len(retries)) {
    ok <- tryCatch({fwrite(x, path); TRUE},
                   error = function(e) { Sys.sleep(1); FALSE })
    if (ok) return(invisible(TRUE))
  }
  fwrite(x, path)  # Retries exhausted; write directly and expose the error
}

cl <- NULL
if (ncore > 1) {
  library(parallel)
  cl <- makeCluster(ncore)
  clusterEvalQ(cl, {library(data.table); library(survival)})
  clusterExport(cl, c("edges", "dt", "end_day_vec", "dep_day_vec", "dt_cov",
                      "ps_formula", "strata_formula", "n_paths",
                      "ps_vars", "H5", "H10", "MIN_A1_EVENTS", "OUT_COLS", "na_row",
                      "variant", "Xp_all"),
                envir = environment())
  cat(sprintf("PSOCK cluster with %d workers\n", ncore))
}

if (!dir.exists(temp_dir)) dir.create(temp_dir, recursive = TRUE)
chunks <- split(seq_len(n_paths), ceiling(seq_len(n_paths) / CHECKPOINT_N))
results <- list()
t_start <- Sys.time()
for (ch in chunks) {
  res_ch <- if (ncore > 1) parLapply(cl, ch, fit_pathway) else lapply(ch, fit_pathway)
  results <- c(results, res_ch)
  safe_fwrite(rbindlist(results),
              file.path(temp_dir, sprintf(".checkpoint_depression-pathway-driven-interaction-%s-BH.csv", variant)))
  cat(sprintf("Checkpoint: %d/%d pathways done, elapsed %.1f min\n",
      length(results), n_paths,
      as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
}
if (!is.null(cl)) stopCluster(cl)

# ========================== 6. Output ==========================
if (!dir.exists(temp_dir)) dir.create(temp_dir, recursive = TRUE)
out <- rbindlist(results)
out[, q_erd := p.adjust(p_erd, method = "BH")]
idx_st <- which(out$DAPI_stable == 1)
q_dapi_vec <- rep(NA_real_, nrow(out))
q_dapi_vec[idx_st] <- p.adjust(out$p_dapi[idx_st], method = "BH")
out[, q_dapi := q_dapi_vec]
print(head(out, 10))
cat(sprintf("BH q<0.05: ERD %d/%d; DAPI %d/%d
",
    sum(out$q_erd < 0.05, na.rm = TRUE), nrow(out),
    sum(out$q_dapi < 0.05, na.rm = TRUE), length(idx_st)))
cat(sprintf("NA rows (insufficient events / failed): %d / %d\n",
    sum(is.na(out$HR_prog)), nrow(out)))
out_file <- if (is.finite(DEBUG_N)) {
  file.path(temp_dir, sprintf("DEBUG_depression-pathway-driven-interaction-%s-BH.csv", variant))
} else {
  file.path(temp_dir, sprintf("depression-pathway-driven-interaction-%s-BH.csv", variant))
}
safe_fwrite(out, out_file)
try(file.remove(file.path(temp_dir, sprintf(".checkpoint_depression-pathway-driven-interaction-%s-BH.csv", variant))),
    silent = TRUE)

cat(sprintf("\nSaved: %s\n", out_file))
cat("Tip: after both variants finish, run 'Rscript scripts/08_pathway_interaction.R assemble' to build the xlsx\n")
