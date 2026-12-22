###############################################################################-#
## Shared utility functions
## Used for estimating disease-pair effects under exposure density sampling (EDS)
##
## This file is sourced by comorbidity-fun.R
## Users should not source this file directly
##
## Dependencies: tidyverse, gtools, doSNOW, data.table, survival, glmnet
##
## ==== Methodological overview ====
##
## Exposure Density Sampling (EDS) is a nested case-control design
## for time-to-event analyses with a time-varying exposure.
##
## Core workflow:
## 1. Propensity score (PS) estimation: estimate the propensity of exposure A using a stratified Cox model
## 2. Risk-set sampling: at each exposure event time, sample controls from the risk set by matching variables
## 3. Post-matching processing: define follow-up intervals and build time-varying covariates (tmerge)
## 4. Effect estimation: penalized LASSO-Cox regression followed by an unpenalized post-selection Cox model
##
## Five model variants:
## - Unadjusted: exposure only, no adjustment for other diseases
## - AIC-lambda: LASSO lambda chosen to minimize AIC
## - BIC-lambda: LASSO lambda chosen to minimize BIC (more conservative)
## - CV-min: cross-validation lambda minimizing the deviance
## - CV-1se: most regularized lambda within one standard error from cross-validation
##
## LASSO strategy: the exposure is never penalized (penalty.factor = 0); other diseases receive L1 penalty,
## giving automatic variable selection.
###############################################################################-#


# ---- Bin continuous variables ----

#' Bin a continuous variable into categories with a fixed bandwidth
#'
#' @param x A numeric vector, the continuous variable to discretize
#' @param bandwidth Width of each bin
#' @return An integer vector giving the category index of each observation
#' @keywords internal
cut_cat <- function(x, bandwidth) {
  breaks_seq <- seq(from = min(x), to = max(x), by = bandwidth)
  breaks_seq[which.max(breaks_seq)] <- max(x)
  cat_value <- cut(x, breaks = breaks_seq, include.lowest = TRUE) %>% as.integer
  cat_value
}


# ---- LASSO information criteria ----

#' Select the optimal lambda by AIC and BIC from a glmnet fit
#'
#' @param fit A glmnet or cv.glmnet fitted object
#' @param n Integer, effective sample size (number of events) for the BIC penalty
#' @return A list containing lambda.AIC and lambda.BIC
#' @keywords internal
extractAICBIC.glmnet <- function(fit, n) {
  df_seq <- fit$df
  deviance <- fit$nulldev * (1 - fit$dev.ratio)
  aic <- deviance + 2 * df_seq
  bic <- deviance + df_seq * log(n)
  return(list(lambda.AIC = fit$lambda[which.min(aic)],
              lambda.BIC = fit$lambda[which.min(bic)]))
}


# ---- Adaptive LASSO hyperparameter selection ----

#' Adaptively select LASSO hyperparameters according to the post-matching sample size
#'
#' Balances computation speed and accuracy. Larger samples use more aggressive acceleration
#' (fewer lambda values, higher minimum lambda ratio, fewer CV folds).
#'
#' @param n_total Integer, total number of rows in the matched dataset
#' @return A list containing nlambda_val, lambda_min_ratio_val,
#'   nfolds_val, and control_list (control arguments passed to glmnet)
#' @keywords internal
select_lasso_parameters <- function(n_total) {
  if (n_total > 100000) {
    # Very large sample acceleration (100k+)
    nlambda_val <- 18
    lambda_min_ratio_val <- 0.12
    nfolds_val <- 5
    mxitnr_val <- 12
    epsnr_val <- 1e-4
  } else if (n_total > 50000) {
    # Extreme acceleration (50k+ samples)
    nlambda_val <- 22
    lambda_min_ratio_val <- 0.1
    nfolds_val <- 5
    mxitnr_val <- 15
    epsnr_val <- 1e-4
  } else if (n_total > 20000) {
    # Aggressive acceleration (20k-50k samples)
    nlambda_val <- 30
    lambda_min_ratio_val <- 0.08
    nfolds_val <- 5
    mxitnr_val <- 15
    epsnr_val <- 1e-4
  } else if (n_total > 5000) {
    # Moderate acceleration (5k-20k samples)
    nlambda_val <- 35
    lambda_min_ratio_val <- 0.05
    nfolds_val <- 8
    mxitnr_val <- 18
    epsnr_val <- 1e-4
  } else if (n_total > 1000) {
    # Mild acceleration (1k-5k samples)
    nlambda_val <- 40
    lambda_min_ratio_val <- 0.03
    nfolds_val <- 10
    mxitnr_val <- 20
    epsnr_val <- 5e-5
  } else {
    # Conservative for small samples (<1000 samples)
    nlambda_val <- 50
    lambda_min_ratio_val <- 0.01
    nfolds_val <- 10
    mxitnr_val <- 25
    epsnr_val <- 1e-5
  }
  control_list <- list(
    maxit   = 2000,
    mxitnr  = mxitnr_val,
    epsnr   = epsnr_val,
    fdev    = 1e-4,
    thresh  = 1e-5,   # relax coordinate-descent convergence (default 1e-7)
    pmax    = 60,     # limit max nonzero variables (default: no limit)
    itrace  = 0
  )
  return(list(
    nlambda_val = nlambda_val,
    lambda_min_ratio_val = lambda_min_ratio_val,
    nfolds_val = nfolds_val,
    control_list = control_list
  ))
}


# ---- Match-variable processing ----

#' Bin fuzzy matching variables
#'
#' For each fuzzy matching variable, use cut_cat to create a categorical version with the specified caliper bandwidth.
#'
#' @param data Data frame containing the matching variables
#' @param matchvar_fuzzy Character vector of fuzzy matching variable names
#' @param caliper_fuzzy Numeric vector of caliper widths corresponding to matchvar_fuzzy
#' @return A data frame with added _cat columns
#' @keywords internal
build_matchvar_categories <- function(data, matchvar_fuzzy, caliper_fuzzy) {
  for (i in seq_along(matchvar_fuzzy)) {
    data[, paste0(matchvar_fuzzy[i], "_cat")] <- cut_cat(
      data[, matchvar_fuzzy[i]], caliper_fuzzy[i]
    )
  }
  return(data)
}


# ---- Propensity score ----

#' Compute the propensity score
#'
#' Estimate the propensity score of exposure A using a stratified Cox model.
#' Model: Surv(ps_time_var, A_event) ~ covariates_ps + strata(matchvar_exact) + strata(matchvar_fuzzy_cat)
#'
#' @param data Data frame containing all variables
#' @param covariates_ps Character vector of covariate names for the PS model
#' @param matchvar_exact Character vector of exact matching variable names
#' @param matchvar_fuzzy_cat Character vector of categorical fuzzy matching variable names (with _cat suffix)
#' @param caliper_ps_sd Numeric scalar, caliper for PS matching (in units of the SD of PS)
#' @param ps_time_var Character, name of the time variable in the PS model Surv ("A_time" or "A_time_o")
#' @param ps_filter_expr Character expression used to filter the data for PS fitting (e.g., "B_time >= A_time")
#' @return A data frame with added ps and ps_cat columns
#' @keywords internal
calculate_propensity_score <- function(data, covariates_ps, matchvar_exact,
                                        matchvar_fuzzy_cat, caliper_ps_sd,
                                        ps_time_var = "A_time",
                                        ps_filter_expr = NULL) {
  # Filter the data used to fit the PS model
  data_fit_ps <- if (!is.null(ps_filter_expr)) {
    subset(data, eval(parse(text = ps_filter_expr)))
  } else {
    data
  }

  # Build the PS formula (conditional concatenation; supports empty matchvar_exact and matchvar_fuzzy_cat)
  cov_part <- paste0(covariates_ps, collapse = "+")
  strata_vars <- c(matchvar_exact, matchvar_fuzzy_cat)
  if (length(strata_vars) > 0) {
    strata_part <- paste0(" + ", paste0(paste0("strata(", strata_vars, ")"), collapse = "+"))
  } else {
    strata_part <- ""
  }
  rhs <- if (nchar(cov_part) > 0) paste0(cov_part, strata_part) else "1"
  ps_formula <- as.formula(paste0("Surv(", ps_time_var, ", A_event) ~ ", rhs))

  fit_ps <- coxph(ps_formula, data = data_fit_ps)
  data$ps <- predict(fit_ps, newdata = data, type = "lp", reference = "sample")
  caliper_val <- caliper_ps_sd * sd(data$ps)
  names(caliper_val) <- "ps"
  data$ps_cat <- cut_cat(data$ps, caliper_val)
  return(data)
}


# ---- Compile/load the Rcpp acceleration module ----
# In fork mode (mclapply), child processes inherit the compiled function and skip recompilation
# In socket mode each worker compiles once
local({
  if (exists("eds_match_rcpp_v4", envir = .GlobalEnv, inherits = FALSE)) {
    return(invisible(NULL))
  }

  src_file <- sys.frame(1)$ofile
  rcpp_path <- if (!is.null(src_file) && nchar(src_file) > 0L) {
    file.path(dirname(normalizePath(src_file)), "eds_rcpp.cpp")
  } else {
    "eds_rcpp.cpp"
  }
  # Fallback: try functions/eds_rcpp.cpp
  if (!file.exists(rcpp_path)) rcpp_path <- file.path("functions", "eds_rcpp.cpp")
  if (file.exists(rcpp_path)) Rcpp::sourceCpp(rcpp_path)
})

# ---- Exposure density sampling (EDS) ----

#' Perform exposure density sampling (EDS) matching
#'
#' For each unique (A_time, matching variables) combination, sample controls from the risk set at that time
#' by matching variables. This is the core step of the EDS method.
#'
#' ## EDS methodology
#'
#' EDS is a nested case-control sampling design for time-to-event data with a time-varying exposure:
#' 1. **Risk-set formation**: for each exposure event at time t, the risk set consists of all individuals
#'    still at risk of the outcome at time t (i.e., without the outcome and not censored).
#' 2. **Matching**: within each risk set, controls are matched to the exposed individual by:
#'    - Exact matching variables (e.g., sex, region)
#'    - Fuzzy matching variables (e.g., age, BMI), binned by caliper
#'    - Propensity score bins (estimated by a time-to-exposure Cox model)
#'
#' @param data data.table containing A_time, B_time, matchvar_names, etc.
#' @param matchvar_names Character vector of matching variable names (including _cat and ps_cat)
#' @param ratio Integer, number of controls per exposed individual
#' @param window_time Numeric (days), minimum time gap between A and B
#' @param seed Integer, random seed
#' @param exposure_filter_expr Character expression filtering the exposed group (e.g., "A_time + window_time < B_time & A_event == 1")
#' @param control_filter_expr Character expression filtering control candidates (uses start_time_i as the current index time)
#' @param id Character, name of the individual identifier column
#' @param include_C_time Logical, whether control_dt includes the C_time column (used for Ctrue/Cfalse control filtering)
#' @param trace Logical, print progress every 100 groups
#' @return A list containing data_matched_list (list of matched data) and exposure_dt (exposed data.table)
#' @keywords internal
run_eds_sampling <- function(data, matchvar_names, ratio, window_time, seed,
                              exposure_filter_expr, control_filter_expr,
                              id, include_C_time = FALSE, trace = FALSE) {
  set.seed(seed)
  data <- as.data.table(data)
  data[, row_number := .I]

  # ---- Pre-parse filter expressions (avoid repeated parsing in the loop) ----
  exposure_filter_call <- parse(text = exposure_filter_expr)[[1]]

  # ---- Automatically detect the C-condition direction (for vectorized filtering on the narrow set) ----
  c_condition <- "none"
  if (include_C_time) {
    if (grepl("C_time\\s*<=\\s*start_time_i", control_filter_expr)) {
      c_condition <- "lte"
    } else if (grepl("C_time\\s*>\\s*start_time_i", control_filter_expr)) {
      c_condition <- "gt"
    }
  }

  # ---- Precompute column name vectors (avoid .. scoping issues) ----
  exp_cols  <- c("A_time", matchvar_names, "row_number")
  uniq_cols <- c("A_time", matchvar_names)
  map_cols  <- c(matchvar_names, "ctrl_group")
  ctrl_cols <- if (include_C_time) {
    c("A_time", "B_time", "C_time", matchvar_names, "row_number")
  } else {
    c("A_time", "B_time", matchvar_names, "row_number")
  }

  # ---- Build the exposure pool ----
  exposure_dt <- data[eval(exposure_filter_call),
    exp_cols, with = FALSE
  ][, group_id := .GRP, by = c("A_time", matchvar_names)]

  # ---- Build the control pool: group by matching variables and sort by pmin(A_time, B_time) ----
  control_dt <- data[, ctrl_cols, with = FALSE]
  # pmin(A_time, B_time) > t  <=>  A_time > t & B_time > t
  # After pre-sorting, binary search locates the threshold and avoids full-table scans every round
  control_dt[, `:=`(
    time_min  = pmin(A_time, B_time),
    ctrl_group = .GRP
  ), by = matchvar_names]
  setkeyv(control_dt, c("ctrl_group", "time_min"))

  # ---- Split the control pool by ctrl_group (ascending time_min within each group) ----
  ctrl_split_cols <- if (include_C_time) {
    c("row_number", "time_min", "C_time")
  } else {
    c("row_number", "time_min")
  }
  ctrl_dt_list <- split(
    control_dt[, ctrl_split_cols, with = FALSE],
    control_dt$ctrl_group
  )
  # ---- Pre-extract the time_min vector list (speeds up findInterval) ----
  ctrl_time_list <- lapply(ctrl_dt_list, `[[`, "time_min")

  # ---- Mapping from exposed group to control group (one-time join) ----
  unique_exposure_dt <- unique(exposure_dt[, uniq_cols, with = FALSE])
  ctrl_group_map <- unique(
    control_dt[, map_cols, with = FALSE]
  )
  unique_exposure_dt <- merge(
    unique_exposure_dt, ctrl_group_map,
    by = matchvar_names, all.x = TRUE, sort = FALSE
  )
  n_exposure_group <- nrow(unique_exposure_dt)

  # ---- Pre-extraction (same optimization as the previous version) ----
  exposure_rows_by_group <- split(exposure_dt$row_number, exposure_dt$group_id)
  id_vec <- data[[id]]

  data_matched_list <- vector("list", n_exposure_group)

  for (idx in seq_len(n_exposure_group)) {
    tryCatch({
      start_time_i <- unique_exposure_dt[idx, A_time]
      ctrl_group_i <- unique_exposure_dt[idx, ctrl_group]
      exposure_row_i <- exposure_rows_by_group[[as.character(idx)]]

      # ---- Control filtering: binary search + vectorized C condition ----
      if (is.na(ctrl_group_i)) {
        control_row_i <- NA_integer_
      } else {
        tvec <- ctrl_time_list[[ctrl_group_i]]
        # findInterval: position of the last value <= threshold; +1 = first value > threshold
        lo <- findInterval(start_time_i + window_time, tvec) + 1L
        if (lo <= length(tvec)) {
          grp <- ctrl_dt_list[[ctrl_group_i]]
          cand <- grp[lo:.N]  # Only rows meeting the time criterion (already matched on matchvar)
          if (c_condition == "lte") {
            cand <- cand[C_time <= start_time_i]
          } else if (c_condition == "gt") {
            cand <- cand[C_time > start_time_i]
          }
          control_row_i <- sort(cand$row_number)
          # Keep the original behavior: no match yields NA (for caller anyNA removal)
          if (length(control_row_i) == 0L) control_row_i <- NA_integer_
        } else {
          control_row_i <- NA_integer_
        }
      }

      control_row_sampling_i <- if (length(control_row_i) <= 1L) {
        control_row_i
      } else {
        sample(control_row_i,
               size = min(length(exposure_row_i) * ratio, length(control_row_i)))
      }

      out <- data.table(
        id_val     = c(id_vec[exposure_row_i], id_vec[control_row_sampling_i]),
        start_time = start_time_i,
        exposure   = c(rep(1L, length(exposure_row_i)),
                       rep(0L, length(control_row_sampling_i)))
      )
      setnames(out, "id_val", id)
      data_matched_list[[idx]] <- out
    }, error = function(e) {
      message(id, " ", paste(id_vec[exposure_row_i], collapse = ","), " ", e$message)
    })
    if (trace && idx %% 100 == 0) {
      cat(round(idx / n_exposure_group * 100), "%", " ")
    }
  }

  return(list(
    data_matched_list = data_matched_list,
    exposure_dt = exposure_dt
  ))
}


# ---- Disease-pair parsing ----

#' Parse disease pairs: generate all ordered pairs from D_all automatically, or use explicit As/Bs
#'
#' This is the common entry logic for all batch functions.
#'
#' @param data Data frame used to validate column names
#' @param D_all Character vector or missing. If provided, generate all ordered pairs (permutations)
#' @param As Character vector, first disease of each pair
#' @param Bs Character vector, second disease of each pair
#' @param adjusted_D Character vector of disease names to adjust for
#' @param C Character or NULL, the conditioning disease (excluded from D_all)
#' @return A list containing As, Bs, adjusted_D, n_pair,
#'   A_dates, B_dates, A_events, B_events, first_Ds, second_Ds
#' @keywords internal
resolve_disease_pairs <- function(data, D_all, As, Bs, adjusted_D, C = NULL) {
  if (!missing(D_all)) {
    if (!missing(As) || !missing(Bs)) {
      warning("The parameters As and Bs have been omitted")
    }
    if (any(duplicated(D_all))) stop("D_all have duplicated values")
    if (!is.null(C)) D_all <- setdiff(D_all, C)
    if (missing(adjusted_D)) adjusted_D <- D_all
    d_pairs <- gtools::permutations(length(D_all), 2, D_all)
    As <- d_pairs[, 1]
    Bs <- d_pairs[, 2]
  } else {
    if (missing(As) || missing(Bs)) {
      stop("These variables As and Bs cannot be missing")
    }
    if (length(As) != length(Bs)) {
      stop("These variables As and Bs must have the same length")
    }
    if (any(As == Bs)) stop("Disease A and B have the same value")
  }

  n_pair <- length(As)
  if (!all(c(paste0(As, "_date"), paste0(Bs, "_event")) %in% names(data))) {
    stop("Some D_event or D_date is not in data")
  }
  if (!is.null(C) && C %in% c(As, Bs)) {
    stop("C cannot be included in As or Bs")
  }

  return(list(
    As = As, Bs = Bs, adjusted_D = adjusted_D, n_pair = n_pair,
    A_dates = paste0(As, "_date"), B_dates = paste0(Bs, "_date"),
    A_events = paste0(As, "_event"), B_events = paste0(Bs, "_event"),
    first_Ds = As, second_Ds = Bs
  ))
}

# ---- Rcpp-accelerated EDS sampling ----
run_eds_sampling_rcpp <- function(data, matchvar_names, ratio, window_time,
                                   seed, exposure_filter_expr,
                                   control_filter_expr, id,
                                   include_C_time = FALSE, trace = FALSE) {
  set.seed(seed)
  data <- as.data.table(data)
  data[, row_number := .I]

  exposure_filter_call <- parse(text = exposure_filter_expr)[[1]]
  c_condition <- "none"
  if (include_C_time) {
    if (grepl("C_time\\s*<=\\s*start_time_i", control_filter_expr)) {
      c_condition <- "lte"
    } else if (grepl("C_time\\s*>\\s*start_time_i", control_filter_expr)) {
      c_condition <- "gt"
    }
  }
  c_cond_int <- switch(c_condition, none = 0L, lte = 1L, gt = 2L)

  exp_cols  <- c("A_time", matchvar_names, "row_number")
  uniq_cols <- c("A_time", matchvar_names)
  map_cols  <- c(matchvar_names, "ctrl_group")
  ctrl_cols <- if (include_C_time) {
    c("A_time", "B_time", "C_time", matchvar_names, "row_number")
  } else {
    c("A_time", "B_time", matchvar_names, "row_number")
  }

  exposure_dt <- data[eval(exposure_filter_call),
    exp_cols, with = FALSE
  ][, group_id := .GRP, by = c("A_time", matchvar_names)]

  control_dt <- data[, ctrl_cols, with = FALSE]
  control_dt[, `:=`(
    time_min  = pmin(A_time, B_time),
    ctrl_group = .GRP
  ), by = matchvar_names]
  setkeyv(control_dt, c("ctrl_group", "time_min"))

  ctrl_split_cols <- if (include_C_time) {
    c("row_number", "time_min", "C_time")
  } else {
    c("row_number", "time_min")
  }
  ctrl_dt_list <- split(
    control_dt[, ctrl_split_cols, with = FALSE],
    control_dt$ctrl_group
  )
  ctrl_time_list <- lapply(ctrl_dt_list, `[[`, "time_min")
  ctrl_row_list  <- lapply(ctrl_dt_list, `[[`, "row_number")
  ctrl_C_list    <- if (include_C_time) lapply(ctrl_dt_list, `[[`, "C_time") else list()

  unique_exposure_dt <- unique(exposure_dt[, uniq_cols, with = FALSE])
  ctrl_group_map <- unique(control_dt[, map_cols, with = FALSE])
  unique_exposure_dt <- merge(
    unique_exposure_dt, ctrl_group_map,
    by = matchvar_names, all.x = TRUE, sort = FALSE
  )

  exposure_rows_by_group <- split(exposure_dt$row_number, exposure_dt$group_id)
  id_vec <- data[[id]]                        # Keep the original type; do not change RNG state
  id_is_int <- is.integer(id_vec)
  id_is_num <- is.numeric(id_vec) && !id_is_int
  ctrl_group_use <- unique_exposure_dt$ctrl_group
  ctrl_group_use[is.na(ctrl_group_use)] <- 0L

  # ---- C++ acceleration (v4: native RNG + preallocation + reuse, ~2x faster than v3 Rcpp::sample) ----
  rcpp_res <- eds_match_rcpp_v4(
    ctrl_time_list    = ctrl_time_list,
    ctrl_row_list     = ctrl_row_list,
    ctrl_Ctime_list   = ctrl_C_list,
    unique_A_time     = unique_exposure_dt$A_time,
    unique_ctrl_group = ctrl_group_use,
    exp_rows_list     = exposure_rows_by_group,
    id_vec            = id_vec,
    ratio             = as.integer(ratio),
    window_time       = as.numeric(window_time),
    c_condition       = c_cond_int,
    trace             = isTRUE(trace),
    seed              = seed
  )

  # ---- Split back into data_matched_list by group_sizes ----
  id_out    <- rcpp_res$id_out
  start_out <- rcpp_res$start_out
  exp_out   <- rcpp_res$exp_out
  gsizes    <- rcpp_res$group_sizes
  if (id_is_int) { id_out <- as.integer(id_out); na_id <- NA_integer_ }
  else if (id_is_num) { id_out <- as.numeric(id_out); na_id <- NA_real_ }
  else na_id <- NA_character_

  n_groups <- nrow(unique_exposure_dt)
  data_matched_list <- vector("list", n_groups)
  pos <- 1L
  for (idx in seq_len(n_groups)) {
    exp_rows <- exposure_rows_by_group[[as.character(idx)]]
    n_exp <- length(exp_rows)
    gs <- if (idx <= length(gsizes)) gsizes[idx] else NA_integer_

    if (!is.na(gs) && gs > 0L && pos + gs - 1L <= length(id_out)) {
      end_pos <- pos + gs - 1L
      out <- data.table(id_val = id_out[pos:end_pos],
                        start_time = start_out[pos:end_pos],
                        exposure = exp_out[pos:end_pos])
      pos <- end_pos + 1L
    } else {
      # Fallback: no controls in this group or gs unavailable
      out <- data.table(
        id_val     = c(id_vec[exp_rows], na_id),
        start_time = unique_exposure_dt[idx, A_time],
        exposure   = c(rep(1L, n_exp), 0L)
      )
    }
    setnames(out, "id_val", id)
    data_matched_list[[idx]] <- out
  }

  list(data_matched_list = data_matched_list, exposure_dt = exposure_dt)
}
