###############################################################################
# scripts/10_get_mtpi.R
# Compute the Multimorbidity Trajectory Position Index (MTPI) for each disease after depression in the global network
# Method: Lu et al. 2025 (PMID:40613322) - Multimorbidity Trajectory Position Index
#
# Definitions (consistent with the current global network):
# - Analysis population: incident depression after baseline (depression_event == 1 & depression_date > date_recruitment)
# - Disease set: nodes of the global network (diseases + death, excluding depression);
#   Network filter = coef_BIC_lambda & n_event >= 100 & Bonferroni p < 0.05/n & HR > 1 & from != to
# - Individual trajectory: at most one per person; depression = position 0; subsequent diseases ranked 1..k by date;
#   same-day diagnoses share the average rank; same-day diagnoses as depression are excluded (strictly after depression)
# - MTPI_X = simple mean of the rank of X among trajectories containing X (weight 1 per person); bootstrap B = 1000,
#   seed = 42, resample by person, report 2.5%/50%/97.5% quantiles
# - For each disease also report (point estimates only, no CI): number of cases after depression n / incidence density (per 1000 person-years) /
#   median interval between diagnoses (years)
# - Mean MTPI by group / cluster: weighted by the number of cases n (bootstrap weights use the case count in each draw),
#   report the point estimate and 2.5%/50%/97.5% quantiles; cluster assignment from
#   cluster_result.xlsx (sheet clusters); cluster names from cluster_names.xlsx;
#   diseases without a cluster (e.g., death) and single-disease clusters are excluded from the cluster sheet
# Output: mtpi.xlsx in results_dir (sheet "mtpi" = all nodes; "mtpi_by_group" = each group;
#   "mtpi_by_cluster" = each cluster)
###############################################################################

source("config.R")
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# ========================== 1. Global network node set ==========================
# Recompute the edge filter of the global network, matching dplyr semantics (NA comparisons are dropped):
#   coef_type=="coef_BIC_lambda" & n_event>=100 & Bonferroni p<0.05/n & HR>1 & from!=to
# Exclude edges involving death from the base network, then add death back as a node
load(file.path(results_dir, "effect_pairs_exposure1_overall.Rdata"))   # -> fit_batch_sex
d <- fit_batch_sex
d <- d[d$coef_type == "coef_BIC_lambda" & d$n_event >= 100, ]
d <- d[!is.na(d$`Pr(>|z|)`) & d$`Pr(>|z|)` < 0.05 / nrow(d), ]
d <- d[!is.na(d$`exp(coef)`) & d$`exp(coef)` > 1, ]
d <- d[!is.na(d$first_D) & !is.na(d$second_D) & d$first_D != d$second_D, ]
d_nodth <- d[d$first_D != "death" & d$second_D != "death", ]
nodes <- sort(unique(c(d$first_D, d$second_D)))
cat(sprintf("Global network: %d nodes (=%d diseases + death); edges: %d non-death + %d death\n",
            length(nodes), length(nodes) - 1, nrow(d_nodth),
            nrow(d) - nrow(d_nodth)))

stopifnot("death" %in% nodes, !("depression" %in% nodes))
n_d <- length(nodes)

# ========================== 2. Analysis population ==========================
load(file.path(data_dir, "analysis_data.Rdata"))
stopifnot(all(c(paste0(nodes, "_date"), paste0(nodes, "_event")) %in% names(analysis_data)))

# Shift the start date to retain participants with baseline depression
analysis_data$date_recruitment <- analysis_data$date_recruitment-1

idx <- which(analysis_data$depression_event == 1 &
             analysis_data$depression_date > analysis_data$date_recruitment)
n <- length(idx)
cat(sprintf("Post-baseline depression N = %d\n", n))

sub      <- analysis_data[idx, ]
dep_date <- sub$depression_date

# ========================== 3. Individual trajectories and ranks ==========================
# Long format: one row per person-disease (in trajectory only: event == 1 and after depression)
pairs <- vector("list", n_d)
for (j in seq_len(n_d)) {
  e  <- sub[[paste0(nodes[j], "_event")]]
  dt <- sub[[paste0(nodes[j], "_date")]]
  keep <- e == 1 & dt > dep_date
  if (any(keep)) pairs[[j]] <- cbind(pid = which(keep), disease = j,
                                     date = as.numeric(dt[keep]))
}
pairs <- do.call(rbind, pairs)
o <- order(pairs[, "pid"], pairs[, "date"])
pairs <- pairs[o, , drop = FALSE]
pid     <- pairs[, "pid"]
disease <- pairs[, "disease"]
# Rank by date within each person; ties share the average rank (depression = 0, subsequent diseases start at 1)
pos <- ave(pairs[, "date"], pid, FUN = function(x) rank(x, ties.method = "average"))

cat(sprintf("Trajectory pairs: %d; persons contributing: %d\n",
            nrow(pairs), length(unique(pid))))

# Summarize by disease: case count n_X and MTPI point estimate
agg_all <- rowsum(cbind(pos, 1), disease)
sum_pos <- cnt_all <- numeric(n_d)
kk <- as.integer(rownames(agg_all))
sum_pos[kk] <- agg_all[, 1]
cnt_all[kk] <- agg_all[, 2]
n_X        <- cnt_all
MTPI_point <- ifelse(n_X > 0, sum_pos / n_X, NA_real_)

# ========================== 4. Incidence density and median interval by disease ==========================
# Cases: event == 1 and diagnosis after depression
# Person-year denominator: exclude those with X before depression (event == 1 and not after depression), consistent with the numerator;
#           people without X have event == 0, and their X_date is set to the death/censoring date, so it is naturally the end of risk
incidence_density <- median_interval <- rep(NA_real_, n_d)
for (j in seq_len(n_d)) {
  e  <- sub[[paste0(nodes[j], "_event")]]
  dt <- sub[[paste0(nodes[j], "_date")]]
  cases <- e == 1 & dt > dep_date
  elig  <- e == 0 | cases
  py <- sum(as.numeric(dt[elig] - dep_date[elig])) / 365.25
  incidence_density[j] <- if (py > 0) n_X[j] / py * 1000 else NA_real_
  median_interval[j] <- if (n_X[j] > 0) {
    median(as.numeric(dt[cases] - dep_date[cases]) / 365.25)
  } else NA_real_
}

# ========================== 5. Bootstrap (MTPI only) ==========================
B <- 1000
set.seed(42)
pc        <- tabulate(pid, nbins = n)          # Number of diseases in each person's trajectory
row_start <- c(1L, 1L + cumsum(pc)[-n])        # Starting row for each person in the long table
boot_mat  <- matrix(NA_real_, nrow = B, ncol = n_d)   # MTPI in each draw
boot_n    <- matrix(NA_real_, nrow = B, ncol = n_d)   # Case count in each draw (weights for that draw)
for (b in seq_len(B)) {
  s <- sample.int(n, n, replace = TRUE)        # Resample by person
  r <- rep.int(row_start[s], pc[s]) + sequence(pc[s]) - 1L
  agg <- rowsum(cbind(pos[r], 1), disease[r])
  mtpi_b <- cnt_b <- rep(NA_real_, n_d)
  kk <- as.integer(rownames(agg))
  mtpi_b[kk] <- agg[, 1] / agg[, 2]
  cnt_b[kk]  <- agg[, 2]
  boot_mat[b, ] <- mtpi_b
  boot_n[b, ]  <- cnt_b
  if (b %% 200 == 0) cat(sprintf("  bootstrap %d/%d done\n", b, B))
}
qfun <- function(v) {
  if (all(is.na(v))) return(c(NA_real_, NA_real_, NA_real_))
  quantile(v, probs = c(0.025, 0.5, 0.975), na.rm = TRUE, names = FALSE)
}
qmat <- apply(boot_mat, 2, qfun)               # 3 x n_d
MTPI_p2.5  <- qmat[1, ]
MTPI_p50   <- qmat[2, ]
MTPI_p97.5 <- qmat[3, ]
n_boot_valid <- colSums(!is.na(boot_mat))

# ========================== 6. Output mtpi.xlsx in results_dir ==========================
disease_group <- readxl::read_xlsx(file.path(metadata_dir, "design.xlsx"), sheet = "definition3")[c("disease", "group")]
group <- disease_group$group[match(nodes, disease_group$disease)]
if (anyNA(group)) {
  warning("Some nodes have no group in design.xlsx: ",
          paste(nodes[is.na(group)], collapse = ", "))
}

out <- data.frame(
  disease                     = nodes,
  group                       = group,
  n                           = n_X,
  incidence_density_per1000py = round(incidence_density, 2),
  median_interval_years       = round(median_interval, 2),
  MTPI_point                  = round(MTPI_point, 2),
  MTPI_p2.5                   = round(MTPI_p2.5, 2),
  MTPI_p50                    = round(MTPI_p50, 2),
  MTPI_p97.5                  = round(MTPI_p97.5, 2),
  n_boot_valid                = n_boot_valid
)
out <- out[order(out$MTPI_point, -out$n, na.last = TRUE), ]
rownames(out) <- NULL

# ========================== 6b. Case-count-weighted mean MTPI by group (sheet2) ==========================
grp_names  <- sort(unique(group))
grp_n_dis  <- grp_point <- grp_p2.5 <- grp_p50 <- grp_p97.5 <-
  numeric(length(grp_names))
for (gi in seq_along(grp_names)) {
  m <- which(group == grp_names[gi])
  grp_n_dis[gi] <- length(m)
  w <- n_X[m]                                 # Point-estimate weight = full-sample case count
  grp_point[gi] <- sum(w * MTPI_point[m]) / sum(w)
  bm <- boot_mat[, m, drop = FALSE]           # Bootstrap: weighted by the case count of each draw
  bn <- boot_n[, m, drop = FALSE]
  v <- rowSums(bm * bn, na.rm = TRUE) / rowSums(bn)
  v[rowSums(bn) == 0] <- NA_real_
  q <- if (all(is.na(v))) rep(NA_real_, 3) else
    quantile(v, probs = c(0.025, 0.5, 0.975), na.rm = TRUE, names = FALSE)
  grp_p2.5[gi] <- q[1]; grp_p50[gi] <- q[2]; grp_p97.5[gi] <- q[3]
}
out_group <- data.frame(
  group      = grp_names,
  n_diseases = grp_n_dis,
  MTPI_point = round(grp_point, 2),
  MTPI_p2.5  = round(grp_p2.5, 2),
  MTPI_p50   = round(grp_p50, 2),
  MTPI_p97.5 = round(grp_p97.5, 2)
)
out_group <- out_group[order(out_group$MTPI_point), ]
rownames(out_group) <- NULL

# ========================== 6c. Case-count-weighted mean MTPI by cluster (sheet3) ==========================
cluster_diseases <- readxl::read_xlsx(file.path(results_dir, "cluster_result.xlsx"), sheet = "clusters")
cluster_names    <- readxl::read_xlsx(file.path(metadata_dir, "cluster_names.xlsx"), sheet = "cluster_names")
cl_label <- function(x) {
  lab <- cluster_names$name_en[match(x, cluster_names$cluster)]
  ifelse(is.na(lab), as.character(x), lab)
}
cl <- cluster_diseases$cluster[match(nodes, cluster_diseases$disease)]
if (anyNA(cl)) {
  cat("Diseases without a cluster assignment (excluded from sheet3):",
      paste(nodes[is.na(cl)], collapse = ", "), "\n")
}
cl_names <- sort(unique(cl[!is.na(cl)]))
cl_sizes <- sapply(cl_names, function(x) sum(cl == x, na.rm = TRUE))
cl_keep  <- cl_names[cl_sizes > 1]             # Single-disease clusters are not averaged
if (any(cl_sizes == 1)) {
  cat("Single-disease clusters are not averaged:",
      paste(sprintf("cluster %s (%s)",
                    cl_names[cl_sizes == 1],
                    cl_label(cl_names[cl_sizes == 1])),
            collapse = ", "), "\n")
}
cl_n_dis <- cl_point <- cl_p2.5 <- cl_p50 <- cl_p97.5 <- numeric(length(cl_keep))
for (ci in seq_along(cl_keep)) {
  m <- which(cl == cl_keep[ci])
  cl_n_dis[ci] <- length(m)
  w <- n_X[m]                                 # Point-estimate weight = full-sample case count
  cl_point[ci] <- sum(w * MTPI_point[m]) / sum(w)
  bm <- boot_mat[, m, drop = FALSE]           # Bootstrap: weighted by the case count of each draw
  bn <- boot_n[, m, drop = FALSE]
  v <- rowSums(bm * bn, na.rm = TRUE) / rowSums(bn)
  v[rowSums(bn) == 0] <- NA_real_
  q <- if (all(is.na(v))) rep(NA_real_, 3) else
    quantile(v, probs = c(0.025, 0.5, 0.975), na.rm = TRUE, names = FALSE)
  cl_p2.5[ci] <- q[1]; cl_p50[ci] <- q[2]; cl_p97.5[ci] <- q[3]
}
out_cluster <- data.frame(
  cluster     = cl_keep,
  name        = cl_label(cl_keep),
  n_diseases  = cl_n_dis,
  MTPI_point  = round(cl_point, 2),
  MTPI_p2.5   = round(cl_p2.5, 2),
  MTPI_p50    = round(cl_p50, 2),
  MTPI_p97.5  = round(cl_p97.5, 2)
)
out_cluster <- out_cluster[order(out_cluster$MTPI_point), ]
rownames(out_cluster) <- NULL

if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(list(mtpi = out, mtpi_by_group = out_group,
                            mtpi_by_cluster = out_cluster),
                       file = file.path(results_dir, "mtpi.xlsx"), rowNames = FALSE)
  cat("Written with openxlsx\n")
} else if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(list(mtpi = out, mtpi_by_group = out_group,
                           mtpi_by_cluster = out_cluster),
                      path = file.path(results_dir, "mtpi.xlsx"))
  cat("Written with writexl\n")
} else {
  stop("openxlsx or writexl is required")
}

cat(sprintf("Done. Rows: %d; diseases with n=0: %d\n", nrow(out), sum(n_X == 0)))
cat(sprintf("MTPI summary: min=%.2f max=%.2f (%d diseases with n > 0)\n",
            min(out$MTPI_point, na.rm = TRUE),
            max(out$MTPI_point, na.rm = TRUE), sum(n_X > 0)))
cat("Top rows:\n")
print(head(out[, c("disease", "n", "incidence_density_per1000py",
                   "median_interval_years", "MTPI_point", "MTPI_p50")], 10))
cat("death row:\n")
print(out[out$disease == "death", ])
cat("Group mean MTPI (n-weighted, sheet2):\n")
print(out_group)
cat("Cluster mean MTPI (n-weighted, sheet3):\n")
print(out_cluster)
