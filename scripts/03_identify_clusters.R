################################################################################
## Multimorbidity cluster identification (multi-resolution consensus clustering)
## See the manuscript Methods for methodological details and decision rules.
##
## Pipeline:
##   0 Parameters -> 1 Input freeze -> 2 Graph construction -> 3 Derive gamma bounds -> 4 Ensemble + co-membership matrix P
##   -> 5 Cluster extraction (P>=tau connected components + k-core) -> 6 Split/merge of loose clusters
##   -> 7 Numbering and labels -> 8 Margin -> 9 Output cluster_result.xlsx
##
## Output: cluster_result.xlsx in results_dir
##   sheet1 clusters         Disease-level assignment (including unclassified cluster U)
##   sheet2 cluster_summary Cluster-level summary (n / cliqueness / meanP / medianP / minP, etc.)
##   sheet3 inter_module_P  10x10 mean inter-cluster co-membership matrix
##   sheet4 run_metadata    Key-value reproducibility record
################################################################################

library(tidyverse)
library(openxlsx)
library(writexl)
library(igraph)

source("config.R")
t_start <- Sys.time()

## ============================ 0. Parameters ============================
sex                 <- "overall"          # This version runs the overall cohort only
n_at_least          <- 100
coef_type_target    <- "coef_BIC_lambda"

tau                 <- 0.80               # Pairwise co-membership threshold (valley of the P distribution)
k_core              <- 3                  # k-core: each cluster has at least 4 diseases
cliq_threshold      <- 0.95               # Cliqueness threshold
module_min_size     <- k_core + 1         # Matches the k-core rule

gamma_search_max    <- 0.40               # Upper bound of the resolution search
gamma_step          <- 0.005
max_cluster_pct     <- 0.40               # Gamma lower bound: largest cluster no more than 40%
n_rep               <- 20                 # Replicates per gamma value

split_k_max         <- 12                 # Maximum K when splitting loose clusters
split_plateau_delta <- 1                  # t increment < 1 is treated as a plateau
merge_frac          <- 0.50               # Merge if >=50% of cross-group pairs have P >= 0.9
merge_p             <- 0.90

borderline_minP     <- 0.85
seed_base           <- 20261020
out_file            <- file.path(results_dir, "cluster_result.xlsx")

## ============================ 1. Input freeze ============================
f_in <- file.path(results_dir, paste0("effect_pairs_exposure1_", sex, ".Rdata"))
env_in <- new.env()
load(f_in, envir = env_in)
stopifnot(exists("fit_batch_sex", envir = env_in))
fit <- env_in$fit_batch_sex

d1 <- fit %>%
  filter(coef_type == coef_type_target | is.na(coef_type)) %>%
  filter(n_event >= n_at_least & !is.na(coef_type))
N_test <- nrow(d1)

sig <- d1 %>%
  rename(p_effect = `Pr(>|z|)`, HR = `exp(coef)`) %>%
  filter(p_effect < 0.05 / N_test) %>%
  filter(HR > 1) %>%
  filter(first_D != "death" & second_D != "death") %>%
  transmute(first_D, second_D, coef, se = `se(coef)`)

cat(sprintf("Input : %s\n", f_in))
cat(sprintf("        N_test = %d, threshold = %.3e, significant directed pairs = %d\n",
            N_test, 0.05 / N_test, nrow(sig)))

## ============================ 2. Graph construction ============================
## Note: the left-hand side of the aggregate formula must be named weight; otherwise E(g)$weight is NULL,
##       and Leiden will silently run on an unweighted graph.
build_graph <- function(coef_vec) {
  d <- data.frame(
    node1  = pmin(sig$first_D, sig$second_D),
    node2  = pmax(sig$first_D, sig$second_D),
    weight = coef_vec,
    stringsAsFactors = FALSE
  )
  a <- aggregate(weight ~ node1 + node2, data = d, FUN = sum)
  graph_from_data_frame(a, directed = FALSE)
}

g  <- build_graph(sig$coef)
W  <- E(g)$weight
nd <- V(g)$name
n  <- length(nd)

stopifnot(!is.null(W), length(W) == ecount(g))

cat(sprintf("Graph : %d nodes, %d edges, weight range [%.2f, %.2f]\n",
            n, ecount(g), min(W), max(W)))

## ============================ 3. Gamma range (bounds derived from the data) ============================
## Lower bound: first gamma where the largest cluster has <=40% of nodes (prevents one giant cluster)
## Upper bound: first gamma where the number of communities K >= n / m_min (prevents over-fragmentation)
##       Equivalent to the average community size falling to m_min = k_core + 1 = 4
gamma_scan   <- seq(0.005, gamma_search_max, by = gamma_step)
n_scan_rep   <- 20                       # Replicates per gamma in the scan (median used to reduce noise)
gamma_lo     <- NA_real_
gamma_hi     <- NA_real_
for (r in gamma_scan) {
  mx <- numeric(n_scan_rep)
  kk <- integer(n_scan_rep)
  for (b in seq_len(n_scan_rep)) {
    set.seed(1000 + b)
    sz <- table(cluster_leiden(g, weights = W, resolution = r)$membership)
    mx[b] <- max(sz) / n
    kk[b] <- length(sz)
  }
  if (is.na(gamma_lo) && median(mx) <= max_cluster_pct) gamma_lo <- r
  if (is.na(gamma_hi) && median(kk) >= n / module_min_size) gamma_hi <- r
}
if (is.na(gamma_lo)) {
  stop("No feasible lower bound: no resolution gives a maximum cluster <= 40% of nodes.")
}
if (is.na(gamma_hi)) {
  stop(sprintf("No feasible upper bound: K never reaches n/module_min_size = %.1f within [0.005, %.2f].",
               n / module_min_size, gamma_search_max))
}
if (gamma_hi <= gamma_lo) {
  stop(sprintf("Derived gamma_hi (%.3f) <= gamma_lo (%.3f); check the network.", gamma_hi, gamma_lo))
}
grid <- seq(gamma_lo, gamma_hi, by = gamma_step)

cat(sprintf("Gamma : [%.3f, %.3f], %d values x %d replicates = %d runs\n",
            gamma_lo, gamma_hi, length(grid), n_rep, length(grid) * n_rep))

## ============================ 4. Ensemble + co-membership matrix P ============================
P <- matrix(0, n, n, dimnames = list(nd, nd))

for (gi in seq_along(grid)) {
  for (b in seq_len(n_rep)) {
    set.seed(seed_base + gi * 100 + b)              # Unique seed per run
    cf <- sig$coef + rnorm(nrow(sig)) * sig$se      # SE perturbation with topology fixed
    gp <- build_graph(cf)
    m  <- cluster_leiden(gp, weights = E(gp)$weight,
                         resolution = grid[gi])$membership
    names(m) <- V(gp)$name
    m  <- m[nd]                                     # Force the same order as nd
    P  <- P + outer(m, m, "==")
  }
  cat(sprintf("  gamma %2d/%d (%.3f) done\n", gi, length(grid), grid[gi]))
}
P <- P / (length(grid) * n_rep)

## ============================ 5. Cluster extraction ============================
internal_P <- function(z) P[z, z][lower.tri(P[z, z])]
cliqueness <- function(z) mean(internal_P(z) >= tau)

gr0 <- graph_from_adjacency_matrix(P >= tau, mode = "undirected", diag = FALSE)
cm  <- components(gr0)

candidates <- list()
for (i in seq_len(cm$no)) {
  z <- names(cm$membership)[cm$membership == i]
  if (length(z) <= k_core) next                       # k-core automatically excludes clusters with <= k diseases
  sg   <- induced_subgraph(gr0, z)
  keep <- names(V(sg))[coreness(sg) >= k_core]
  if (length(keep) >= 2) candidates[[length(candidates) + 1]] <- keep
}
cat(sprintf("Candidates after k-core: %d\n", length(candidates)))

## ---- 5.1 Splitting loose clusters (t-score profile) ----
t_profile <- function(z, K) {
  sub <- P[z, z]
  hc  <- hclust(as.dist(1 - sub), method = "average")
  cl  <- cutree(hc, k = K)
  same <- outer(cl, cl, "==")
  lt   <- lower.tri(sub)
  w <- sub[lt][ same[lt]]
  b <- sub[lt][!same[lt]]
  tt <- tryCatch(t.test(w, b), error = function(e) NULL)
  list(K = K,
       t = if (is.null(tt)) NA_real_ else unname(tt$statistic),
       groups = split(names(cl), cl))
}

split_candidate <- function(z) {
  if (length(z) < 6) return(NULL)                     # Too small to split
  Ks   <- 2:min(split_k_max, length(z) - 1)
  prof <- lapply(Ks, function(K) t_profile(z, K))
  ts   <- sapply(prof, `[[`, "t")

  ## Effective K: at least 2 reportable groups (>=3 diseases); smaller groups are treated as residual and merged into U
  valid <- sapply(prof, function(p) sum(lengths(p$groups) >= 3) >= 2)
  valid[is.na(ts)] <- FALSE

  plat <- which(Ks >= 3 & valid &
                c(FALSE, diff(ts)) < split_plateau_delta)

  if (length(plat) > 0) {
    pick <- min(plat); plateau <- TRUE
  } else if (any(valid)) {
    pick <- which(valid)[which.max(ts[valid])]; plateau <- FALSE
  } else {
    return(NULL)
  }
  list(groups = prof[[pick]]$groups, plateau = plateau, K = prof[[pick]]$K)
}

merge_groups <- function(groups) {
  repeat {
    if (length(groups) < 2) break
    hit <- NULL
    for (i in seq_len(length(groups) - 1)) {
      for (j in (i + 1):length(groups)) {
        if (mean(P[groups[[i]], groups[[j]]] >= merge_p) >= merge_frac) {
          hit <- c(i, j); break
        }
      }
      if (!is.null(hit)) break
    }
    if (is.null(hit)) break
    groups[[hit[1]]] <- c(groups[[hit[1]]], groups[[hit[2]]])
    groups[[hit[2]]] <- NULL
  }
  groups
}

## ---- 5.2 Evaluate each candidate ----
final_modules <- list()
split_no_plateau <- FALSE

for (z in candidates) {
  if (cliqueness(z) >= cliq_threshold) {
    final_modules[[length(final_modules) + 1]] <- z
  } else {
    res <- split_candidate(z)
    if (is.null(res)) {
      cat(sprintf("  candidate n=%d: not splittable -> U\n", length(z)))
      next                                            # Merge the whole cluster into U
    }
    if (!res$plateau) split_no_plateau <- TRUE
    cat(sprintf("  candidate n=%d -> K=%d (plateau=%s), parts: %s\n",
                length(z), res$K, res$plateau,
                paste(sort(lengths(res$groups), decreasing = TRUE), collapse = "+")))
    parts <- merge_groups(res$groups)
    for (p in parts) {
      if (length(p) >= module_min_size && cliqueness(p) >= cliq_threshold) {
        final_modules[[length(final_modules) + 1]] <- sort(p)
      }
    }
  }
}

## ---- 5.3 Numbering: descending by size, ties by smallest disease name ----
if (length(final_modules) == 0) {
  stop("No module passed the criteria; check tau / k-core / cliqueness thresholds.")
}
ord <- order(-sapply(final_modules, length),
             sapply(final_modules, function(z) min(z)))
final_modules <- final_modules[ord]
ids <- paste0("M", seq_along(final_modules))
names(final_modules) <- ids

## Unclassified cluster
assigned <- unlist(final_modules)
u_diseases <- sort(setdiff(nd, assigned))
module_list <- c(final_modules, list(U = u_diseases))
all_ids <- c(ids, "U")

cat(sprintf("Modules: %d | assigned %d | unclassified %d\n",
            length(final_modules), length(assigned), length(u_diseases)))

## ============================ 6. Labels (automatically generated) ============================
disease_group <- openxlsx::read.xlsx(file.path(metadata_dir, "design.xlsx"), sheet = "definition3") %>%
  select(disease, group)

module_label <- function(z) {
  grp <- disease_group %>%
    filter(disease %in% z) %>%
    count(group, sort = TRUE)
  if (nrow(grp) == 0) {
    return(list(dominant = NA_character_, top = NA_character_, label = "Unlabeled"))
  }
  dom <- grp$group[1]
  pct <- grp$n[1] / sum(grp$n)
  list(dominant = dom,
       top      = paste(head(grp$group, 3), collapse = " / "),
       label    = paste0(dom, if (pct >= 0.5) "-dominant" else "-mixed"))
}

labels <- lapply(module_list, module_label)
labels[["U"]] <- list(dominant = NA_character_, top = NA_character_,
                      label = "Unclassified")

## ============================ 7. margin ============================
## margin = mean P within own cluster - maximum mean P with any other cluster (excluding U)
margin_of <- function(d, own) {
  own_mean <- mean(P[d, setdiff(module_list[[own]], d)])
  other_ids <- setdiff(ids, own)
  if (length(other_ids) == 0) return(NA_real_)
  other_max <- max(sapply(other_ids, function(k) mean(P[d, module_list[[k]]])))
  own_mean - other_max
}

## ============================ 8. Summary tables ============================
## ---- Sheet 1 ----
assign_df <- bind_rows(lapply(names(module_list), function(k) {
  data.frame(disease = module_list[[k]], cluster = k, stringsAsFactors = FALSE)
})) %>%
  mutate(
    cluster_label = sapply(cluster, function(k) labels[[k]]$label),
    margin = mapply(function(d, k) {
      if (k == "U") NA_real_ else margin_of(d, k)
    }, disease, cluster),
    status = if_else(cluster == "U", "unclassified", "module")
  )

clusters_df <- data.frame(disease = nd, stringsAsFactors = FALSE) %>%
  left_join(assign_df, by = "disease") %>%
  left_join(disease_group, by = "disease") %>%
  select(disease, cluster, cluster_label, group, margin, status) %>%
  mutate(margin = round(margin, 3)) %>%
  arrange(cluster, disease)

## ---- Sheet 2 ----
summary_df <- bind_rows(lapply(all_ids, function(k) {
  z <- module_list[[k]]
  s <- if (length(z) > 1) internal_P(z) else NA_real_
  data.frame(
    cluster         = k,
    cluster_label   = labels[[k]]$label,
    status          = if_else(k == "U", "unclassified", "module"),
    n_diseases      = length(z),
    n_pairs         = choose(length(z), 2),
    meanP           = round(mean(s), 3),
    medianP         = round(median(s), 3),
    minP            = round(min(s), 3),
    cliqueness      = round(mean(s >= tau), 3),
    borderline      = min(s) < borderline_minP,
    dominant_group  = labels[[k]]$dominant,
    top_groups      = labels[[k]]$top,
    diseases        = paste(sort(z), collapse = ", "),
    stringsAsFactors = FALSE
  )
}))

## ---- Sheet 3 ----
K <- length(all_ids)
M <- matrix(NA_real_, K, K, dimnames = list(all_ids, all_ids))
for (i in seq_len(K)) for (j in seq_len(K)) {
  if (i == j) {
    s <- internal_P(module_list[[all_ids[i]]])
    M[i, j] <- if (length(s)) mean(s) else NA_real_
  } else {
    M[i, j] <- mean(P[module_list[[all_ids[i]]], module_list[[all_ids[j]]]])
  }
}
inter_module_df <- data.frame(cluster = all_ids, round(M, 3),
                              check.names = FALSE)

## ---- Sheet 4:run_metadata ----
fi <- file.info(f_in)
meta_df <- data.frame(
  key = c(
    "input_file", "input_md5", "input_mtime",
    "n_nodes", "n_edges", "weight_min", "weight_max",
    "coef_type_target", "n_at_least", "n_test", "bonferroni_threshold",
    "n_sig_directed_edges",
    "gamma_lo", "gamma_hi", "gamma_step", "n_gamma",
    "gamma_lo_derived", "gamma_hi_derived", "gamma_bound_rule",
    "n_rep", "n_runs",
    "tau", "k_core", "cliqueness_threshold", "module_min_size",
    "merge_rule", "module_id_rule",
    "split_k_max", "split_plateau_delta", "split_no_plateau",
    "seed_rule",
    "n_modules", "n_unclassified",
    "run_time_sec", "timestamp",
    "r_version", "igraph_version"
  ),
  value = c(
    f_in, as.character(tools::md5sum(f_in)), format(fi$mtime),
    n, ecount(g), round(min(W), 3), round(max(W), 3),
    coef_type_target, n_at_least, N_test, signif(0.05 / N_test, 3),
    nrow(sig),
    gamma_lo, gamma_hi, gamma_step, length(grid),
    TRUE, TRUE,
    sprintf("median of %d runs per gamma; lower: first gamma with max cluster <=40%% of nodes; upper: first gamma with K >= n/module_min_size", n_scan_rep),
    n_rep, length(grid) * n_rep,
    tau, k_core, cliq_threshold, module_min_size,
    sprintf(">=%.0f%% of cross-pairs with P>=%.2f -> merge", 100 * merge_frac, merge_p),
    "module size descending, ties by smallest disease name",
    split_k_max, split_plateau_delta, split_no_plateau,
    sprintf("%d + gamma_index*100 + rep", seed_base),
    length(final_modules), length(u_diseases),
    round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1),
    format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    R.version.string, as.character(packageVersion("igraph"))
  ),
  stringsAsFactors = FALSE
)

## ============================ 9. Output ============================
write_xlsx(
  list(
    clusters        = clusters_df,
    cluster_summary = summary_df,
    inter_module_P  = inter_module_df,
    run_metadata    = meta_df
  ),
  out_file
)

cat(sprintf("\nSaved: %s\n", out_file))
cat(sprintf("Modules: %d | Unclassified: %d\n",
            length(final_modules), length(u_diseases)))
for (k in ids) {
  cat(sprintf("  %-3s n=%2d  %-28s meanP=%.3f minP=%.3f cliqueness=%.2f\n",
              k, length(module_list[[k]]), labels[[k]]$label,
              summary_df$meanP[summary_df$cluster == k],
              summary_df$minP[summary_df$cluster == k],
              summary_df$cliqueness[summary_df$cluster == k]))
}
cat(sprintf("  U   n=%2d  %-28s meanP=%.3f\n",
            length(u_diseases), "Unclassified",
            summary_df$meanP[summary_df$cluster == "U"]))
if (split_no_plateau) {
  cat("WARNING: no t plateau found during module subdivision (split_no_plateau = TRUE)\n")
}
