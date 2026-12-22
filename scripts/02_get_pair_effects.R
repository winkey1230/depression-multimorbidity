###############################################################################-#
## get effect for disease pairs stratified by depression
###############################################################################-#
#### Parameters
# Optional command-line arguments: Rscript scripts/02_get_pair_effects.R [sex] [exposure_status] [ncores]




source("config.R")
source("functions/comorbidity-fun.R")
load(file.path(data_dir, "analysis_data.Rdata"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) args <- c("overall", "1", "10")

sex <- if (length(args) >= 1) args[1] else "female"
exposure_status <- if (length(args) >= 2) args[2] else 1
ncores <- if (length(args) >= 3) as.integer(args[3]) else 10

n_at_least <- 100
window_time_day <- 90

cat("sex:",sex,"\n")
cat("exposure_status:",exposure_status,"\n")
cat("n_at_least:",n_at_least,"\n")
cat("ncores:",ncores,"\n")

coef_type_target <- "coef_unadjusted_D"
Dall_target <- load(file = file.path(results_dir, paste0("effect_depression_", sex, ".Rdata"))) %>% get %>%
  filter(coef_type == coef_type_target | is.na(coef_type)) %>%
  filter(n_event >= n_at_least & !is.na(coef_type)) %>%
  rename(p_effect = `Pr(>|z|)`,HR = `exp(coef)`) %>%
  filter(p_effect < 0.05/nrow(.)) %>%
  filter(HR > 1) %>%
  pull(second_D)

ps_vars <- c("alcohol_status","Townsend_deprivation","household_income",
             "education","ethnic","smoking_status","smoking_positive",
             "met_minutes","BMI","waist","diet_total_score")

if(sex == "overall"){
  data_sex <- analysis_data
  match_exact <- c("region","is_urban","is_female")
} else{
  data_sex <- subset(analysis_data,is_female == (sex == "female"))
  match_exact <- c("region","is_urban")
}


getAB_fun <- ifelse(exposure_status == 1,getAB_Ctrue_batch,getAB_Cfalse_batch)

fit_batch_sex <- getAB_fun(
  data           = data_sex,
  id             = "Participant_ID",
  D_all          = Dall_target,
  C              = "depression",
  start_date     = "date_recruitment",
  adjusted_D     = setdiff(Dall_target,"death"),
  matchvar_exact = match_exact,
  matchvar_fuzzy = "age_at_recruitment",
  caliper_fuzzy  = 4,
  covariates_ps  = ps_vars,
  caliper_ps_sd  = 0.2,
  ratio          = 4,
  window_time    = window_time_day,
  ncore          = ncores,
  cv_for_lambda  = F,
  seed           = 1
)
save(fit_batch_sex, file = file.path(results_dir, paste0("effect_pairs_exposure", exposure_status, "_", sex, ".Rdata")))
write.csv(fit_batch_sex, file = file.path(results_dir, paste0("effect_pairs_exposure", exposure_status, "_", sex, ".csv")))








