################################################################################
## Associations between depression and each disease
###############################################################################
source("config.R")
source("functions/comorbidity-fun.R")
load(file.path(data_dir, "analysis_data.Rdata"))
sex <- "overall"




n_cores <- 10
window_time_day <- 90

Dall <- names(analysis_data) %>% grep(pattern = "_event$",value = T) %>%
  gsub("_event$","",.) %>%
  setdiff("depression")
n_D <- length(Dall)
As <- rep("depression",n_D)
Bs <- Dall

ps_vars <- c("alcohol_status","Townsend_deprivation","household_income",
             "education","ethnic","smoking_status","smoking_positive",
             "met_minutes","BMI","waist","diet_total_score")

cat(sprintf("running %s \n",sex))
if(sex == "overall"){
  data_sex <- analysis_data 
  match_exact <- c("region","is_urban","is_female")
} else{
  data_sex <- subset(analysis_data,is_female == (sex == "female"))
  match_exact <- c("region","is_urban")
}
fit_batch_sex <- getAB_batch(
  data           = data_sex,
  id             = "Participant_ID",
  As             = As,
  Bs             = Bs,
  start_date     = "date_recruitment",
  adjusted_D     = setdiff(Dall,"death"),
  matchvar_exact = match_exact,
  matchvar_fuzzy = "age_at_recruitment",
  caliper_fuzzy  = 4,
  covariates_ps  = ps_vars,
  caliper_ps_sd  = 0.2,
  ratio          = 4,
  window_time    = window_time_day,
  ncore          = n_cores,
  cv_for_lambda  = F,
  seed           = 1
)
save(fit_batch_sex, file = file.path(results_dir, paste0("effect_depression_", sex, ".Rdata")))
write.csv(fit_batch_sex, file = file.path(results_dir, paste0("effect_depression_", sex, ".csv")))