# Install and load all necessary packages  

if (!"remotes" %in% rownames(installed.packages())) {
  install.packages("remotes")}

library(remotes)

if (!"esmpack" %in% rownames(installed.packages())) {
  remotes::install_github("wviechtb/esmpack")}

if(!require(pacman))
  install.packages("pacman")
pacman::p_load(
  "here",
  "ggplot2",
  "rrcov",
  "Hmisc",
  "sysfonts",
  "showtext",
  "ggh4x",
  "cowplot",
  "gtsummary",
  "gt",
  "future",
  "furrr",
  "dplyr",
  "tidyr",
  "vegan",
  "tibble",
  "purrr",
  "flextable",
  "patchwork"
)

library(lme4)
library(dynr)
library(psych)
library(lavaan)
library(dplyr)

# source functions necessary for estimating indices and dfa
source('00_functions.R')

# Load data stage 2
data <- read.csv('data/WARND_stage2_c1234_trainingset_around_30min_v2025_11_10.csv', sep = ';')

data <- data |> 
  filter(!is.na(counter))

#Relevant EMA items and their response times: 
ema_items <-  c("sad_d", "stressed_d", "overwhelm_d", "nervous_d", "ruminate_d", "irritable_d", "cheerful_d", "motivated_d", "relaxed_d")
rt_ema_items <- paste0("rt_", ema_items)

# Convert rt variables to correct format instead of character
data <- data %>%
  mutate(
    across(all_of(rt_ema_items), ~ gsub("T", " ", .x)),
    across(all_of(rt_ema_items), ~ gsub("Z", "", .x)))

# Analysis
# Individually define all indices (call functions for each separately)
sd_within_assessment <- calc_within_assessment_sd(data = data, 
                                          items = ema_items)
mahalanobis <- calc_indicator_mahalanobis(data = data, 
                                          items = ema_items)
robust_pca <- calc_indicator_rob_PCA_orthogonal_distance(data = data, 
                                          items = ema_items)
psychometric_antonym <- calc_psychometric_antonym_violations(data = data, 
                                          items = ema_items,
                                          antonym_pair = c("stressed_d", "relaxed_d"),
                                          # cor_threshold = 0.45,
                                          antonym_maxvalue_threshold = 4)
mean_response_times <- calc_summary_response_times(data = data, 
                                          items = rt_ema_items,
                                          summary = "mean")
sd_response_times <- calc_summary_response_times(data = data, 
                                                   items = rt_ema_items,
                                                   summary = "sd")
items_at_mode <- calc_mode_percentage(data = data, 
                                          items = ema_items)
longstring <- calc_longstring_counts(data = data, 
                                          items = ema_items,
                                     rt_items = rt_ema_items)

# join all indices in one dataframe
df_indices <- sd_within_assessment %>%
  left_join(mahalanobis, by = c('external_id', 'counter')) %>%
  left_join(robust_pca, by = c('external_id', 'counter')) %>%
  left_join(psychometric_antonym, by = c('external_id', 'counter')) %>%
  left_join(mean_response_times, by = c('external_id', 'counter')) %>%
  left_join(sd_response_times, by = c('external_id', 'counter')) %>%
  left_join(items_at_mode, by = c('external_id', 'counter')) %>%
  left_join(longstring, by = c('external_id', 'counter'))

# save results
saveRDS(df_indices,'df_indices_.RDS')

# ------------------
# -----This section estimates wp reliability (DFA) if you want to do it yourself--------

warnd_ema <- data[, c("external_id", "date", "day_num",
                      "prompt_num", "prompt_time", "sad_d", "stressed_d", 
                      "overwhelm_d", "nervous_d", "ruminate_d", 
                      "irritable_d", "cheerful_d", 
                      "motivated_d", "relaxed_d")]

# Create pa vector, 3 items
pa <- c('relaxed_d', 'cheerful_d', 'motivated_d')

# Create na vector, 6 items
na <- c('irritable_d', 'ruminate_d', 'nervous_d', 'overwhelm_d', 'stressed_d', 'sad_d')

## Remove rows with complete missingness for all PAs 
# Identify number of missing values per row
n_miss_pa <- apply(warnd_ema[, c(pa)], 1, function(x) sum(is.na(x)))

warnd_pa <- warnd_ema[n_miss_pa != 3, ]

## Remove rows with complete missingness for all NAs
# Identify number of missing values per row
n_miss_na <- apply(warnd_ema[, c(na)], 1, function(x) sum(is.na(x)))

warnd_na <- warnd_ema[n_miss_na != 6, ]

# compute compliance per participant
compliance_pa <- esmpack::calc.nomiss('external_id', 'external_id', warnd_pa)
compliance_na <- esmpack::calc.nomiss('external_id', 'external_id', warnd_na)

rm(n_miss_pa, n_miss_na)

# Identify participants with less than 50 observations PA
warnd_pa_exclude50 <- names(which(compliance_pa < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_pa_50 <- warnd_pa[!(warnd_pa$external_id %in% warnd_pa_exclude50), ]

# View how many participants are left PA
length(unique(warnd_pa_50$external_id)) #1168

# Create time variable that is increasing pa
warnd_pa_50 <- warnd_pa_50 %>%
  arrange(external_id, date, prompt_num) %>%
  group_by(external_id) %>%
  mutate(time = row_number()) %>%
  ungroup()

# Identify participants with less than 50 observations NA
warnd_na_exclude50 <- names(which(compliance_na < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_na_50 <- warnd_na[!(warnd_na$external_id %in% warnd_na_exclude50), ]

# View how many participants are left NA
length(unique(warnd_na_50$external_id)) #1168

# Create time variable that is increasing na
warnd_na_50 <- warnd_na_50 %>%
  arrange(external_id, date, prompt_num) %>%
  group_by(external_id) %>%
  mutate(time = row_number()) %>%
  ungroup()

rm(warnd_pa_exclude50, warnd_na_exclude50, warnd_pa, warnd_na)

# make sure both are data frame class
warnd_pa_50 <- as.data.frame(warnd_pa_50)
warnd_na_50 <- as.data.frame(warnd_na_50)

# remove problematic participants PA
bad_id_pa <- c('s189131752','s766624685','s936618974') 
warnd_pa_50 <- warnd_pa_50[!(warnd_pa_50$external_id %in% bad_id_pa),]
# remove problematic participants NA
bad_id_na <- c('s189131752','s422669026','s429030730','s473668130','s511810968','s690920015','s766624685','s936618974')
warnd_na_50 <- warnd_na_50[!(warnd_na_50$external_id %in% bad_id_na),]

# note: to see the id of the participants, use (e.g.):
# unique(warnd_pa_50$external_id)[114]

#run dfa function 
dfa_omega_pa <- esm_dfa_omega(data = warnd_pa_50, idlab = 'external_id', timelab = 'time', items = pa)

dfa_omega_na <- esm_dfa_omega(data = warnd_na_50, idlab = 'external_id', timelab = 'time', items = na)

# Save results
saveRDS(dfa_omega_pa, 'rel_coef/dfa_omega_pa_parameters.rds')
saveRDS(dfa_omega_na, 'rel_coef/dfa_omega_na_parameters.rds')

# Identify Negative IDs (for checking purposes)
neg_ids_pa <- dfa_omega_pa$dfa_omega %>%
  filter(dfa_omega < 0) %>%
  pull('external_id') # 0
neg_ids_na <- dfa_omega_na$dfa_omega %>%
  filter(dfa_omega < 0) %>%
  pull('external_id') # 0

# Remove negative ids
dfa_omega_pa$dfa_omega <- dfa_omega_pa$dfa_omega %>%
  mutate(dfa_omega = ifelse(external_id %in% neg_ids_pa,
                            NA,dfa_omega))
dfa_omega_na$dfa_omega <- dfa_omega_na$dfa_omega %>%
  mutate(dfa_omega = ifelse(external_id %in% neg_ids_na,
                            NA,dfa_omega))

# Identify participants with any close to 0 variances
near_zero_pa <- sapply(dfa_omega_pa$dynr_list, function(x) {
  pars <- coef(x)
  pars["innovar"] < 1e-8 ||
    any(pars[grep("^merror_", names(pars))] < 1e-8)})

which(near_zero_pa)

near_zero_na <- sapply(dfa_omega_na$dynr_list, function(x) {
  pars <- coef(x)
  pars["innovar"] < 1e-8 ||
    any(pars[grep("^merror_", names(pars))] < 1e-8)})

which(near_zero_na)

suspects_pa <- which(near_zero_pa)

data.frame(
  id = dfa_omega_pa$dfa_omega$external_id[suspects_pa],
  omega = dfa_omega_pa$dfa_omega$dfa_omega[suspects_pa],
  phi = sapply(suspects_pa, function(i) coef(dfa_omega_pa$dynr_list[[i]])["phi"]),
  innovar = sapply(suspects_pa, function(i) coef(dfa_omega_pa$dynr_list[[i]])["innovar"]))

suspects_na <- which(near_zero_na)

data.frame(
  id = dfa_omega_na$dfa_omega$external_id[suspects_na],
  omega = dfa_omega_na$dfa_omega$dfa_omega[suspects_na],
  phi = sapply(suspects_na, function(i) coef(dfa_omega_na$dynr_list[[i]])["phi"]),
  innovar = sapply(suspects_na, function(i) coef(dfa_omega_na$dynr_list[[i]])["innovar"]))

# extract id and omega for each pa and na
pa_omega <- dfa_omega_pa$dfa_omega[,c('external_id', 'dfa_omega')]
na_omega <- dfa_omega_na$dfa_omega[,c('external_id', 'dfa_omega')]

#rename dfa columns
colnames(pa_omega)[2] <- 'omega_pa'
colnames(na_omega)[2] <- 'omega_na'

#combine omega by id for pa and na
omega_pp <- merge(pa_omega, na_omega, by = 'external_id', all = TRUE)

#save as rds
saveRDS(omega_pp, 'rel_coef/dfa_omega_pp.rds')

#---------- here you can just load the already estimates omegas per person, in 1 file both PA and NA

wp_rel <- readRDS('rel_coef/dfa_omega_pp.rds')

# Summary stats of DFA
summary(wp_rel)

sum(complete.cases(wp_rel == TRUE)) # 1109 complete PA and NA estimates

