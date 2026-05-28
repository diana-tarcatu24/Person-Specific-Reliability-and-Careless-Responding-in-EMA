#-------------------------------
# SENSITIVITY ANALYSIS
#-------------------------------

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
library(tidyr)

# source functions necessary for estimating indices and dfa
source('00_functions.R')

# Load LatentGOLD output data
ml_lpa <- read.table('lpa/Model2.txt', header = TRUE, sep = "", dec = ".")
# Load data that also has counter variable; the LatentGOLD output reordered the measurement occasions
# Therefore we have to merge and reorder the observations using the input file
ml_lpa_c <- read.table('lpa/indices_unstandardized.dat', header = TRUE, sep = ",", dec = ".")

# Merge them by indices and id
full <- left_join(ml_lpa, ml_lpa_c,
                  by = c('external_id','assessment_sd','mahalanobis_dist',
                         'robustpca_dist','anto_violations','average_response_time',
                         'longstring_count','mode_count'))

# Load original dataset for affect items and day/beep numbers
original <- read.csv('data/WARND_stage2_c1234_trainingset_around_30min_v2025_11_10.csv', sep = ';')

original <- original |> 
  filter(!is.na(counter))

# Join datasets
data <- inner_join(original,full,
                  by = c('external_id','counter'))


# Reduced dataset (only variables we need: id, affect, profile, day/prompt numbers)
warnd_ema <- data[, c("external_id", "counter","date", "day_num",
                      "prompt_num", "prompt_time", "sad_d", "stressed_d", 
                      "overwhelm_d", "nervous_d", "ruminate_d", 
                      "irritable_d", "cheerful_d", 
                      "motivated_d", "relaxed_d","Modal.1")]

rm(full,original,ml_lpa,ml_lpa_c)

# Remove observations classified as profile 2 (coded as 2, inconsistent)
inconsistent <- warnd_ema %>%
  filter(Modal.1 != 2)

# Remove observations classified as profile 3 (coded as 3, invariable)
invariable <- warnd_ema %>%
  filter(Modal.1 != 3)

# Remove observations classified as profile 4 (coded as 4, slowRT)
slowRT <- warnd_ema %>%
  filter(Modal.1 != 4)

#----------------------------------------------
# Run DFA for removal of inconsistent profile -----------
#-------------------------------------
# Create pa vector, 3 items
pa <- c('relaxed_d', 'cheerful_d', 'motivated_d')

# Create na vector, 6 items
na <- c('irritable_d', 'ruminate_d', 'nervous_d', 'overwhelm_d', 'stressed_d', 'sad_d')

## Remove rows with complete missingness for all PAs 
# Identify number of missing values per row
n_miss_pa <- apply(inconsistent[, c(pa)], 1, function(x) sum(is.na(x)))

warnd_pa <- inconsistent[n_miss_pa != 3, ]

## Remove rows with complete missingness for all NAs
# Identify number of missing values per row
n_miss_na <- apply(inconsistent[, c(na)], 1, function(x) sum(is.na(x)))

warnd_na <- inconsistent[n_miss_na != 6, ]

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
length(unique(warnd_pa_50$external_id)) #1107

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
length(unique(warnd_na_50$external_id)) #1107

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
bad_id_pa <- 's430932310' 
warnd_pa_50 <- warnd_pa_50[!(warnd_pa_50$external_id %in% bad_id_pa),]
# remove problematic 
bad_id_na <- 's965160590'
warnd_na_50 <- warnd_na_50[!(warnd_na_50$external_id %in% bad_id_na),]


#run dfa function 
dfa_omega_pa <- esm_dfa_omega(data = warnd_pa_50, idlab = 'external_id', timelab = 'time', items = pa)

dfa_omega_na <- esm_dfa_omega(data = warnd_na_50, idlab = 'external_id', timelab = 'time', items = na)

# extract id and omega for each pa and na
pa_omega_inconsistent <- dfa_omega_pa$dfa_omega[,c('external_id', 'dfa_omega')]
na_omega_inconsistent <- dfa_omega_na$dfa_omega[,c('external_id', 'dfa_omega')]

#rename dfa columns
colnames(pa_omega_inconsistent)[2] <- 'omega_pa_inconsistent'
colnames(na_omega_inconsistent)[2] <- 'omega_na_inconsistent'

#combine omega by id for pa and na
omega_pp_inconsistent <- merge(pa_omega_inconsistent, na_omega_inconsistent, by = 'external_id', all = TRUE)

#save as rds
saveRDS(omega_pp_inconsistent, 'rel_coef/dfa_omega_pp_inconsistent.rds')

# Plots inconsistent
# Create histograms to view the distributions of omega for PA, then NA
ggplot(omega_pp_inconsistent, aes(x = omega_pa_inconsistent)) + 
  geom_histogram(aes(y = after_stat(density)), fill = 'darkolivegreen4') +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega[PA]^w),
       y = "Density",
       title = "Inconsistent Filtered Dataset PA")

ggplot(omega_pp_inconsistent, aes(x = omega_na_inconsistent)) + 
  geom_histogram(aes(y = after_stat(density)), fill = 'darkseagreen') +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega["NA"]^w),
       y = "Density",
       title = "Inconsistent Filtered Dataset NA")

# Create scatterplot of the PA and NA omegas
ggplot(omega_pp_inconsistent, aes(x = omega_pa_inconsistent, y = omega_na_inconsistent)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = 'darkseagreen4') +
  labs(x = expression(omega["PA"]^w),
       y = expression(omega["NA"]^w),
       title = "Inconsistent Filtered Dataset PA x NA") + 
  ggpubr::stat_cor()

#----------------------------------------------
# Run DFA for removal of invariable profile -----------
#-------------------------------------

## Remove rows with complete missingness for all PAs 
# Identify number of missing values per row
n_miss_pa <- apply(invariable[, c(pa)], 1, function(x) sum(is.na(x)))

warnd_pa <- invariable[n_miss_pa != 3, ]

## Remove rows with complete missingness for all NAs
# Identify number of missing values per row
n_miss_na <- apply(invariable[, c(na)], 1, function(x) sum(is.na(x)))

warnd_na <- invariable[n_miss_na != 6, ]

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
length(unique(warnd_pa_50$external_id)) #1107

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
length(unique(warnd_na_50$external_id)) #1107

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

#run dfa function 
dfa_omega_pa <- esm_dfa_omega(data = warnd_pa_50, idlab = 'external_id', timelab = 'time', items = pa)

dfa_omega_na <- esm_dfa_omega(data = warnd_na_50, idlab = 'external_id', timelab = 'time', items = na)

# extract id and omega for each pa and na
pa_omega_invariable <- dfa_omega_pa$dfa_omega[,c('external_id', 'dfa_omega')]
na_omega_invariable <- dfa_omega_na$dfa_omega[,c('external_id', 'dfa_omega')]

#rename dfa columns
colnames(pa_omega_invariable)[2] <- 'omega_pa_invariable'
colnames(na_omega_invariable)[2] <- 'omega_na_invariable'

#combine omega by id for pa and na
omega_pp_invariable <- merge(pa_omega_invariable, na_omega_invariable, by = 'external_id', all = TRUE)

#save as rds
saveRDS(omega_pp_invariable, 'rel_coef/dfa_omega_pp_invariable.rds')

# Plots invariable
# Create histograms to view the distributions of omega for PA, then NA
ggplot(omega_pp_invariable, aes(x = omega_pa_invariable)) + 
  geom_histogram(aes(y = after_stat(density)), fill = 'darkslategray3') +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega[PA]^w),
       y = "Density",
       title = "Invariable Filtered Dataset PA")

ggplot(omega_pp_invariable, aes(x = omega_na_invariable)) + 
  geom_histogram(aes(y = after_stat(density)), fill = 'darkslategray4') +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega["NA"]^w),
       y = "Density",
       title = "Invariable Filtered Dataset NA")

# Create scatterplot of the PA and NA omegas
ggplot(omega_pp_invariable, aes(x = omega_pa_invariable, y = omega_na_invariable)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = 'darkslategray') +
  labs(x = expression(omega["PA"]^w),
       y = expression(omega["NA"]^w),
       title = "Invariable Filtered Dataset PA x NA") + 
  ggpubr::stat_cor()


#----------------------------------------------
# Run DFA for removal of SlowRT profile -----------
#-------------------------------------

## Remove rows with complete missingness for all PAs 
# Identify number of missing values per row
n_miss_pa <- apply(slowRT[, c(pa)], 1, function(x) sum(is.na(x)))

warnd_pa <- slowRT[n_miss_pa != 3, ]

## Remove rows with complete missingness for all NAs
# Identify number of missing values per row
n_miss_na <- apply(slowRT[, c(na)], 1, function(x) sum(is.na(x)))

warnd_na <- slowRT[n_miss_na != 6, ]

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
length(unique(warnd_pa_50$external_id)) #1107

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
length(unique(warnd_na_50$external_id)) #1107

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

#run dfa function 
dfa_omega_pa <- esm_dfa_omega(data = warnd_pa_50, idlab = 'external_id', timelab = 'time', items = pa)

dfa_omega_na <- esm_dfa_omega(data = warnd_na_50, idlab = 'external_id', timelab = 'time', items = na)

# extract id and omega for each pa and na
pa_omega_slowRT <- dfa_omega_pa$dfa_omega[,c('external_id', 'dfa_omega')]
na_omega_slowRT <- dfa_omega_na$dfa_omega[,c('external_id', 'dfa_omega')]

#rename dfa columns
colnames(pa_omega_slowRT)[2] <- 'omega_pa_slowRT'
colnames(na_omega_slowRT)[2] <- 'omega_na_slowRT'

#combine omega by id for pa and na
omega_pp_slowRT <- merge(pa_omega_slowRT, na_omega_slowRT, by = 'external_id', all = TRUE)

#save as rds
saveRDS(omega_pp_slowRT, 'rel_coef/dfa_omega_pp_slowRT.rds')

# Plots slowRT
# Create histograms to view the distributions of omega for PA, then NA
ggplot(omega_pp_slowRT, aes(x = omega_pa_slowRT)) + 
  geom_histogram(aes(y = after_stat(density)), fill = 'lemonchiffon3') +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega[PA]^w),
       y = "Density",
       title = "Slow RT Filtered Dataset PA")

ggplot(omega_pp_slowRT, aes(x = omega_na_slowRT)) + 
  geom_histogram(aes(y = after_stat(density)), fill = 'cornsilk4') +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega["NA"]^w),
       y = "Density",
       title = "Slow RT Filtered Dataset NA")

# Create scatterplot of the PA and NA omegas
ggplot(omega_pp_slowRT, aes(x = omega_pa_slowRT, y = omega_na_slowRT)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = 'lemonchiffon4') +
  labs(x = expression(omega["PA"]^w),
       y = expression(omega["NA"]^w),
       title = "Slow RT Filtered Dataset PA x NA") + 
  ggpubr::stat_cor()


# See nonconvergence numbers
summary(omega_pp_inconsistent)
sum(complete.cases(omega_pp_inconsistent == TRUE)) #954 complete PA and NA estimates

summary(omega_pp_invariable)
sum(complete.cases(omega_pp_invariable == TRUE)) #1093 complete PA and NA estimates

summary(omega_pp_slowRT)
sum(complete.cases(omega_pp_slowRT == TRUE)) #1095 complete PA and NA estimates



#-------------------------------------------------
#Merge each of the 3 datasets, also with the main one
#------------------------------------------------

# Load complete data
complete <- readRDS('complete.RDS')

# Merge them one by one
complete_inc <- merge(complete, omega_pp_inconsistent,
                      by = 'external_id')
complete_inc_inv <- merge(complete_inc, omega_pp_invariable,
                          by = 'external_id')
complete_all <- merge(complete_inc_inv, omega_pp_slowRT,
                      by = 'external_id')

# Save RDS
saveRDS(complete_all, 'complete_all.RDS')

# Correlate them 

# Inconsistent profile
ggplot(complete_all, aes(x = omega_pa, y = omega_pa_inconsistent)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = 'darkolivegreen4') +
  labs(x = expression(omega["PA"]),
       y = expression(omega["PA"][" inconsistent"]),
       title = "Inconsistent Filtered Profile x Omega PA") + 
  ggpubr::stat_cor()

ggplot(complete_all, aes(x = omega_na, y = omega_na_inconsistent)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = 'darkseagreen') +
  labs(x = expression(omega["NA"]),
       y = expression(omega["NA"][" inconsistent"]),
       title = "Inconsistent Filtered Profile x Omega NA") + 
  ggpubr::stat_cor()

# Invariable profile
ggplot(complete_all, aes(x = omega_pa, y = omega_pa_invariable)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = 'darkslategray3') +
  labs(x = expression(omega["PA"]),
       y = expression(omega["PA"][" invariable"]),
       title = "Invariable Filtered Profile x Omega PA") + 
  ggpubr::stat_cor()

ggplot(complete_all, aes(x = omega_na, y = omega_na_invariable)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = 'darkslategray4') +
  labs(x = expression(omega["NA"]),
       y = expression(omega["NA"][" invariable"]),
       title = "Invariable Filtered Profile x Omega NA") + 
  ggpubr::stat_cor()

# SlowRT profile
ggplot(complete_all, aes(x = omega_pa, y = omega_pa_slowRT)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = 'lemonchiffon3') +
  labs(x = expression(omega["PA"]),
       y = expression(omega["PA"][" slowRT"]),
       title = "Slow RT Filtered Profile x Omega PA") + 
  ggpubr::stat_cor()

ggplot(complete_all, aes(x = omega_na, y = omega_na_slowRT)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = 'cornsilk4') +
  labs(x = expression(omega["NA"]),
       y = expression(omega["NA"][" slowRT"]),
       title = "Slow RT Filtered Profile x Omega PA") + 
  ggpubr::stat_cor()

# Boxplots
# Compute differences between filtered and initial reliabilities
complete_all <- complete_all %>%
  mutate(
    delta_pa_inc = omega_pa_inconsistent - omega_pa,
    delta_pa_inv = omega_pa_invariable - omega_pa,
    delta_pa_rt = omega_pa_slowRT - omega_pa,
    
    delta_na_inc = omega_na_inconsistent - omega_na,
    delta_na_inv = omega_na_invariable - omega_na,
    delta_na_rt = omega_na_slowRT - omega_na)

# Convert to long format
delta_long <- complete_all %>%
  select(external_id, starts_with('delta')) %>%
  pivot_longer(
    cols = -external_id,
    names_to = 'condition',
    values_to = 'delta')

# Group profiles and affect construct 
delta_long <- delta_long %>%
  mutate(
    construct = case_when(
      grepl("pa", condition) ~ "PA",
      grepl("na", condition) ~ "NA"),
    profile = case_when(
      grepl("inc", condition) ~ "Inconsistent",
      grepl("inv", condition)   ~ "Invariable",
      grepl("rt", condition)    ~ "Slow RT"))

# Make boxplot
ggplot(delta_long,
       aes(x = profile,
           y = delta,
           fill = construct)) +
  geom_boxplot(alpha = 0.7,
               position = position_dodge(width = 0.8)) +
  geom_hline(yintercept = 0,
             linetype = "dashed") +
  labs(
    x = "Removed Profile",
    y = expression(Delta*omega^w),
    title = "Differences Between Reliabilities of Initial vs Profile-Specific Filtered Datasets",
    fill = "Construct") +
  scale_fill_manual(values = c("lightblue4","lightgoldenrod1")) +
  theme_minimal(base_size = 14)






