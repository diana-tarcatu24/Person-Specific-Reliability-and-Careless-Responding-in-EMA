# This file performs the sensitivity analysis.
# Specifically, level-1 profiles are removed one by one and reliability is re-estimated for each.
# Initial and profile-filtered reliabilities are compared and correlated.

#Load packages------
if (!require(pacman)) {install.packages("pacman")}
pacman::p_load(
  "ggplot2",
  "future",
  "furrr",
  "dplyr",
  "tidyr",
  "tibble",
  "purrr",
  "esmpack",
  "remotes",
  "lavaan",
  "psych",
  "dynr",
  "lme4")

# Prepare data for analysis-----------
# source functions necessary for DFA
source("00_functions.R")

# Load LatentGOLD output data for assigned level-1 profile of each measurement occasion
ml_lpa <- read.table("lpa/Model4.txt", header = TRUE, sep = "", dec = ".")
# Load data that also has counter variable; the LatentGOLD output reordered the measurement occasions
# Therefore we have to merge and reorder the observations using the input file
ml_lpa_c <- read.table("lpa/indices_unstandardized.dat", header = TRUE, sep = "", dec = ".")

# Check duplicate rows within each dataset
ml_lpa %>%
  count(across(all_of(c("external_id", "assessment_sd", "mahalanobis_dist",
                        "robustpca_dist", "anto_violations", "average_response_time",
                        "longstring_count", "mode_count"))))%>%
  filter (n>1)

ml_lpa_c %>%
  count(across(all_of(c("external_id", "assessment_sd", "mahalanobis_dist",
                        "robustpca_dist", "anto_violations", "average_response_time",
                        "longstring_count", "mode_count"))))%>%
  filter (n>1)
# No duplicate row for any of them

# Merge them by indices and id because no one occasion has the exact id and exact same indices
#!# Risky merge but it is correct. I checked by visually comparing the following:
#!# ml_lpa[ml_lpa$external_id == ml_lpa$external_id[1] & ml_lpa$assessment_sd == ml_lpa$assessment_sd[5], ]
#!# ml_lpa_c[ml_lpa_c$external_id == ml_lpa$external_id[1] & ml_lpa_c$assessment_sd == ml_lpa$assessment_sd[5], ]
full <- left_join(ml_lpa, ml_lpa_c,
                  by = c("external_id","assessment_sd","mahalanobis_dist",
                         "robustpca_dist","anto_violations","average_response_time",
                         "longstring_count","mode_count"))
# Also manually check afterwards if they align well, at least for a few participants!!!
#!D# Checked for 10 participants at random, multiple rows (with the correct indices_unstandardized file now), it all aligned!
#!D# Also added the code above to check whether there are any duplicate rows before doing the merge.
#!D# I think checking this is indeed necessary for the script itself with a merge like this.

# Load original dataset for affect items and day/beep numbers
#!# For me it works with sep = ","
#!D# Changed!
original <- read.csv("data/WARND_stage2_c1234_trainingset_around_30min_v2025_11_10.csv", sep = ",")

original <- original |> 
  filter(!is.na(counter))

# Join datasets
data <- inner_join(original, full,
                  by = c("external_id","counter"))

#!D# To maintain the order of the counter variable; otherwise DFA gives error with the new
#!D# time variable (e.g., Time steps are not all increasing. Found zero or negative time differences)
# Order the observations by counter per participant
data <- data %>%
  arrange(external_id, counter)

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

# Remove observations classified as profile 3 and 4 (coded as 3 and 4, invariable and slowRT)
invariable_slowRT <- warnd_ema %>%
  filter(!Modal.1 %in% c(3,4))

# Run DFA for removal of inconsistent profile -----------
# Create PA vector, 3 items
pa <- c("relaxed_d", "cheerful_d", "motivated_d")

# Create NA vector, 6 items
na <- c("irritable_d", "ruminate_d", "nervous_d", "overwhelm_d", "stressed_d", "sad_d")

## Remove rows with complete missingness for all PAs 
# Identify number of missing values per row
n_miss_pa <- apply(inconsistent[, c(pa)], 1, function(x) sum(is.na(x)))

warnd_pa <- inconsistent[n_miss_pa != 3, ]

## Remove rows with complete missingness for all NAs
# Identify number of missing values per row
n_miss_na <- apply(inconsistent[, c(na)], 1, function(x) sum(is.na(x)))

warnd_na <- inconsistent[n_miss_na != 6, ]

# compute compliance per participant
compliance_pa <- esmpack::calc.nomiss(external_id, external_id, warnd_pa)
compliance_na <- esmpack::calc.nomiss(external_id, external_id, warnd_na)

rm(n_miss_pa, n_miss_na)

# Identify participants with less than 50 observations PA
warnd_pa_exclude50 <- names(which(compliance_pa < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_pa_50 <- warnd_pa[!(warnd_pa$external_id %in% warnd_pa_exclude50), ]

# View how many participants are left PA
length(unique(warnd_pa_50$external_id)) #333

# Create time variable that gives the ordering of the measurements, consecutively for PA
warnd_pa_50$time <- (warnd_pa_50$day_num - 1) * 5 + warnd_pa_50$prompt_num

# Identify participants with less than 50 observations NA
warnd_na_exclude50 <- names(which(compliance_na < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_na_50 <- warnd_na[!(warnd_na$external_id %in% warnd_na_exclude50), ]

# View how many participants are left NA
length(unique(warnd_na_50$external_id)) #333

# Create time variable that gives the ordering of the measurements, consecutively for NA
warnd_na_50$time <- (warnd_na_50$day_num - 1) * 5 + warnd_na_50$prompt_num

rm(warnd_pa_exclude50, warnd_na_exclude50, warnd_pa, warnd_na)

# make sure both are data frame class
warnd_pa_50 <- as.data.frame(warnd_pa_50)
warnd_na_50 <- as.data.frame(warnd_na_50)

#!D# This NA participant gave the error, "sample covariance matrix is not positive-definite". Only one in all analyses.
# Remove problematic participant NA
bad_id_na <- "s367472143"
warnd_na_50 <- warnd_na_50[!(warnd_na_50$external_id %in% bad_id_na),]

#run dfa function 
#!# Did not run this due to how long it takes.
dfa_omega_pa <- esm_dfa_omega(data = warnd_pa_50, idlab = "external_id", timelab = "time", items = pa)

dfa_omega_na <- esm_dfa_omega(data = warnd_na_50, idlab = "external_id", timelab = "time", items = na)

# Save results
saveRDS(dfa_omega_pa, "rel_coef/dfa_omega_pa_inconsistent_parameters.rds")
saveRDS(dfa_omega_na, "rel_coef/dfa_omega_na_inconsistent_parameters.rds")

# extract id and omega for each pa and na
pa_omega_inconsistent <- dfa_omega_pa$dfa_omega[,c("external_id", "dfa_omega")]
na_omega_inconsistent <- dfa_omega_na$dfa_omega[,c("external_id", "dfa_omega")]

#rename dfa columns
colnames(pa_omega_inconsistent)[2] <- "omega_pa_inconsistent"
colnames(na_omega_inconsistent)[2] <- "omega_na_inconsistent"

#combine omega by id for pa and na
omega_pp_inconsistent <- merge(pa_omega_inconsistent, na_omega_inconsistent, by = "external_id", all = TRUE)

#save as rds
#!# I loaded the previous RDS (lines 155-156) and ran the code from lines 159 
#!# to 167. Then loaded the dfa_omega_pp_inconsistent.rds and compared with the
#!# omega_pp_inconsistent object. It matches.
#!# I did not continue reviewing this script as it takes very long to run. But 
#!# I suspect it is ok and my comments on the file 01_estimate_indices_and_dfa.R
#!# regarding the time variable would also apply for these sensitivity analyses.
saveRDS(omega_pp_inconsistent, "rel_coef/dfa_omega_pp_inconsistent.rds")

# Plots inconsistent-filtered dataset
# Create histograms to view the distributions of omega for PA, then NA
ggplot(omega_pp_inconsistent, aes(x = omega_pa_inconsistent)) + 
  geom_histogram(aes(y = after_stat(density)), fill = "darkolivegreen4") +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega[PA]^w),
       y = "Density",
       title = "Inconsistent Filtered Dataset PA")

ggplot(omega_pp_inconsistent, aes(x = omega_na_inconsistent)) + 
  geom_histogram(aes(y = after_stat(density)), fill = "darkseagreen") +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega["NA"]^w),
       y = "Density",
       title = "Inconsistent Filtered Dataset NA")

# Create scatterplot of the PA and NA omegas
ggplot(omega_pp_inconsistent, aes(x = omega_pa_inconsistent, y = omega_na_inconsistent)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "darkseagreen4") +
  labs(x = expression(omega["PA"]^w),
       y = expression(omega["NA"]^w),
       title = "Inconsistent Filtered Dataset PA x NA") + 
  ggpubr::stat_cor()

# Run DFA for removal of invariable profile -----------

## Remove rows with complete missingness for all PAs 
# Identify number of missing values per row
n_miss_pa <- apply(invariable[, c(pa)], 1, function(x) sum(is.na(x)))

warnd_pa <- invariable[n_miss_pa != 3, ]

## Remove rows with complete missingness for all NAs
# Identify number of missing values per row
n_miss_na <- apply(invariable[, c(na)], 1, function(x) sum(is.na(x)))

warnd_na <- invariable[n_miss_na != 6, ]

# compute compliance per participant
compliance_pa <- esmpack::calc.nomiss(external_id, external_id, warnd_pa)
compliance_na <- esmpack::calc.nomiss(external_id, external_id, warnd_na)

rm(n_miss_pa, n_miss_na)

# Identify participants with less than 50 observations PA
warnd_pa_exclude50 <- names(which(compliance_pa < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_pa_50 <- warnd_pa[!(warnd_pa$external_id %in% warnd_pa_exclude50), ]

# View how many participants are left PA
length(unique(warnd_pa_50$external_id)) #339

# Create time variable that gives the ordering of the measurements, consecutively for PA
warnd_pa_50$time <- (warnd_pa_50$day_num - 1) * 5 + warnd_pa_50$prompt_num

# Identify participants with less than 50 observations NA
warnd_na_exclude50 <- names(which(compliance_na < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_na_50 <- warnd_na[!(warnd_na$external_id %in% warnd_na_exclude50), ]

# View how many participants are left NA
length(unique(warnd_na_50$external_id)) #339

# Create time variable that gives the ordering of the measurements, consecutively for NA
warnd_na_50$time <- (warnd_na_50$day_num - 1) * 5 + warnd_na_50$prompt_num

rm(warnd_pa_exclude50, warnd_na_exclude50, warnd_pa, warnd_na)

# make sure both are data frame class
warnd_pa_50 <- as.data.frame(warnd_pa_50)
warnd_na_50 <- as.data.frame(warnd_na_50)

#run dfa function 
dfa_omega_pa <- esm_dfa_omega(data = warnd_pa_50, idlab = "external_id", timelab = "time", items = pa)

dfa_omega_na <- esm_dfa_omega(data = warnd_na_50, idlab = "external_id", timelab = "time", items = na)

# Save results
saveRDS(dfa_omega_pa, "rel_coef/dfa_omega_pa_invariable_parameters.rds")
saveRDS(dfa_omega_na, "rel_coef/dfa_omega_na_invariable_parameters.rds")

# extract id and omega for each pa and na
pa_omega_invariable <- dfa_omega_pa$dfa_omega[,c("external_id", "dfa_omega")]
na_omega_invariable <- dfa_omega_na$dfa_omega[,c("external_id", "dfa_omega")]

#rename dfa columns
colnames(pa_omega_invariable)[2] <- "omega_pa_invariable"
colnames(na_omega_invariable)[2] <- "omega_na_invariable"

#combine omega by id for pa and na
omega_pp_invariable <- merge(pa_omega_invariable, na_omega_invariable, by = "external_id", all = TRUE)

#save as rds
saveRDS(omega_pp_invariable, "rel_coef/dfa_omega_pp_invariable.rds")

# Plots invariable-filtered dataset
# Create histograms to view the distributions of omega for PA, then NA
ggplot(omega_pp_invariable, aes(x = omega_pa_invariable)) + 
  geom_histogram(aes(y = after_stat(density)), fill = "darkslategray3") +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega[PA]^w),
       y = "Density",
       title = "Invariable Filtered Dataset PA")

ggplot(omega_pp_invariable, aes(x = omega_na_invariable)) + 
  geom_histogram(aes(y = after_stat(density)), fill = "darkslategray4") +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega["NA"]^w),
       y = "Density",
       title = "Invariable Filtered Dataset NA")

# Create scatterplot of the PA and NA omegas
ggplot(omega_pp_invariable, aes(x = omega_pa_invariable, y = omega_na_invariable)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "darkslategray") +
  labs(x = expression(omega["PA"]^w),
       y = expression(omega["NA"]^w),
       title = "Invariable Filtered Dataset PA x NA") + 
  ggpubr::stat_cor()

# Run DFA for removal of SlowRT profile -----------

## Remove rows with complete missingness for all PAs 
# Identify number of missing values per row
n_miss_pa <- apply(slowRT[, c(pa)], 1, function(x) sum(is.na(x)))

warnd_pa <- slowRT[n_miss_pa != 3, ]

## Remove rows with complete missingness for all NAs
# Identify number of missing values per row
n_miss_na <- apply(slowRT[, c(na)], 1, function(x) sum(is.na(x)))

warnd_na <- slowRT[n_miss_na != 6, ]

# compute compliance per participant
compliance_pa <- esmpack::calc.nomiss(external_id, external_id, warnd_pa)
compliance_na <- esmpack::calc.nomiss(external_id, external_id, warnd_na)

rm(n_miss_pa, n_miss_na)

# Identify participants with less than 50 observations PA
warnd_pa_exclude50 <- names(which(compliance_pa < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_pa_50 <- warnd_pa[!(warnd_pa$external_id %in% warnd_pa_exclude50), ]

# View how many participants are left PA
length(unique(warnd_pa_50$external_id)) #365

# Create time variable that gives the ordering of the measurements, consecutively for PA
warnd_pa_50$time <- (warnd_pa_50$day_num - 1) * 5 + warnd_pa_50$prompt_num

# Identify participants with less than 50 observations NA
warnd_na_exclude50 <- names(which(compliance_na < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_na_50 <- warnd_na[!(warnd_na$external_id %in% warnd_na_exclude50), ]

# View how many participants are left NA
length(unique(warnd_na_50$external_id)) #365

# Create time variable that gives the ordering of the measurements, consecutively for NA
warnd_na_50$time <- (warnd_na_50$day_num - 1) * 5 + warnd_na_50$prompt_num

rm(warnd_pa_exclude50, warnd_na_exclude50, warnd_pa, warnd_na)

# make sure both are data frame class
warnd_pa_50 <- as.data.frame(warnd_pa_50)
warnd_na_50 <- as.data.frame(warnd_na_50)

#run dfa function 
dfa_omega_pa <- esm_dfa_omega(data = warnd_pa_50, idlab = "external_id", timelab = "time", items = pa)

dfa_omega_na <- esm_dfa_omega(data = warnd_na_50, idlab = "external_id", timelab = "time", items = na)

# Save results
saveRDS(dfa_omega_pa, "rel_coef/dfa_omega_pa_slowRT_parameters.rds")
saveRDS(dfa_omega_na, "rel_coef/dfa_omega_na_slowRT_parameters.rds")

# extract id and omega for each pa and na
pa_omega_slowRT <- dfa_omega_pa$dfa_omega[,c("external_id", "dfa_omega")]
na_omega_slowRT <- dfa_omega_na$dfa_omega[,c("external_id", "dfa_omega")]

#rename dfa columns
colnames(pa_omega_slowRT)[2] <- "omega_pa_slowRT"
colnames(na_omega_slowRT)[2] <- "omega_na_slowRT"

#combine omega by id for pa and na
omega_pp_slowRT <- merge(pa_omega_slowRT, na_omega_slowRT, by = "external_id", all = TRUE)

#save as rds
saveRDS(omega_pp_slowRT, "rel_coef/dfa_omega_pp_slowRT.rds")

# Plots slowRT-filtered dataset
# Create histograms to view the distributions of omega for PA, then NA
ggplot(omega_pp_slowRT, aes(x = omega_pa_slowRT)) + 
  geom_histogram(aes(y = after_stat(density)), fill = "lemonchiffon3") +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega[PA]^w),
       y = "Density",
       title = "Slow RT Filtered Dataset PA")

ggplot(omega_pp_slowRT, aes(x = omega_na_slowRT)) + 
  geom_histogram(aes(y = after_stat(density)), fill = "cornsilk4") +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega["NA"]^w),
       y = "Density",
       title = "Slow RT Filtered Dataset NA")

# Create scatterplot of the PA and NA omegas
ggplot(omega_pp_slowRT, aes(x = omega_pa_slowRT, y = omega_na_slowRT)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "lemonchiffon4") +
  labs(x = expression(omega["PA"]^w),
       y = expression(omega["NA"]^w),
       title = "Slow RT Filtered Dataset PA x NA") + 
  ggpubr::stat_cor()

# Run DFA for removal of invariable and slow RT profile together -----------

# Remove rows with complete missingness for all PAs 
# Identify number of missing values per row
n_miss_pa <- apply(invariable_slowRT[, c(pa)], 1, function(x) sum(is.na(x)))

warnd_pa <- invariable_slowRT[n_miss_pa != 3, ]

## Remove rows with complete missingness for all NAs
# Identify number of missing values per row
n_miss_na <- apply(invariable_slowRT[, c(na)], 1, function(x) sum(is.na(x)))

warnd_na <- invariable_slowRT[n_miss_na != 6, ]

# compute compliance per participant
compliance_pa <- esmpack::calc.nomiss(external_id, external_id, warnd_pa)
compliance_na <- esmpack::calc.nomiss(external_id, external_id, warnd_na)

rm(n_miss_pa, n_miss_na)

# Identify participants with less than 50 observations PA
warnd_pa_exclude50 <- names(which(compliance_pa < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_pa_50 <- warnd_pa[!(warnd_pa$external_id %in% warnd_pa_exclude50), ]

# View how many participants are left PA
length(unique(warnd_pa_50$external_id)) #302

# Create time variable that gives the ordering of the measurements, consecutively for PA
warnd_pa_50$time <- (warnd_pa_50$day_num - 1) * 5 + warnd_pa_50$prompt_num

# Identify participants with less than 50 observations NA
warnd_na_exclude50 <- names(which(compliance_na < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_na_50 <- warnd_na[!(warnd_na$external_id %in% warnd_na_exclude50), ]

# View how many participants are left NA
length(unique(warnd_na_50$external_id)) #302

# Create time variable that gives the ordering of the measurements, consecutively for NA
warnd_na_50$time <- (warnd_na_50$day_num - 1) * 5 + warnd_na_50$prompt_num

rm(warnd_pa_exclude50, warnd_na_exclude50, warnd_pa, warnd_na)

# make sure both are data frame class
warnd_pa_50 <- as.data.frame(warnd_pa_50)
warnd_na_50 <- as.data.frame(warnd_na_50)

#run dfa function 
dfa_omega_pa <- esm_dfa_omega(data = warnd_pa_50, idlab = "external_id", timelab = "time", items = pa)

dfa_omega_na <- esm_dfa_omega(data = warnd_na_50, idlab = "external_id", timelab = "time", items = na)

# Save results
saveRDS(dfa_omega_pa, "rel_coef/dfa_omega_pa_invariable_slowRT_parameters.rds")
saveRDS(dfa_omega_na, "rel_coef/dfa_omega_na_invariable_slowRT_parameters.rds")

# extract id and omega for each pa and na
pa_omega_invariable_slowRT <- dfa_omega_pa$dfa_omega[,c("external_id", "dfa_omega")]
na_omega_invariable_slowRT <- dfa_omega_na$dfa_omega[,c("external_id", "dfa_omega")]

#rename dfa columns
colnames(pa_omega_invariable_slowRT)[2] <- "omega_pa_invariable_slowRT"
colnames(na_omega_invariable_slowRT)[2] <- "omega_na_invariable_slowRT"

#combine omega by id for pa and na
omega_pp_invariable_slowRT <- merge(pa_omega_invariable_slowRT, na_omega_invariable_slowRT, by = "external_id", all = TRUE)

#save as rds
saveRDS(omega_pp_invariable_slowRT, "rel_coef/dfa_omega_pp_invariable_slowRT.rds")

# Plots invariable and slow RT filtered dataset
# Create histograms to view the distributions of omega for PA, then NA
ggplot(omega_pp_invariable_slowRT, aes(x = omega_pa_invariable_slowRT)) + 
  geom_histogram(aes(y = after_stat(density)), fill = "thistle") +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega[PA]^w),
       y = "Density",
       title = "Invariable and Slow RT Filtered Dataset PA")

ggplot(omega_pp_invariable, aes(x = omega_na_invariable)) + 
  geom_histogram(aes(y = after_stat(density)), fill = "lavenderblush4") +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega["NA"]^w),
       y = "Density",
       title = "Invariable and Slow RT Filtered Dataset NA")

# Create scatterplot of the PA and NA omegas
ggplot(omega_pp_invariable_slowRT, aes(x = omega_pa_invariable_slowRT, y = omega_na_invariable_slowRT)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "thistle4") +
  labs(x = expression(omega["PA"]^w),
       y = expression(omega["NA"]^w),
       title = "Invariable and Slow RT Filtered Dataset PA x NA") + 
  ggpubr::stat_cor()

# See non-convergence numbers for each filtered dataset-----------
summary(omega_pp_inconsistent)
sum(complete.cases(omega_pp_inconsistent == TRUE)) #271 complete PA and NA estimates

summary(omega_pp_invariable)
sum(complete.cases(omega_pp_invariable == TRUE)) #326 complete PA and NA estimates

summary(omega_pp_slowRT)
sum(complete.cases(omega_pp_slowRT == TRUE)) #349 complete PA and NA estimates

options(scipen = 999) # avoid scientific notation for summary
summary(omega_pp_invariable_slowRT) 
sum(complete.cases(omega_pp_invariable_slowRT == TRUE)) #298 complete PA and NA estimates
options(scipen = 0) # back to default

# Merge each of the 4 datasets, also with the main one-------

# Load complete data
complete <- readRDS("complete.RDS")

# Merge them one by one
#!D# Keep all participants, even those not present in some datasets
complete_inc <- merge(complete, omega_pp_inconsistent,
                      by = "external_id", all = TRUE)
complete_inc_inv <- merge(complete_inc, omega_pp_invariable,
                          by = "external_id", all = TRUE)
complete_inc_inv_slowRT <- merge(complete_inc_inv, omega_pp_slowRT,
                      by = "external_id", all = TRUE)
complete_all <- merge(complete_inc_inv_slowRT, omega_pp_invariable_slowRT,
                                 by = "external_id", all = TRUE)

# Save RDS
saveRDS(complete_all, "complete_all.RDS")

# Perform correlational analyses between the initial and re-estimated reliabilities-------------

# Inconsistent profile
ggplot(complete_all, aes(x = omega_pa, y = omega_pa_inconsistent)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "darkolivegreen4") +
  labs(x = expression(omega["PA"]),
       y = expression(omega["PA"][" inconsistent"]),
       title = "Inconsistent Filtered Profile x Omega PA") + 
  ggpubr::stat_cor()

ggplot(complete_all, aes(x = omega_na, y = omega_na_inconsistent)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "darkseagreen") +
  labs(x = expression(omega["NA"]),
       y = expression(omega["NA"][" inconsistent"]),
       title = "Inconsistent Filtered Profile x Omega NA") + 
  ggpubr::stat_cor()

# Invariable profile
ggplot(complete_all, aes(x = omega_pa, y = omega_pa_invariable)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "darkslategray3") +
  labs(x = expression(omega["PA"]),
       y = expression(omega["PA"][" invariable"]),
       title = "Invariable Filtered Profile x Omega PA") + 
  ggpubr::stat_cor()

ggplot(complete_all, aes(x = omega_na, y = omega_na_invariable)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "darkslategray4") +
  labs(x = expression(omega["NA"]),
       y = expression(omega["NA"][" invariable"]),
       title = "Invariable Filtered Profile x Omega NA") + 
  ggpubr::stat_cor()

# SlowRT profile
ggplot(complete_all, aes(x = omega_pa, y = omega_pa_slowRT)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "lemonchiffon3") +
  labs(x = expression(omega["PA"]),
       y = expression(omega["PA"][" slowRT"]),
       title = "Slow RT Filtered Profile x Omega PA") + 
  ggpubr::stat_cor()

ggplot(complete_all, aes(x = omega_na, y = omega_na_slowRT)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "cornsilk4") +
  labs(x = expression(omega["NA"]),
       y = expression(omega["NA"][" slowRT"]),
       title = "Slow RT Filtered Profile x Omega NA") + 
  ggpubr::stat_cor()

# Invariable and slow RT profile
ggplot(complete_all, aes(x = omega_pa, y = omega_pa_invariable_slowRT)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "thistle") +
  labs(x = expression(omega["PA"]),
       y = expression(omega["PA"][" invariable x slow rt"]),
       title = "Invariable and Slow RT Filtered Profile x Omega PA") + 
  ggpubr::stat_cor()

ggplot(complete_all, aes(x = omega_na, y = omega_na_invariable_slowRT)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "lavenderblush4") +
  labs(x = expression(omega["NA"]),
       y = expression(omega["NA"]["invariable x slow RT"]),
       title = "Invariable and Slow RT Filtered Profile x Omega NA") + 
  ggpubr::stat_cor()

# See boxplots of the differences in reliability after removal of profiles--------
# Compute differences between filtered and initial reliabilities
complete_all <- complete_all %>%
  mutate(
    delta_pa_inc = omega_pa_inconsistent - omega_pa,
    delta_pa_inv = omega_pa_invariable - omega_pa,
    delta_pa_rt = omega_pa_slowRT - omega_pa,
    delta_pa_inv_rt = omega_pa_invariable_slowRT - omega_pa,
    
    delta_na_inc = omega_na_inconsistent - omega_na,
    delta_na_inv = omega_na_invariable - omega_na,
    delta_na_rt = omega_na_slowRT - omega_na,
    delta_na_inv_rt = omega_na_invariable_slowRT - omega_na)

# Convert to long format
delta_long <- complete_all %>%
  select(external_id, starts_with("delta")) %>%
  pivot_longer(
    cols = -external_id,
    names_to = "condition",
    values_to = "delta")

# Group profiles and affect construct 
delta_long <- delta_long %>%
  mutate(
    construct = case_when(
      grepl("pa", condition) ~ "PA",
      grepl("na", condition) ~ "NA"),
    profile = case_when(
      grepl("inv_rt", condition)    ~ "Invariable and Slow RT",
      grepl("inc", condition) ~ "Inconsistent",
      grepl("inv", condition)   ~ "Invariable",
      grepl("rt", condition)    ~ "Slow RT"))

# Order first PA, then NA for consistency
delta_long$construct <- factor(
  delta_long$construct,
  levels = c("PA", "NA"))

# Order profile-filtered datasets for consistency
delta_long$profile <- factor(
  delta_long$profile,
  levels = c("Inconsistent", "Invariable", "Slow RT", "Invariable and Slow RT"))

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
  scale_fill_manual(values = c("lightgoldenrod1","lightblue4")) +
  theme_minimal(base_size = 14)

# Next you can go to demographics_compliance script for basic sample descriptives.