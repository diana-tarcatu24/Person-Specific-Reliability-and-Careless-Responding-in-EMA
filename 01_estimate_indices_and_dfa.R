# This is the first script of the project. It estimates the CR single indices,
# as well as performing DFA for estimating person-specific reliability.
# It also saves these results.

# Install and load all necessary packages------------------ 
# This is for if you need to install esmpack
# if (!"esmpack" %in% rownames(installed.packages())) {
#  remotes::install_github("wviechtb/esmpack")}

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
  "lme4",
  "rrcov")

# Load data and prepare for analysis-------------
# Source functions necessary for estimating CR indices and the DFA
source("00_functions.R")

# Load data stage 2
#!# This line is not working well for me. I had to use sep = ",".
#!D# I have it with ";" for some reason, maybe I saved it with this delimiter long ago.
#!D# I changed my data files to "," as the delimiter, and updated the scripts accordingly.
data <- read.csv("data/WARND_stage2_c1234_trainingset_around_30min_v2025_11_10.csv", sep = ",")

# Filter out values for which counter variable is NA
data <- data |> 
  filter(!is.na(counter))

# Relevant EMA items and their response times
ema_items <-  c("sad_d", "stressed_d", "overwhelm_d", "nervous_d", "ruminate_d", "irritable_d", "cheerful_d", "motivated_d", "relaxed_d")
rt_ema_items <- paste0("rt_", ema_items)

# Remove rows with complete missingness for relevant items
data <- data |>
  filter(!if_all(all_of(ema_items), is.na))

# Convert RT variables to correct format instead of character
#!# You could have used as.POSIXct(data$rt_irritable_d, format = "%Y-%m-%dT%H:%M:%OSZ", tz = "UTC")
#!D# Changed it to as.POSIXct, applying it to all rt variables at once
data <- data %>%
  mutate(
    across(all_of(rt_ema_items), 
    ~ as.POSIXct(.x, format = "%Y-%m-%dT%H:%M:%OSZ", tz = "UTC")))

# Analysis---- Estimate CR indices--------------
# Individually define all indices (call functions for each separately)
#!# This section is extremely slow. Cleaning the data before by removing rows 
#!# with complete missingness on the variables of interest could have made this faster.
#!D# I added above the removal of rows with complete missingness on the items.
#!D# I included only the affect items, because for rt items it is always NA when the specific 
#!D# affect item is also NA.

sd_within_assessment <- calc_within_assessment_sd(data = data, 
                                          items = ema_items)
mahalanobis <- calc_indicator_mahalanobis(data = data, 
                                          items = ema_items)
#!# When I ran this one, I got a lot of messages:
#!# Error in PcaHubert calculation for external_id: s994696303
#!# Is this the expected behavior?
#!D# There was a mistake I made when cleaning up the loaded packages. I accidentally
#!D# removed the rrcov package, which is necessary for calling the robust PCA function.
#!D# When you run it now, it should not have that error so many times, a few times is okay.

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

# Join all the estimated CR indices in one dataframe
df_indices <- sd_within_assessment %>%
  left_join(mahalanobis, by = c("external_id", "counter")) %>%
  left_join(robust_pca, by = c("external_id", "counter")) %>%
  left_join(psychometric_antonym, by = c("external_id", "counter")) %>%
  left_join(mean_response_times, by = c("external_id", "counter")) %>%
  left_join(sd_response_times, by = c("external_id", "counter")) %>%
  left_join(items_at_mode, by = c("external_id", "counter")) %>%
  left_join(longstring, by = c("external_id", "counter"))

# Convert longstring and mode variables to counts instead of proportions
#!# Before you had df_indices$longstring and df_indices$items_at_mode. 
#!# Those were not variables in df_indices, either you intended to directly use 
#!# the objects lonstring and items_at_mode, but that is risky because they
#!# might in on a different order.
df_indices$longstring_count <- round(df_indices$longstring_count * 9)
df_indices$mode_count <- round(df_indices$mode_count * 9)

# Rename the other variables
#!# All of this is unnecessary. All the variables names are already as they are 
#!# in the left. This section cannot even be run.
#!D# That's right. Removed it.

# Save CR indices
#!# I compared the objetc that I created with the one that you have saved.
#!# Columns robustpca_dist and kValues do not match.
#!D# The robust pca function gives a different number of NA columns each time.
#!D# I ran it on the exact same script and data with no changes over 8 times, and each
#!D# time I get a different number of NAs for it. I think it differs every single time it is called
#!D# in terms of the participants with succesful derivation of robust pca values (and thus kvalues). The non-missing values
#!D# are always the exact same numerically across trials though.(checked with all.equal())
#!D# According to rrcov documentation online, the PcaHubert() function has some default
#!D# arguments with "random directions to use for computing the outlyingness", which could
#!D# be the reason for differing output across runs. But all the other indices should be perfectly reproducible.
saveRDS(df_indices,"df_indices_counts.RDS")

# Clean environment
rm(df_indices, items_at_mode, longstring, mahalanobis, mean_response_times,psychometric_antonym,
   robust_pca, sd_response_times, sd_within_assessment)

# Analysis---- Perform DFA and estimate person-specific reliability------------------

# Select the relevant variables for DFA
warnd_ema <- data[, c("external_id", "date", "day_num",
                      "prompt_num", "prompt_time", "sad_d", "stressed_d", 
                      "overwhelm_d", "nervous_d", "ruminate_d", 
                      "irritable_d", "cheerful_d", 
                      "motivated_d", "relaxed_d")]

#!# Order data by ID, day number and prompt number.
warnd_ema <- warnd_ema[order(warnd_ema$external_id, warnd_ema$day_num, warnd_ema$prompt_num),]
#!# tydiverse
# warnd_ema <- warnd_ema %>% arrange(external_id, day_num, prompt_num) 

# Create positive affect (PA) vector, 3 items
pa <- c("relaxed_d", "cheerful_d", "motivated_d")

# Create negative affect vector, 6 items
na <- c("irritable_d", "ruminate_d", "nervous_d", "overwhelm_d", "stressed_d", "sad_d")

## Remove rows with complete missingness for all PAs 
# Identify number of missing values per row
n_miss_pa <- apply(warnd_ema[, c(pa)], 1, function(x) sum(is.na(x)))
warnd_pa <- warnd_ema[n_miss_pa != 3, ]

## Remove rows with complete missingness for all NAs
# Identify number of missing values per row
n_miss_na <- apply(warnd_ema[, c(na)], 1, function(x) sum(is.na(x)))
warnd_na <- warnd_ema[n_miss_na != 6, ]

# Compute compliance per participant
#!# This code was not doing anything because of the quotation marks.
#!# In my original code, there were no quotation marks.
#!D# Removed quotation marks.
compliance_pa <- esmpack::calc.nomiss(external_id, external_id, warnd_pa)
compliance_na <- esmpack::calc.nomiss(external_id, external_id, warnd_na)

# Clean up
rm(n_miss_pa, n_miss_na)

# Identify participants with less than 50 observations PA
warnd_pa_exclude50 <- names(which(compliance_pa < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_pa_50 <- warnd_pa[!(warnd_pa$external_id %in% warnd_pa_exclude50), ]

# View how many participants are left for PA
length(unique(warnd_pa_50$external_id)) #1033

# Create time variable that gives the ordering of the measurements, consecutively for PA
warnd_pa_50$time <- (warnd_pa_50$day_num - 1) * 5 + warnd_pa_50$prompt_num

# Create time variable that gives the ordering of the measurements, consecutively for PA
#!# This time variable is not entirely accurate because it is simply consecutive numbers.
#!# As there are missing values, the best way to define this time was:
#!# (day_num - 1) * 4 + prompt_num
#!# Where 4 is the maximum number of prompts per day
#!# It is unlikely that the results will change significantly.
#!# Here is the solution with base R
warnd_pa_50$time <- (warnd_pa_50$day_num - 1) * 5 + warnd_pa_50$prompt_num

#!# Here is the solution with tydiverse #!# I did not get any errors with this.
# warnd_pa_50_A <- warnd_pa_50 %>%
#   mutate(time = (day_num - 1) * 5 + prompt_num)
#!D# I used the base R solution.

# Identify participants with less than 50 observations NA
warnd_na_exclude50 <- names(which(compliance_na < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_na_50 <- warnd_na[!(warnd_na$external_id %in% warnd_na_exclude50), ]

# View how many participants are left NA
length(unique(warnd_na_50$external_id)) #1032

# Create time variable that gives the ordering of the measurements, consecutively for NA
warnd_na_50$time <- (warnd_na_50$day_num - 1) * 5 + warnd_na_50$prompt_num

# Clean up
rm(warnd_pa_exclude50, warnd_na_exclude50, warnd_pa, warnd_na)

# Make sure both are data frame class
warnd_pa_50 <- as.data.frame(warnd_pa_50)
warnd_na_50 <- as.data.frame(warnd_na_50)

# Run DFA function for PA, respectively NA items 
dfa_omega_pa <- esm_dfa_omega(data = warnd_pa_50, idlab = "external_id", timelab = "time", items = pa)
dfa_omega_na <- esm_dfa_omega(data = warnd_na_50, idlab = "external_id", timelab = "time", items = na)

# Save raw DFA results with all parameters
saveRDS(dfa_omega_pa, "rel_coef/dfa_omega_pa_parameters.rds")
saveRDS(dfa_omega_na, "rel_coef/dfa_omega_na_parameters.rds")

# Extract only ID and omega value for each PA and NA
pa_omega <- dfa_omega_pa$dfa_omega[,c("external_id", "dfa_omega")]
na_omega <- dfa_omega_na$dfa_omega[,c("external_id", "dfa_omega")]

# Rename omega columns
colnames(pa_omega)[2] <- "omega_pa"
colnames(na_omega)[2] <- "omega_na"

# Combine omega columns by ID for PA and NA
omega_pp <- merge(pa_omega, na_omega, by = "external_id", all = TRUE)

# Save omega results for each participant
#!# Again, I compared the omega_pp that I computed on my own and the one you 
#!# saved as rds. It is not completely equal. Somehow, I obtain more NAs than 
#!# you did.
#!D# Now it should be the correct file. Checked!
saveRDS(omega_pp, "rel_coef/dfa_omega_pp.rds")

# Descriptive statistics of the DFA results-------
summary(omega_pp)
# See number of participants with both PA and NA omega values
sum(complete.cases(omega_pp == TRUE)) # 985

# Set theme for plots
theme_set(theme_bw() +
            theme(panel.border     = element_blank(), 
                  panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(), 
                  axis.line        = element_line(colour = "black")))

# Histogram of the PA omegas
ggplot(omega_pp, aes(x = omega_pa)) + 
  geom_histogram(aes(y = after_stat(density)), fill = "khaki4") +
  geom_density(linewidth = 2, color = "khaki") + 
  labs(x = expression(omega[PA]^w),
       y = "Density")

# Histogram of the NA omegas
ggplot(omega_pp, aes(x = omega_na)) + 
  geom_histogram(aes(y = after_stat(density)), fill = "lightcyan4") +
  geom_density(linewidth = 2, color = "lightblue") + 
  labs(x = expression(omega["NA"]^w),
       y = "Density")

# Scatterplot of the PA x NA omegas
ggplot(omega_pp, aes(x = omega_pa, y = omega_na)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = "palegreen4") +
  labs(x = expression(omega["PA"]^w),
       y = expression(omega["NA"]^w)) + 
  scale_x_continuous(limits = c(0,1)) +
  ggpubr::stat_cor()

# Next, go to script CRindices_associations to aggregate the CR indices and correlate with reliability----
