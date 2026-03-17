
# In this file, we can start doing the analysis.

# First preparing the data
# Install and load remotes and esmpack packages 

if (!"remotes" %in% rownames(installed.packages())) {
  install.packages("remotes")}

library(remotes)

if (!"esmpack" %in% rownames(installed.packages())) {
  remotes::install_github("wviechtb/esmpack")}

library(esmpack)

# Load other needed packages
library(dplyr)

# Load data stage 2
warnd <- read.csv('data/WARND_stage2_c1234_trainingset_around_30min_v2025_11_10.csv', sep = ';')

# Remove sumscores variables.
warnd <- warnd[, -grep("sum", names(warnd))]

# From careless responding code: remove all rows where counter is NA (non-ema ones)
warnd <- warnd |> 
  filter(!is.na(counter))

# Check number of unique ids
esmpack::nsub(external_id, warnd)    #!# 1184

# Replace all "" to NA
warnd[warnd == ""] <- NA

# Check whether participants used more than one language to fill in the surveys.

n_lang_id <- tapply(warnd$surv_lang, warnd$external_id, function(x) length(unique(na.omit(x))))

lang_id <- names(n_lang_id)[n_lang_id == 2]

#!# There are 28 participants who used more than one language. still 28 in this version

# Remove rows for which both day number and prompt number are missing.
warnd <- warnd[which(!(is.na(warnd$day_num) & is.na(warnd$prompt_num))),]

rm(n_lang_id, lang_id)

# 2.0 Clean data ----

# Turn date variables to date or POSIX
warnd$date           <- as.Date(warnd$date)
warnd$scheduled_time <- as.POSIXct(warnd$scheduled_time, 
                                    format = "%Y-%m-%dT%H:%M:%SZ",
                                    tz = "CET")
warnd$prompt_time    <- as.POSIXct(warnd$prompt_time, 
                                    format = "%Y-%m-%dT%H:%M:%SZ",
                                    tz = "CET")
warnd$expiry_time    <- as.POSIXct(warnd$expiry_time, 
                                    format = "%Y-%m-%dT%H:%M:%SZ",
                                    tz = "CET")
# Turn language to factor
warnd$surv_lang <- factor(warnd$surv_lang)

# Reorder and rename variables
names(warnd)[names(warnd) == "external_id"] <- "id"
names(warnd)[names(warnd) == "surv_lang"]   <- "lang"

# Sort data by ID, date, and prompt_num
warnd <- warnd |> dplyr::arrange(id, date, prompt_num)

warnd <- warnd[!is.na(warnd$lang),]


# Check whether all ema records have day and prompt number.
 summary(warnd[warnd$prompt_num != 5, ])
 warnd[warnd$prompt_num != 5 & is.na(warnd$day_num), ]
# All ema assignments have a day and prompt number assigned.

# Get beep/prompt number as continuous
# Beep number sequential
warnd$bn       <- (warnd$day_num - 1) * 4 + warnd$prompt_num
# Beep number sequential adding skip over nights
warnd$bn_night <- (warnd$day_num - 1) * 5 + warnd$prompt_num
# Beep number sequential grid approximation (see TINTERVAL option in Mplus)
warnd$bn_grid  <- (warnd$day_num - 1) * 6 + warnd$prompt_num

# Relocate new beep number variables.
warnd <- warnd |> 
  dplyr::relocate(c("bn",
                    "bn_night", "bn_grid"), 
                  .after = "prompt_num")

# 3.0 Split data ----

# Dataframe for EMA data

warnd_ema <- warnd[, c("id", "lang", "date", "day_num",
                         "prompt_num", "bn", "bn_night", "bn_grid", 
                         "prompt_time", "sad_d", "stressed_d", 
                         "overwhelm_d", "nervous_d", "ruminate_d", 
                         "irritable_d", "cheerful_d", 
                         "motivated_d", "relaxed_d", "rt_sad_d", 
                        "rt_stressed_d", "rt_overwhelm_d", "rt_nervous_d", 
                        "rt_ruminate_d", "rt_irritable_d", "rt_cheerful_d", 
                        "rt_motivated_d", "rt_sad_d")]

# Remove rows with complete or partial missingness

# Number of missing values per row
ema_miss  <- apply(
  warnd_ema[, grep("d", names(warnd_ema), value = TRUE)], 
  1, function(x) sum(is.na(x))
)


#!# Check missingness.
table(ema_miss)  #!# 684 rows have between 1 to 18 missing values

# Remove rows with complete or partial missingness for each dataset.
warnd_ema  <- warnd_ema[ema_miss == 0, ]

rm(ema_miss, warnd)

# 4.0 Data Quality Checks and Tidying ----


# Truncate EMA variable names to 7 characters
names(warnd_ema)[grep("_d", names(warnd_ema))] <- substring(
  gsub("_d", "", names(warnd_ema)[grep("_d", names(warnd_ema))]), 1, 7
)

# Total number of participants for each dataset.
esmpack::nsub(id, warnd_ema)  #!# 1167

# Check participants have only one language
unique(tapply(warnd_ema$lang, warnd_ema$id, function(x) length(unique(x))))

# Check compliance per subject
compliance_ema  <- esmpack::calc.nomiss(id, id, warnd_ema)

table(compliance_ema)

rm(compliance_ema)

# 5.0 Export data ----
saveRDS(warnd_ema, "Data/warnd_ema.rds")

rm(warnd_ema)



#----

# load preprocessed data
warnd_ema <- readRDS("data/warnd_ema.RDS")

# Load packages for dfa analyses
library(lme4)
library(dynr)
library(psych)
library(lavaan)
library(dplyr)

# Source functions 
source("aux_pfa.R")

# list_pp <- esm2list(warnd_ema, warnd_ema$id)

# Create pa vector, 3 items
pa <- c('relaxed', 'cheerfu', 'motivat')

# Create na vector, 6 items
na <- c('irritab', 'ruminat', 'nervous', 'overwhe', 'stresse', 'sad')

## Remove rows with complete missingness for all PAs 
# Identify number of missing values per row
n_miss_pa <- apply(warnd_ema[, c(pa)], 1, function(x) sum(is.na(x)))

warnd_pa <- warnd_ema[n_miss_pa != 3, ]

## Remove rows with complete missingness for all NAs
# Identify number of missing values per row
n_miss_na <- apply(warnd_ema[, c(na)], 1, function(x) sum(is.na(x)))

warnd_na <- warnd_ema[n_miss_na != 6, ]

# compute compliance per participant
compliance_pa <- esmpack::calc.nomiss(id, id, warnd_pa)
compliance_na <- esmpack::calc.nomiss(id, id, warnd_na)

rm(n_miss_pa, n_miss_na)

# Identify participants with less than 50 observations PA
warnd_pa_exclude50 <- names(which(compliance_pa < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_pa_50 <- warnd_pa[!(warnd_pa$id %in% warnd_pa_exclude50), ]

# Create time variable that is increasing pa
warnd_pa_50 <- warnd_pa_50 %>%
  arrange(id, date, prompt_num) %>%
  group_by(id) %>%
  mutate(time = row_number()) %>%
  ungroup()

# Identify participants with less than 50 observations NA
warnd_na_exclude50 <- names(which(compliance_na < 50))
# Create subsets of data
# Subset: participants that completed 50 or more days including NAs
warnd_na_50 <- warnd_na[!(warnd_na$id %in% warnd_na_exclude50), ]

# Create time variable that is increasing na
warnd_na_50 <- warnd_na_50 %>%
  arrange(id, date, prompt_num) %>%
  group_by(id) %>%
  mutate(time = row_number()) %>%
  ungroup()

rm(warnd_pa_exclude50, warnd_na_exclude50, warnd_pa, warnd_na)

# make sure both are data frame class
warnd_pa_50 <- as.data.frame(warnd_pa_50)
warnd_na_50 <- as.data.frame(warnd_na_50)

#run dfa function 
dfa_omega_pa <- esm_dfa_omega(data = warnd_pa_50, idlab = 'id', timelab = 'time', items = pa)

dfa_omega_na <- esm_dfa_omega(data = warnd_na_50, idlab = 'id', timelab = 'time', items = na)

 # extract id and omega for each pa and na
pa_omega <- dfa_omega_pa$dfa_omega[,c('id', 'dfa_omega')]
na_omega <- dfa_omega_na$dfa_omega[,c('id', 'dfa_omega')]

#rename dfa columns
colnames(pa_omega)[2] <- 'omega_pa'
colnames(na_omega)[2] <- 'omega_na'

#combine omega by id for pa and na
omega_pp <- merge(pa_omega, na_omega, by = 'id', all = TRUE)

#save as rds
saveRDS(omega_pp, 'rel_coef/dfa_omega_pp.rds')

#also save as csv
write.csv(dfa, 'rel_coef/dfa_omega_pp.csv')


#---------

# Load wp omega coefficients for reliability  
wp_rel <- readRDS('rel_coef/dfa_omega_pp.rds')

# Summary stats
summary(rel_coef)
# the model did not converge for 4 people in terms of pa, and for 25 people in terms of na

# Visualize distributions
hist(rel_coef$omega_pa)
hist(rel_coef$omega_na)

boxplot(rel_coef$omega_pa, rel_coef$omega_na,
        names = c("PA", "NA"))


#------
# Get single indices of careless responding per person (mean per index per person)

if(!require(pacman)) install.packages("pacman")
pacman::p_load("dplyr", "tidyr", "here", "ggplot2", "depmixS4", "tidyLPA",
               "tidiverse","viridis")

# load the data with the indices
data <- readRDS("lpa/df_indices.RDS")
#also load dfa coefficients if not already done
wp_rel <- readRDS('rel_coef/dfa_omega_pp.rds')

# retain only the data for which we have all indices available
data <- data[complete.cases(data),]

data <- data %>%
  mutate(
    longstring_count = as.numeric(longstring_count),
    mode_count = as.numeric(mode_count)
  )

# Only keep the mean per index per participant, so that id is 1 column, and each index per person represents another column
# each participant will have one row
indices_pp <- data %>%
          group_by(id = external_id) %>% 
          summarise(assess_sd_m = mean(assessment_sd, na.rm = TRUE),
                    mahal_dist_m = mean(mahalanobis_dist, na.rm = TRUE),
                    pca_dist_m = mean(robustpca_dist, na.rm = TRUE),
                    anto_m = mean(anto_violations, na.rm = TRUE),
                    rt_m = mean(average_response_time, na.rm = TRUE),
                    mode_m = mean(mode_count, na.rm = TRUE),
                    longstring_m = mean(longstring_count, na.rm = TRUE))

# Merge the reliability and CR variables per person + lpa class belongingess to be added
# This also only keeps the participants that are in both dataframes
final <- merge(indices_pp, wp_rel, by = 'id')

# Inspect 
summary(final) #1004 participants
# Interesting observation: when only keeping participants common to both, there are only 3 NAs for omega PA and only 1 for omega_na. 
# maybe the careless responding analysis already removed some of the participants whose models were likley not to converge

# Save file
saveRDS(final, 'cr_rel.RDS')



# In this file, we can start doing the analysis.
library(ggplot2)

theme_set(theme_bw() +
            theme(panel.border     = element_blank(), 
                  panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(), 
                  axis.line        = element_line(colour = "black")))

df_indices <- readRDS("lpa/df_indices.RDS")
dfa_omega_pp <- readRDS("rel_coef/dfa_omega_pp.rds")

summary(dfa_omega_pp)

ggplot(dfa_omega_pp, aes(x = omega_pa)) + 
  geom_histogram(aes(y = after_stat(density))) +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega[PA]^w),
       y = "Density")

ggplot(dfa_omega_pp, aes(x = omega_na)) + 
  geom_histogram(aes(y = after_stat(density))) +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega["NA"]^w),
       y = "Density")


cor(dfa_omega_pp$omega_pa, dfa_omega_pp$omega_na, use = "pair")

ggplot(dfa_omega_pp, aes(x = omega_pa, y = omega_na)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2) +
  labs(x = expression(omega["PA"]^w),
       y = expression(omega["NA"]^w)) + 
  ggpubr::stat_cor()


# correlate dfa with individual indices (correlation matrix for all variables); keep 2 digits
cor_matrix <- round(cor(final[,-which(names(final) == 'id')],
                  use = 'pairwise.complete.obs'), digits = 2)
# view cor matrix
cor_matrix

# long format
final_long <- final %>%
  pivot_longer(cols = c(assess_sd_m, mahal_dist_m, pca_dist_m,
                        anto_m, rt_m, mode_m, longstring_m), 
               names_to = 'index',
               values_to = 'value')

# plot scatterplot grids for reliability PA and CR indices
ggplot(final_long, aes(x= value, y = omega_pa)) + 
  geom_point(size = 0.5, shape = 19, position = position_jitter(width = 0.02, height = 0.02)) + 
  #geom_abline(linewidth = 2) +
  geom_smooth(method = 'lm', color = 'red') +
  facet_wrap(~index, scales = 'free_x') +
  labs(x = 'Careless Responding Index',
       y = 'DFA reliability for PA Items',
       title = 'Correlation between CR indices and Reliability for PA') +
    ggpubr::stat_cor(method = 'pearson',
                     label.x = Inf,
                     label.y = Inf,
                     hjust = 1,
                     vjust = 8, color = 'red') 

# plot scatterplot grids for reliability NA and CR indices
ggplot(final_long, aes(x= value, y = omega_na)) + 
  geom_point(size = 0.5, shape = 19, position = position_jitter(width = 0.02, height = 0.02)) + 
  # geom_abline(linewidth = 2) +
  geom_smooth(method = 'lm', color = 'blue') +
  facet_wrap(~index, scales = 'free_x') +
  labs(x = 'Careless Responding Index',
       y = 'DFA reliability for NA Items',
       title = 'Correlation between CR indices and Reliability for NA') +
  ggpubr::stat_cor(method = 'pearson',
                   label.x = Inf,
                   label.y = Inf,
                   hjust = 1,
                   vjust = 8, color = 'blue') 