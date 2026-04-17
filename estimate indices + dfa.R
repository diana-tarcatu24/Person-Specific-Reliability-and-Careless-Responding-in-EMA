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

# source functions necessary for estimating indices
source('00_functions.R')

# Load data stage 2
data <- read.csv('data/WARND_stage2_c1234_trainingset_around_30min_v2025_11_10.csv', sep = ';')

data <- data |> 
  filter(!is.na(counter))

#Relevant EMA items and their reaction times: 
ema_items <-  c("sad_d", "stressed_d", "overwhelm_d", "nervous_d", "ruminate_d", "irritable_d", "cheerful_d", "motivated_d", "relaxed_d")
rt_ema_items <- paste0("rt_", ema_items)

# Analysis

# We first define a list of all individual indices and their relevant parameters. This depends on `sd_within_assessment` being the first, to have no implicit missingness when using `left_join()` later below.
# Define the functions and their parameters
index_functions <- list(
  sd_within_assessment = list(
    func = calc_within_assessment_sd,
    args = list(
      items = ema_items,
      id_col = "external_id"
    )
  ),
  mahalanobis = list(
    func = calc_indicator_mahalanobis,
    args = list(items = ema_items)
  ),
  robust_pca = list(
    func = calc_indicator_rob_PCA_orthogonal_distance,
    args = list(items = ema_items)
  ),
  psychometric_antonym = list(
    func = calc_psychometric_antonym_violations,
    args = list(
      items = ema_items,
      antonym_pair = c("stressed_d", "relaxed_d"),
      # cor_threshold = 0.45,
      antonym_maxvalue_threshold = 4
    )
  ),
  mean_response_times = list(
    func = calc_summary_response_times,
    args = list(items = rt_ema_items, summary = "mean")
  ),
  sd_response_times = list(
    func = calc_summary_response_times,
    args = list(items = rt_ema_items, summary = "sd")
  ),
  
  items_at_mode = list(
    func = calc_mode_percentage,
    args = list(
      items = ema_items,
      id_col = "external_id"
    )
  ),
  longstring = list(
    func = calc_longstring_counts, 
    args = list(
      items = ema_items, 
      rt_items = rt_ema_items
    )
  )
)

## Full Analysis Individual Indices
#We split the full data set into multiple chunks for easier computation: 
# get list of ids
unique_ids <- data |> 
  distinct(external_id) |> 
  pull(external_id)

# create chunk labels
num_per_group <- 50
num_groups <- ceiling(length(unique_ids) / num_per_group)
group_labels <- rep(1:num_groups, each = num_per_group)[seq_along(unique_ids)]

# map external_ids to groups
id_groups <- data.frame(external_id = unique_ids, group = group_labels)
data_grouped <- data |> left_join(id_groups, by = "external_id")

# Split into a list of dataframes, one for each group
data_subsets <- split(data_grouped, data_grouped$group)

df_indices_list <- list()

time_before <- Sys.time()

# Process each chunk
for (i in seq(num_groups)) {
  cat("Processing chunk", i, "of", num_groups, "\n")
  
  chunk_data <- data_subsets[[i]]
  
  # calculate and combine indices for the current chunk
  indices <- index_functions |>
    purrr::map(
      .f = function(x) {
        do.call(x$func, c(list(data = chunk_data), x$args))
      }
    )
  
  chunk_indices <- indices |>
    purrr::reduce(
      .f = function(x, y) {
        x |>
          left_join(y, by = c("external_id", "counter"))
      }
    ) |>
    dplyr::mutate(mode_count = if_else(is.nan(mode_count), NA, mode_count)) |>
    dplyr::rename(k_values = kValues)
  
  # convert proportions to absolute numbers
  chunk_indices <- chunk_indices |>
    mutate(longstring_count = as.integer(longstring_count * length(ema_items)),
           mode_count = as.integer(mode_count * length(ema_items)))
  
  
  df_indices_list[[i]] <- chunk_indices
}

time_diff <- Sys.time() - time_before
# ~30mins.

# Combine all chunk results
df_indices <- df_indices_list |>
  purrr::reduce(
    .f = function(x, y) {
      x |>
        bind_rows(y, .id = "chunk_id")
    }
  ) |> 
  select(-chunk_id) |> 
  arrange(external_id, counter)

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

# source dfa functions
source('aux_pfa.R')

#run dfa function 
dfa_omega_pa <- esm_dfa_omega(data = warnd_pa_50, idlab = 'external_id', timelab = 'time', items = pa)

dfa_omega_na <- esm_dfa_omega(data = warnd_na_50, idlab = 'external_id', timelab = 'time', items = na)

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

#also save as csv
write.csv(omega_pp, 'rel_coef/dfa_omega_pp.csv')

#---------- here you can just load the already estimates omegas per person, in 1 file both PA and NA

wp_rel <- readRDS('rel_coef/dfa_omega_pp.rds')

# Summary stats of DFA
summary(wp_rel)

# visualize DFA
theme_set(theme_bw() +
            theme(panel.border     = element_blank(), 
                  panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(), 
                  axis.line        = element_line(colour = "black")))

dfa_omega_pp <- readRDS("rel_coef/dfa_omega_pp.rds")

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
