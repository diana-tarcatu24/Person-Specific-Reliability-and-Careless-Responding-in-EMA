# This script aggregates the CR indices to the person level, and performs 
# the correlational analyses between CR indices and person-specific reliability
# Descriptives and plots of the occasion-level and aggregated single indices are also derived here.
# Lastly, CR indices are prepared for input in the ML-LPA (for LatentGOLD)

# Load packages-----
# Load the necessary packages
if (!require(pacman)) {install.packages("pacman")}
pacman::p_load("dplyr", "tidyr", "ggplot2")

# # Descriptives of each CR single index at the occasion level----------------------
# Load CR single indices (per occasion)
df_indices <- readRDS("df_indices_counts.RDS")

indices <- c("assessment_sd", "mahalanobis_dist", "robustpca_dist",
             "anto_violations", "average_response_time", "sd_response_time",
             "longstring_count", "mode_count")

# Pivot the df_indices to long format for ggplot
df_indices_long <- dplyr::select(df_indices, dplyr::all_of(indices)) %>%
  tidyr::pivot_longer(cols = everything(), 
                      names_to = "variable", 
                      values_to = "value")

# Plot distributions using ggplot
ggplot(df_indices_long, aes(x = value)) +
  geom_histogram(bins = 30, fill = "lightgoldenrod4", 
                 color = "white", 
                 alpha = 0.8) +
  facet_wrap(~ variable, scales = "free", ncol = 2) +
  theme_minimal() +
  labs(title = "Distributions of Indices",
       x = "Value", y = "Count")

# Plot is not very useful honestly for multiple indices at the occasion level
# Instead derive descriptives of the indices
summary(df_indices)

# For antonym violation, which is binary check if there is zero-variance
#!# Why using sapply for this? why not simply:
#!# var(df_indices$anto_violations, na.rm = TRUE) == 0
#!# Unless you wanted to check this per person, in which case you needed tapply().
sapply(df_indices["anto_violations"], function(x) var(x, na.rm = TRUE) == 0)

# Check how many antonym violations are present
table(df_indices$anto_violations)
#    0      1 
# 202836   3482 

# Aggregate each CR index to the person level--------

# Load the df_indices with the indices only if not already loaded
# df_indices <- readRDS("df_indices_counts.RDS")
# Load DFA coefficients
wp_rel <- readRDS("rel_coef/dfa_omega_pp.rds")

# Only keep the mean per index per participant, so that ID is 1 column, and each index per person represents another column
# Each participant will have one row
indices_pp_mean <- df_indices %>%
  group_by(external_id) %>% 
  summarise(assess_sd_mean = mean(assessment_sd, na.rm = TRUE),
            mahal_dist_mean = mean(mahalanobis_dist, na.rm = TRUE),
            pca_dist_mean = mean(robustpca_dist, na.rm = TRUE),
            anto_mean = mean(anto_violations, na.rm = TRUE),
            rt_mean_mean = mean(average_response_time, na.rm = TRUE),
            rt_sd_mean = mean(sd_response_time, na.rm = TRUE),
            mode_mean = mean(mode_count, na.rm = TRUE),
            longstring_mean = mean(longstring_count, na.rm = TRUE))

# Merge the reliability and CR indices per person 
#added all = TRUE so all participants are kept even if they have NA in one df_indicesframe but not the other
final <- merge(indices_pp_mean, wp_rel, by = "external_id", all = TRUE)

# Inspect 
summary(final) #1184 participants

# Save file
#!# Somehow, this does not match. I ran all the previous code, loading the
#!# RDS files that you saved and loaded cr_rel.RDS in a different object.
#!# Differences are in mode_mean, longstring_mean, and omega_pa. 
saveRDS(final, "cr_rel.RDS")

# Descriptive plot of the aggregated single indices---------------

# Vector with the indices
indices <- c("assess_sd_mean",  "longstring_mean", "mode_mean",
             "mahal_dist_mean", "pca_dist_mean",
             "anto_mean", "rt_mean_mean", "rt_sd_mean")

# Pivot the data to long format for ggplot
data_long <- dplyr::select(indices_pp_mean, dplyr::all_of(indices)) %>%
  tidyr::pivot_longer(cols = everything(), 
                      names_to = "variable", 
                      values_to = "value")

# Reorder and rename indices
data_long$variable <- factor(
  data_long$variable,
  levels = c(
    "assess_sd_mean",
    "longstring_mean",
    "mode_mean",
    "mahal_dist_mean",
    "pca_dist_mean",
    "anto_mean",
    "rt_mean_mean",
    "rt_sd_mean"),
  labels = c(
    "Assessment SD",
    "Longstring Count",
    "Mode Count",
    "Mahalanobis Distance",
    "Robust PCA Distance",
    "Antonym Violation",
    "Average RT",
    "SD of RTs"))

# Plot distributions of aggregated indices using ggplot
ggplot(data_long, aes(x = value)) +
  geom_histogram(bins = 30, fill = "lightgoldenrod4", 
                 color = "white", 
                 alpha = 0.8) +
  facet_wrap(~ variable, scales = "free", ncol = 2) +
  theme_minimal() +
  labs(title = "Distributions of Indices Aggregated at the Person Level",
       x = "Value", y = "Count")

# Correlate CR indices with DFA omegas----------
# See correlation matrix for all variables; keep 2 digits
cor_matrix <- round(cor(final[,-which(names(final) == "external_id")],
                        use = "pairwise.complete.obs"), digits = 2)
# view correlation matrix
cor_matrix

# Convert to long format for mean
final_long_mean <- final %>%
  pivot_longer(cols = c(assess_sd_mean, mahal_dist_mean, pca_dist_mean,
                        anto_mean, rt_mean_mean, rt_sd_mean, mode_mean, longstring_mean), 
               names_to = "index",
               values_to = "value")

# Reorder and rename indices for the plots
final_long_mean$index <- factor(
  final_long_mean$index,
  
  levels = c(
    "assess_sd_mean",
    "longstring_mean",
    "mode_mean",
    "mahal_dist_mean",
    "pca_dist_mean",
    "anto_mean",
    "rt_mean_mean",
    "rt_sd_mean"),
  labels = c(
    "Assessment SD",
    "Longstring Count",
    "Mode Count",
    "Mahalanobis Distance",
    "Robust PCA Distance",
    "Antonym Violation",
    "Average RT",
    "SD of RTs"))

# Plot scatterplot grids for reliability PA and CR indices
ggplot(final_long_mean, aes(x= value, y = omega_pa)) + 
  geom_point(size = 0.5, shape = 19, position = position_jitter(width = 0.02, height = 0.02)) + 
  geom_smooth(method = "lm", color = "khaki2") +
  facet_wrap(~index, scales = "free") +
  labs(x = "Careless Responding Index",
       y = "DFA reliability for PA Items",
       title = "Correlation Between CR Indices and Reliability for PA") +
  ggpubr::stat_cor(method = "pearson",
                   label.x = Inf,
                   label.y = Inf,
                   hjust = 1,
                   vjust = 8) 

# Plot scatterplot grids for reliability NA and CR indices
ggplot(final_long_mean, aes(x= value, y = omega_na)) + 
  geom_point(size = 0.5, shape = 19, position = position_jitter(width = 0.02, height = 0.02)) + 
  geom_smooth(method = "lm", color = "lightskyblue4") +
  facet_wrap(~index, scales = "free") +
  labs(x = "Careless Responding Index",
       y = "DFA reliability for NA Items",
       title = "Correlation Between CR Indices and Reliability for NA") +
  ggpubr::stat_cor(method = "pearson",
                   label.x = Inf,
                   label.y = Inf,
                   hjust = 1,
                   vjust = 8) 

# Prepare CR indices for input in LatentGOLD to perform the ML-LPA-------

# retain only the data for which we have all indices available
df_indices <- df_indices[complete.cases(df_indices),]

# See how many unique ids are left to go into the ML-LPA
length(unique(df_indices$external_id)) #1107

# Save data in dat format
#!# The saved data in indices_unstandardized.dat does not match df_indices when
#!# created with this script.
write.table(df_indices, file="indices_unstandardized.dat", sep=" ", quote=FALSE, row.names = FALSE)

# Next perform the ML-LPA in LatentGOLD using the syntax file ML_LPA_syntax and save results of Model 4.----
# If you want to just load the ML-LPA already without estimating yourself, next go to script lpa_associations to plot level-1 profiles
# and extract level-2 classes and correlate them with reliability.
