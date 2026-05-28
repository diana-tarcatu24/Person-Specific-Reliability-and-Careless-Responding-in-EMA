library(tidyr)
library(dplyr)
library(ggplot2)

assessment_sd <- c(-0.25,-0.01,0.60,-0.23)
maha_dist <- c(-0.12,0.92,-0.74,-0.19)
robust_pca <- c(-0.26,0.96,-0.57,-0.12)
antonym <- c(-0.04,0.18,-0.12,-0.05)
rt <- c(-0.25,0.06,-0.24,1.26)
longstring <- c(-0.32,-0.53,0.74,0.96)
mode <- c(-0.39,-0.72,1.15,0.82)
profile <- c('Careful', 'Inconsistent', 'Invariable', 'Slow RT')

# Create dataframe
indices_centred <- data.frame(profile,assessment_sd,maha_dist,robust_pca,antonym,rt,longstring,mode)

# Long format
indices_long <-indices_centred %>%
  pivot_longer(
    cols = -profile,
    names_to = 'index',
    values_to = 'distance')

# Plot 
ggplot(indices_long, 
       aes(x = factor(profile, labels = c('Careful','Inconsistent',
                                          'Invariable','Slow RT')),
           y = distance, fill = factor(index, levels = c('assessment_sd','longstring',
                                           'mode','maha_dist','robust_pca',
                                           'antonym','rt'),
                                       labels = c('Within-Assessment SD','Longstring Count',
                                                                    'Mode Count','Mahalanobis Distance','Robust PCA',
                                                                    'Antonym Violation','Average RT')))) +
  geom_bar(stat = 'identity', position = position_dodge()) +
  labs(x = 'Profile', y = 'Distance from Means (in SDs)',
       fill = 'Careless Responding Index') +
  scale_fill_manual(values = c('azure3', 'cadetblue3', 'deepskyblue4', 'olivedrab', 
                               'palegreen3', 'seagreen1', 'snow4')) +
  theme_minimal(base_size = 14)

#---------------------
# Simple descriptive plots of each CR single index
#----------------------

# Load CR single indices (per occasion)

df_indices <- readRDS('df_indices_counts.RDS')

indices <- c("assessment_sd", "mahalanobis_dist", "robustpca_dist",
             "anto_violations", "average_response_time", "sd_response_time",
             "longstring_count", "mode_count")

# pivot the data to long format for ggplot
data_long <- dplyr::select(df_indices, dplyr::all_of(indices)) %>%
  tidyr::pivot_longer(cols = everything(), 
                      names_to = "variable", 
                      values_to = "value")


# plot distributions using ggplot
ggplot(data_long, aes(x = value)) +
  geom_histogram(bins = 30, fill = "lightgoldenrod4", 
                 color = "white", 
                 alpha = 0.8) +
  facet_wrap(~ variable, scales = "free", ncol = 2) +
  theme_minimal() +
  labs(title = "Distributions of Indices",
       x = "Value", y = "Count")

# plot not very useful honestly for multiple indices at the occasion level :( so I am making a table for these descriptives

# For antonym violation, which is binary
# check if there is zero-variance in any index
sapply(df_indices["anto_violations"], function(x) var(x, na.rm = TRUE) == 0)

# check how many antonym violations are present
table(df_indices$anto_violations)

#    0      1 
# 202836   3482 

# Load aggregated single indices ---------------
complete <- readRDS('complete.RDS')

indices <- c("assess_sd_mean",  "longstring_mean", "mode_mean",
             "mahal_dist_mean", "pca_dist_mean",
             "anto_mean", "rt_mean_mean", "rt_sd_mean")

# pivot the data to long format for ggplot
data_long <- dplyr::select(complete, dplyr::all_of(indices)) %>%
  tidyr::pivot_longer(cols = everything(), 
                      names_to = "variable", 
                      values_to = "value")

# Reorder + rename indices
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


# plot distributions using ggplot
ggplot(data_long, aes(x = value)) +
  geom_histogram(bins = 30, fill = "lightgoldenrod4", 
                 color = "white", 
                 alpha = 0.8) +
  facet_wrap(~ variable, scales = "free", ncol = 2) +
  theme_minimal() +
  labs(title = "Distributions of Indices Aggregated at the Person Level",
       x = "Value", y = "Count")
