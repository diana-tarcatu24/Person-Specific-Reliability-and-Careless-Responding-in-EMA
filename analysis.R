
# Get single indices of careless responding per person (mean per index per person)

if(!require(pacman)) install.packages("pacman")
pacman::p_load("dplyr", "tidyr", "here", "ggplot2", "depmixS4", "tidyLPA",
               "tidiverse","viridis")

# load the data with the indices
data <- readRDS("df_indices_.RDS")
#also load dfa coefficients if not already done
wp_rel <- readRDS('rel_coef/dfa_omega_pp.rds')

# Only keep the mean per index per participant, so that id is 1 column, and each index per person represents another column
# each participant will have one row
indices_pp_mean <- data %>%
  group_by(external_id) %>% 
  summarise(assess_sd_mean = mean(assessment_sd, na.rm = TRUE),
            mahal_dist_mean = mean(mahalanobis_dist, na.rm = TRUE),
            pca_dist_mean = mean(robustpca_dist, na.rm = TRUE),
            anto_mean = mean(anto_violations, na.rm = TRUE),
            rt_mean_mean = mean(average_response_time, na.rm = TRUE),
            rt_sd_mean = mean(sd_response_time, na.rm = TRUE),
            mode_mean = mean(mode_count, na.rm = TRUE),
            longstring_mean = mean(longstring_count, na.rm = TRUE))

#------ MEDIAN
# Only keep the median per index per participant, so that id is 1 column, and each index per person represents another column
# each participant will have one row
indices_pp_med <- data %>%
  group_by(external_id) %>% 
  summarise(assess_sd_med = median(assessment_sd, na.rm = TRUE),
            mahal_dist_med = median(mahalanobis_dist, na.rm = TRUE),
            pca_dist_med = median(robustpca_dist, na.rm = TRUE),
            anto_med = median(anto_violations, na.rm = TRUE),
            rt_mean_med = median(average_response_time, na.rm = TRUE),
            rt_sd_med = median(sd_response_time, na.rm = TRUE),
            mode_med = median(mode_count, na.rm = TRUE),
            longstring_med = median(longstring_count, na.rm = TRUE))

# Merge the reliability and CR variables per person + lpa class belongingess to be added
indices_pp <- merge(indices_pp_mean, indices_pp_med, by = 'external_id', all = TRUE) #added all = TRUE so all participants are kept even if they have NA in one dataframe but not the other
final <- merge(indices_pp, wp_rel, by = 'external_id', all = TRUE)

# Inspect 
summary(final) #1184 participants

# Make scatterplot of the mean and median values -------------
# long format
final_long <- final %>%
  pivot_longer(
    cols = -c(external_id, omega_pa, omega_na),
    names_to = c("index", ".value"),
    names_pattern = "(.*)_(mean|med)"
  )

# plot scatterplot grid for mean vs median of single indices per person 
ggplot(final_long, aes(x= mean, y = med)) + 
  geom_point(size = 0.5, shape = 19, position = position_jitter(width = 0.02, height = 0.02)) + 
  #geom_abline(linewidth = 2) +
  geom_smooth(method = 'lm', color = 'green') +
  facet_wrap(~index, scales = 'free') +
  labs(x = 'Mean',
       y = 'Median',
       title = 'Correlation Between Per-Person Means and Medians of CR Single Indices') +
  ggpubr::stat_cor(method = 'pearson',
                   label.x = Inf,
                   label.y = Inf,
                   hjust = 1.5,
                   vjust = 2, color = 'green') 


### compliance for the affect items for all participants ###
# Load full data
warnd <- read.csv('data/WARND_stage2_c1234_trainingset_around_30min_v2025_11_10.csv', sep = ';')

warnd <- warnd |> 
  filter(!is.na(counter))

# Select only relevant affect items
warnd_ema <- warnd[, c("external_id",  "sad_d", "stressed_d", 
                       "overwhelm_d", "nervous_d", "ruminate_d", 
                       "irritable_d", "cheerful_d", 
                       "motivated_d", "relaxed_d")]

# Compute compliance
compliance_ema  <- esmpack::calc.nomiss(external_id, external_id, warnd_ema)

# Inspect compliance 
table(compliance_ema)

summary(compliance_ema)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 10.0   339.0   340.0   325.9   340.0   344.0 

# Save file
saveRDS(final, 'cr_rel.RDS')

library(ggplot2)

theme_set(theme_bw() +
            theme(panel.border     = element_blank(), 
                  panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(), 
                  axis.line        = element_line(colour = "black")))

df_indices <- readRDS("df_indices_.RDS")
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
cor_matrix <- round(cor(final[,-which(names(final) == 'external_id')],
                        use = 'pairwise.complete.obs'), digits = 2)
# view cor matrix
cor_matrix

# long format for mean and median separately
final_long_mean <- final %>%
  pivot_longer(cols = c(assess_sd_mean, mahal_dist_mean, pca_dist_mean,
                        anto_mean, rt_mean_mean, rt_sd_mean, mode_mean, longstring_mean), 
               names_to = 'index',
               values_to = 'value')

final_long_med <- final %>%
  pivot_longer(cols = c(assess_sd_med, mahal_dist_med, pca_dist_med,
                        anto_med, rt_mean_med, rt_sd_med, mode_med, longstring_med), 
               names_to = 'index',
               values_to = 'value')


# plot scatterplot grids for reliability PA and CR indices
ggplot(final_long_mean, aes(x= value, y = omega_pa)) + 
  geom_point(size = 0.5, shape = 19, position = position_jitter(width = 0.02, height = 0.02)) + 
  #geom_abline(linewidth = 2) +
  geom_smooth(method = 'lm', color = 'red') +
  facet_wrap(~index, scales = 'free') +
  labs(x = 'Careless Responding Index',
       y = 'DFA reliability for PA Items',
       title = 'Correlation between CR indices and Reliability for PA') +
  ggpubr::stat_cor(method = 'pearson',
                   label.x = Inf,
                   label.y = Inf,
                   hjust = 1,
                   vjust = 8, color = 'red') 

# plot scatterplot grids for reliability NA and CR indices
ggplot(final_long_mean, aes(x= value, y = omega_na)) + 
  geom_point(size = 0.5, shape = 19, position = position_jitter(width = 0.02, height = 0.02)) + 
  # geom_abline(linewidth = 2) +
  geom_smooth(method = 'lm', color = 'blue') +
  facet_wrap(~index, scales = 'free') +
  labs(x = 'Careless Responding Index',
       y = 'DFA reliability for NA Items',
       title = 'Correlation between CR indices and Reliability for NA') +
  ggpubr::stat_cor(method = 'pearson',
                   label.x = Inf,
                   label.y = Inf,
                   hjust = 1,
                   vjust = 8, color = 'blue') 

