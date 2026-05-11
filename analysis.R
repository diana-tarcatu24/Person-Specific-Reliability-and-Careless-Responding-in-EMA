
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
  geom_smooth(method = 'lm', color = 'tan4') +
  facet_wrap(~index, scales = 'free') +
  labs(x = 'Mean',
       y = 'Median',
       title = 'Correlation Between Per-Person Means and Medians of CR Single Indices') +
  ggpubr::stat_cor(method = 'pearson',
                   label.x = Inf,
                   label.y = Inf,
                   hjust = 1.5,
                   vjust = 1.3, color = 'tan4') 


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
  geom_histogram(aes(y = after_stat(density)), fill = 'khaki4') +
  geom_density(linewidth = 2, color = 'khaki') + 
  labs(x = expression(omega[PA]^w),
       y = "Density")

ggplot(dfa_omega_pp, aes(x = omega_na)) + 
  geom_histogram(aes(y = after_stat(density)), fill = 'lightcyan4') +
  geom_density(linewidth = 2, color = 'lightblue') + 
  labs(x = expression(omega["NA"]^w),
       y = "Density")

cor(dfa_omega_pp$omega_pa, dfa_omega_pp$omega_na, use = "pair")

ggplot(dfa_omega_pp, aes(x = omega_pa, y = omega_na)) +
  geom_point(size = 2, shape = 19, color = ) +
  geom_abline(linewidth = 2, color = 'seagreen4') +
  labs(x = expression(omega["PA"]^w),
       y = expression(omega["NA"]^w)) + 
  ggpubr::stat_cor(color = 'seagreen4')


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
  geom_smooth(method = 'lm', color = 'yellow2') +
  facet_wrap(~index, scales = 'free') +
  labs(x = 'Careless Responding Index',
       y = 'DFA reliability for PA Items',
       title = 'Correlation between CR indices and Reliability for PA') +
  ggpubr::stat_cor(method = 'pearson',
                   label.x = Inf,
                   label.y = Inf,
                   hjust = 1,
                   vjust = 8, color = 'khaki4') 

# plot scatterplot grids for reliability NA and CR indices
ggplot(final_long_mean, aes(x= value, y = omega_na)) + 
  geom_point(size = 0.5, shape = 19, position = position_jitter(width = 0.02, height = 0.02)) + 
  geom_smooth(method = 'lm', color = 'lightskyblue4') +
  facet_wrap(~index, scales = 'free') +
  labs(x = 'Careless Responding Index',
       y = 'DFA reliability for NA Items',
       title = 'Correlation between CR indices and Reliability for NA') +
  ggpubr::stat_cor(method = 'pearson',
                   label.x = Inf,
                   label.y = Inf,
                   hjust = 1,
                   vjust = 8, color = 'lightskyblue4') 

# --------------------------------------------------------------
#------------- ML-LPA DFA correlation --------------------------
#---------------------------------------------------------------
# Load complete dataset with the class belongingness too
# (first need to run the script 'class_belongingness' to have this file)
data <- readRDS('complete.RDS')

# Need ggplot and dyplr, should be already loaded

# Turn class variable to factor and name the levels
data$class_label <- factor(
  data$class_belong,
  levels = c(1, 2),
  labels = c("Careful", "Careless")
)

# Create summary table with frequencies for Level-2 classes
class_freq <- data %>%
  count(class_label) %>%
  mutate(
    percent = round(100 * n / sum(n), 1),
    label = paste0(percent, "%")
  )

# Plot the frequencies of Level-2 classes
ggplot(class_freq, aes(x = factor(class_label), y = n, fill = factor(class_label))) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = label), col = 'darkolivegreen', vjust = -0.5, size = 5) +
  scale_fill_manual(values = c('darkolivegreen3', 'darkolivegreen4'))+
  scale_y_continuous(limits = c(0,800)) +
  labs(
    x = "Class",
    y = "Frequency",
    title = "Frequency of ML-LPA Level-2 Classes"
  ) +
  theme_minimal(base_size = 14)+
  theme(legend.position = 'none')

# Distribution of profiles across classes
# Make plots in excel for this 

# Correlate class belongingness with omegas
cor(data$omega_pa, data$class_belong, use = "pair") #-0.06
cor(data$omega_na, data$class_belong, use = "pair") #-0.20

# Plot to visualize relationship between level-2 class belongingness and omega for PA and NA
ggplot(data, aes(x = class_label, y = omega_pa, fill = class_label, color = class_label)) +
  geom_boxplot(color = 'black') +
  geom_jitter(aes(color = class_label), width = 0.1, alpha = 0.3, size = 1) +
  scale_fill_manual(values = c('lightgoldenrod','lightgoldenrod3'))+
  scale_color_manual(values = c('lightblue3','lightblue3'))+
  labs(
    x = "ML-LPA Class",
    y = expression(omega[PA]),
    title = expression("ML-LPA Class vs. " ~ omega[PA])
  ) +
  theme_minimal(base_size = 14)+
  theme(legend.position = 'none')

ggplot(data, aes(x = class_label, y = omega_na, fill = class_label, color = class_label)) +
  geom_boxplot(color = 'black') +
  geom_jitter(aes(color = class_label), width = 0.1, alpha = 0.3, size = 1) +
  scale_fill_manual(values = c('lightblue3','wheat3'))+
  scale_color_manual(values = c('palegreen4','palegreen4'))+
  labs(
    x = "ML-LPA Class",
    y = expression(omega['NA']),
    title = expression("ML-LPA Class vs. " ~ omega['NA'])
  ) +
  theme_minimal(base_size = 14)+
  theme(legend.position = 'none')

