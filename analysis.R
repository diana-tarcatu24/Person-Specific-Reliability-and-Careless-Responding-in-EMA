
# Get single indices of careless responding per person (mean per index per person)

if(!require(pacman)) install.packages("pacman")
pacman::p_load("dplyr", "tidyr", "here", "ggplot2", "depmixS4", "tidyLPA",
               "tidiverse","viridis")

# load the data with the indices
data <- readRDS("df_indices_counts.RDS")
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

# Merge the reliability and CR variables per person + lpa class belongingess to be added
# indices_pp <- merge(indices_pp_mean, indices_pp_med, by = 'external_id', all = TRUE) #added all = TRUE so all participants are kept even if they have NA in one dataframe but not the other
final <- merge(indices_pp_mean, wp_rel, by = 'external_id', all = TRUE)

# Inspect 
summary(final) #1184 participants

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

df_indices <- readRDS("df_indices_counts.RDS")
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
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2, color = 'palegreen4') +
  labs(x = expression(omega["PA"]^w),
       y = expression(omega["NA"]^w)) + 
  scale_x_continuous(limits = c(0,1)) +
  ggpubr::stat_cor()


# correlate dfa with individual indices (correlation matrix for all variables); keep 2 digits
cor_matrix <- round(cor(final[,-which(names(final) == 'external_id')],
                        use = 'pairwise.complete.obs'), digits = 2)
# view cor matrix
cor_matrix

# long format for mean
final_long_mean <- final %>%
  pivot_longer(cols = c(assess_sd_mean, mahal_dist_mean, pca_dist_mean,
                        anto_mean, rt_mean_mean, rt_sd_mean, mode_mean, longstring_mean), 
               names_to = 'index',
               values_to = 'value')

# Reorder + rename indices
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

# plot scatterplot grids for reliability PA and CR indices
ggplot(final_long_mean, aes(x= value, y = omega_pa)) + 
  geom_point(size = 0.5, shape = 19, position = position_jitter(width = 0.02, height = 0.02)) + 
  geom_smooth(method = 'lm', color = 'khaki2') +
  facet_wrap(~index, scales = 'free') +
  labs(x = 'Careless Responding Index',
       y = 'DFA reliability for PA Items',
       title = 'Correlation Between CR Indices and Reliability for PA') +
  ggpubr::stat_cor(method = 'pearson',
                   label.x = Inf,
                   label.y = Inf,
                   hjust = 1,
                   vjust = 8) 

# plot scatterplot grids for reliability NA and CR indices
ggplot(final_long_mean, aes(x= value, y = omega_na)) + 
  geom_point(size = 0.5, shape = 19, position = position_jitter(width = 0.02, height = 0.02)) + 
  geom_smooth(method = 'lm', color = 'lightskyblue4') +
  facet_wrap(~index, scales = 'free') +
  labs(x = 'Careless Responding Index',
       y = 'DFA reliability for NA Items',
       title = 'Correlation Between CR Indices and Reliability for NA') +
  ggpubr::stat_cor(method = 'pearson',
                   label.x = Inf,
                   label.y = Inf,
                   hjust = 1,
                   vjust = 8) 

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
  levels = c(1, 2, 3, 4),
  labels = c("Careful Responders", "Inconsistent Responders", 
             "Mixed Responders", "Invariable Responders"))

# Create summary table with frequencies for Level-2 classes
class_freq <- data %>%
  count(class_label) %>%
  mutate(
    percent = round(100 * n / sum(n), 1),
    label = paste0(percent, "%"))

# Plot the frequencies of Level-2 classes
ggplot(class_freq, aes(x = factor(class_label), y = n, fill = factor(class_label))) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = label), col = 'darkolivegreen', vjust = -0.5, size = 5) +
  scale_y_continuous(limits = c(0,800)) +
  labs(
    x = "Class",
    y = "Frequency",
    title = "Frequency of ML-LPA Level-2 Classes") +
  theme_minimal(base_size = 14)+
  theme(legend.position = 'none')

# Distribution of profiles across classes; add the variables manually from latentGOLD
# Create dataframe
classes_profiles <- data.frame( Profile = factor(rep(c('Careful', 'Inconsistent', 'Invariable', 'Slow RT'),2),
                                                 levels = c('Careful', 'Inconsistent', 'Invariable', 'Slow RT')),
                                Probability = c(0.6209,0.1997,0.1279,0.0515, # Class 1
                                                0.3911,0.4657,0.0552,0.088, # Class 2
                                                0.2583,0.2442,0.2303,0.2673, # Class 3
                                                0.2226,0.1527,0.5455,0.0791), # Class 4
                                
                                Class = rep(c("Careful Responders", "Inconsistent Responders", 
                                              "Mixed Responders", "Invariable Responders"), each = 4))

# Plot distributions using line graphs
ggplot(classes_profiles, aes(x = Profile, y = Probability, group = Class, 
                             color = Class, shape = Class)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3.5) +
  scale_y_continuous(limits = c(0,0.7),
                     expand = c(0,0)) +
  scale_color_manual(values = c("darkseagreen2","darkseagreen4","olivedrab2","olivedrab"), 
                     name = "Level-2 Class") +
  scale_shape_manual(values = c(18,16,17,15),
                     name = "Level-2 Class") +
  labs(x = 'Level-1 Profile', 
       y = 'Conditional Probability',
       color = 'Level-2 Class') +
  theme_minimal(base_size = 14)

# Remove NAs for plotting the boxplots
data <- na.omit(data)

# Correlate class belongingness with omegas
cor_test_pa <- cor.test(as.numeric(data$class_label),
                     data$omega_pa)
cor_test_pa

annot_text_pa <- paste0("r = ",
  round(cor_test_pa$estimate, 3),
  ", p = ", signif(cor_test_pa$p.value, 2))

# Plot to visualize relationship between level-2 class belongingness and omega for PA and NA
ggplot(data, aes(x = class_label, y = omega_pa, fill = class_label, color = class_label)) +
  geom_boxplot(color = 'black') +
  scale_fill_manual(values = c('lightgoldenrod','lightgoldenrod1','lightgoldenrod3','lightgoldenrod4'))+
  labs(
    x = "ML-LPA Class",
    y = expression(omega["PA"]^w),
    title = expression("ML-LPA Class vs. " ~ omega[PA])) +
  annotate("text",x = 1,y = 1.1,
           label = annot_text_pa, size = 5) +
  theme_minimal(base_size = 14)+
  theme(legend.position = 'none')

cor_test_na <- cor.test(as.numeric(data$class_label),
                        data$omega_na)
cor_test_na

annot_text_na <- paste0("r = ",
                        round(cor_test_na$estimate, 3),
                        ", p = ", signif(cor_test_na$p.value, 2))

ggplot(data, aes(x = class_label, y = omega_na, fill = class_label, color = class_label)) +
  geom_boxplot(color = 'black') +
  scale_fill_manual(values = c('lightblue3','lightblue1', 'lightblue','lightblue4'))+
  labs(
    x = "ML-LPA Class",
    y = expression(omega["NA"]^w),
    title = expression("ML-LPA Class vs. " ~ omega['NA'])) +
  annotate("text",x = 1,y = 1.1,
           label = annot_text_na, size = 5) +
  theme_minimal(base_size = 14)+
  theme(legend.position = 'none')


