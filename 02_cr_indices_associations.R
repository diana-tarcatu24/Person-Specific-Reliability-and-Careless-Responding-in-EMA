# This script aggregates the CR indices to the person level, and performs 
# the correlational analyses between CR indices and person-specific reliability
# Descriptives and plots of the occasion-level and aggregated single indices are also derived here.
# Lastly, CR indices are prepared for input in the ML-LPA (for LatentGOLD)

# Load packages-----
# Load the necessary packages
if (!require(pacman)) {install.packages("pacman")}
pacman::p_load("dplyr")

# # Descriptives of each CR single index at the occasion level----------------------
# Load CR single indices (per occasion)
df_indices <- readRDS("df_indices_counts.RDS")

indices <- c("assessment_sd", "mahalanobis_dist", "robustpca_dist",
             "anto_violations", "average_response_time", "sd_response_time",
             "longstring_count", "mode_count")

summary(df_indices)

# For antonym violation, which is binary check if there is zero-variance
var(df_indices$anto_violations, na.rm = TRUE) == 0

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
#added all = TRUE so all participants are kept even if they have NA in one df_indices frame but not the other
final <- merge(indices_pp_mean, wp_rel, by = "external_id", all = TRUE)

# Inspect 
summary(final)

# Save file
saveRDS(final, "cr_rel.RDS")

# Correlate CR indices with DFA omegas----------
# See correlation matrix for all variables
cor_matrix <- Hmisc::rcorr(as.matrix(final[,-which(names(final) == "external_id")]),
                        type = "pearson")

# view correlation matrix and p-value matrix
round(cor_matrix$r, digits = 2)
round(cor_matrix$P, digits = 3)

# Prepare CR indices for input in LatentGOLD to perform the ML-LPA-------

# retain only the data for which we have all indices available
df_indices <- df_indices[complete.cases(df_indices),]

# See how many unique ids are left to go into the ML-LPA
length(unique(df_indices$external_id)) #1107

# Save data in dat format
write.table(df_indices, file="lpa/indices_unstandardized.dat", sep=",", quote=FALSE, row.names = FALSE)

# Next perform the ML-LPA in LatentGOLD using the syntax file ML_LPA_syntax and save results of Model 4.----
# If you want to just load the ML-LPA already without estimating yourself, next go to script lpa_associations to plot level-1 profiles
# and extract level-2 classes and correlate them with reliability.
