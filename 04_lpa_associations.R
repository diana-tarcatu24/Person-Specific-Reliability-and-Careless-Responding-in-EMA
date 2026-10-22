# This script plots level-1 profiles, extracts Level-2 class membership per person
# and performs correlational analyses between reliability and class membership

# Load packages-----
library(tidyr)
library(dplyr)
library(ggplot2)

# Plot distribution of CR indices across level-1 profiles-------

# Manually input values from Excel file where necessary LatentGOLD output is organized and visualized
#!# Unclear comment. I do not understand what is going on here or where these numbers
#!# come from.
#!# If this comes from the file fits_LPA.xlsx, you could have copied the relevant
#!# table into a new sheet and load only that sheet into R, or copy them into a 
#!# new excel file, csv, txt, or dat file and load that file into R.
#!# To directly read Excel files, you can use, for example, the package readxl,
#!# which allows you to read just one sheet in the workbook with read_excel(). 
assessment_sd <- c(-0.26,0.00,0.60,-0.24)
maha_dist <- c(-0.12,0.88,-0.74,-0.18)
robust_pca <- c(-0.28,0.94,-0.57,-0.09)
antonym <- c(-0.05,0.19,-0.12,-0.04)
rt <- c(-0.25,0.04,-0.24,1.26)
longstring <- c(-0.31,-0.54,0.74,0.92)
mode <- c(-0.38,-0.72,1.15,0.79)

# Define profile labels
profile <- c("Careful", "Inconsistent", "Invariable", "Slow RT")

# Create complete frame with the necessary variables
indices_centred <- data.frame(profile,assessment_sd,maha_dist,robust_pca,antonym,rt,longstring,mode)

# Long format for plotting
indices_long <-indices_centred %>%
  pivot_longer(
    cols = -profile,
    names_to = "index",
    values_to = "distance")

# Plot
ggplot(indices_long, 
       aes(x = factor(profile, labels = c("Careful","Inconsistent",
                                          "Invariable","Slow RT")),
           y = distance, fill = factor(index, levels = c("assessment_sd","longstring",
                                                         "mode","maha_dist","robust_pca",
                                                         "antonym","rt"),
                                       labels = c("Within-Assessment SD","Longstring Count",
                                                  "Mode Count","Mahalanobis Distance","Robust PCA",
                                                  "Antonym Violation","Average RT")))) +
  geom_bar(stat = "identity", position = position_dodge()) +
  labs(x = "Profile", y = "Distance from Index Means (in SDs)",
       fill = "Careless Responding Index") +
  geom_bar(stat = "identity",
           position = position_dodge(width = 0.9),
           color = "white") +
  scale_x_discrete(expand = expansion(add = 0.8)) +
  geom_vline(xintercept = c(1.5, 2.5, 3.5), linetype = "dashed", color = "grey20") +
  scale_fill_manual(values = c("darkslategray1", "cadetblue3", "deepskyblue4", "olivedrab", 
                               "palegreen3", "seagreen1", "snow4")) +
  theme_minimal(base_size = 14)

# Extract level-2 class membership from LatentGOLD output-----
# Load LatentGold model 4 output 
ml_lpa <- read.table("lpa/Model4.txt", header = TRUE, sep = "", dec = ".")

# Load final completeset
final <- readRDS("cr_rel.RDS")

# Only keep the class membership per person
class_belong <-tapply(ml_lpa$Modal, ml_lpa$external_id, mean)

# Convert to complete frame 
class_pp <- data.frame(names(class_belong), class_belong)

# Change ID column name to match other completeframes
colnames(class_pp)[1] <- "external_id"

# Merge with the completeset, keep all participants with all = TRUE
complete <- merge(final, class_pp, by = "external_id", all = TRUE)

# Save complete file
#!# This one matches!!!
saveRDS(complete, "complete.RDS")

# See how many belong to which class
table(complete$class_belong)
#  1   2   3   4 
# 371 287 235 214

# Turn class variable to factor and name the levels
complete$class_label <- factor(
  complete$class_belong,
  levels = c(1, 2, 3, 4),
  labels = c("Careful Responders", "Inconsistent Responders", 
             "Mixed Responders", "Invariable Responders"))

# Create summary table with frequencies for Level-2 classes
class_freq <- complete %>%
  count(class_label) %>%
  mutate(
    percent = round(100 * n / sum(n), 1),
    label = paste0(percent, "%"))

# Plot the frequencies of Level-2 classes (optional, not included in the manuscript)
ggplot(class_freq, aes(x = factor(class_label), y = n, fill = factor(class_label))) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = label), col = "darkolivegreen", vjust = -0.5, size = 5) +
  scale_y_continuous(limits = c(0,800)) +
  labs(
    x = "Class",
    y = "Frequency",
    title = "Frequency of ML-LPA Level-2 Classes") +
  theme_minimal(base_size = 14)+
  theme(legend.position = "none")

# Perform ML-LPA x DFA correlational analyses --------------------------

# Distribution of profiles across classes; add the variables manually from latentGOLD
# Create completeframe
#!# If these numbers come from the xlsx file, same as previous comment,
#!# you could have copy them into a new sheet or a new file and load that instead.
classes_profiles <- data.frame( Profile = factor(rep(c("Careful", "Inconsistent", "Invariable", "Slow RT"),2),
                                                 levels = c("Careful", "Inconsistent", "Invariable", "Slow RT")),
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
  labs(x = "Level-1 Profile", 
       y = "Conditional Probability",
       color = "Level-2 Class") +
  theme_minimal(base_size = 14)

# Remove NAs for plotting the boxplots
complete <- na.omit(complete)

# Correlate class belongingness with omegas
cor_test_pa <- cor.test(as.numeric(complete$class_label),
                        complete$omega_pa)
cor_test_pa

annot_text_pa <- paste0("r = ",
                        round(cor_test_pa$estimate, 3),
                        ", p = ", signif(cor_test_pa$p.value, 2))

# Plot to visualize relationship between level-2 class belongingness and omega for PA and NA
ggplot(complete, aes(x = class_label, y = omega_pa, fill = class_label, color = class_label)) +
  geom_boxplot(color = "black") +
  scale_fill_manual(values = c("lightgoldenrod","lightgoldenrod1","lightgoldenrod3","lightgoldenrod4"))+
  labs(
    x = "ML-LPA Class",
    y = expression(omega["PA"]^w),
    title = expression("ML-LPA Class vs. " ~ omega[PA])) +
  annotate("text",x = 1,y = 1.1,
           label = annot_text_pa, size = 5) +
  theme_minimal(base_size = 14)+
  theme(legend.position = "none")

cor_test_na <- cor.test(as.numeric(complete$class_label),
                        complete$omega_na)
cor_test_na

annot_text_na <- paste0("r = ",
                        round(cor_test_na$estimate, 3),
                        ", p = ", signif(cor_test_na$p.value, 2))

ggplot(complete, aes(x = class_label, y = omega_na, fill = class_label, color = class_label)) +
  geom_boxplot(color = "black") +
  scale_fill_manual(values = c("lightblue3","lightblue1", "lightblue","lightblue4"))+
  labs(
    x = "ML-LPA Class",
    y = expression(omega["NA"]^w),
    title = expression("ML-LPA Class vs. " ~ omega["NA"])) +
  annotate("text",x = 1,y = 1.1,
           label = annot_text_na, size = 5) +
  theme_minimal(base_size = 14)+
  theme(legend.position = "none")






# Next go to sensitivity_analysis.