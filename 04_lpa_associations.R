# This script plots level-1 profiles, extracts Level-2 class membership per person
# and performs correlational analyses between reliability and class membership

# Load packages-----
if (!require(pacman)) {install.packages("pacman")}
pacman::p_load("dplyr","tidyr","ggplot2","readxl")

# Plot distribution of CR indices across level-1 profiles-------
#!# Unclear comment. I do not understand what is going on here or where these numbers
#!# come from.
#!# If this comes from the file fits_LPA.xlsx, you could have copied the relevant
#!# table into a new sheet and load only that sheet into R, or copy them into a 
#!# new excel file, csv, txt, or dat file and load that file into R.
#!# To directly read Excel files, you can use, for example, the package readxl,
#!# which allows you to read just one sheet in the workbook with read_excel().
#!D# Now I load all the numbers directly from the excel file
# Load the table containing the level-1 profile means of each CR index (fits_lpa.xlsx)
indices_centred <- read_excel("lpa/fits_lpa.xlsx",
                              sheet = "Indices_per_profile_centered")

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
  geom_vline(xintercept = c(1.5, 2.5, 3.5), linetype = "dashed", color = "grey26") +
  scale_fill_manual(values = c("darkslategray1", "cadetblue3", "deepskyblue4", "olivedrab", 
                               "palegreen3", "seagreen1", "snow4")) +
  theme_minimal(base_size = 14)

rm(indices_centred, indices_long)

# Extract level-2 class membership from LatentGOLD output-----
# Load LatentGold model 4 output 
ml_lpa <- read.table("lpa/Model4.txt", header = TRUE, sep = "", dec = ".")

# Load final complete set
final <- readRDS("cr_rel.RDS")

# Only keep the class membership per person
class_belong <-tapply(ml_lpa$Modal, ml_lpa$external_id, mean)

# Convert to complete frame 
class_pp <- data.frame(names(class_belong), class_belong)

# Change ID column name to match other complete frames
colnames(class_pp)[1] <- "external_id"

# Merge with the complete set, keep all participants with all = TRUE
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

# Perform ML-LPA x DFA correlational analyses --------------------------

# Distribution of profiles across classes
classes_profiles <- read_excel("lpa/fits_lpa.xlsx",
                              sheet = "Profiles_per_class")

#!# If these numbers come from the xlsx file, same as previous comment,
#!# you could have copy them into a new sheet or a new file and load that instead.
#!D# Done!
# Long format
classes_profiles <- classes_profiles %>%
  pivot_longer(
    cols = -Class,
    names_to = "Profile",
    values_to = "Probability")

# Set the profiles and classes
classes_profiles$Profile <- factor(classes_profiles$Profile,
                                   levels = c("Careful", "Inconsistent", "Invariable", "Slow RT"))
classes_profiles$Class <- factor(classes_profiles$Class,levels = c("Careful Responders", "Inconsistent Responders", 
                                              "Mixed Responders", "Invariable Responders"))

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
complete <- complete %>%
  filter(!is.na(class_belong))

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