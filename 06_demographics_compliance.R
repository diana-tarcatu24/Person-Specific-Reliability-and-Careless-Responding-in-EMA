# This script derives basic demographic summaries for the sample

# Load package
library(dplyr)

# Sample descriptives------------
warnd <- read.csv("data/WARND_stage2_c1234_trainingset_around_30min_v2025_11_10.csv", sep = ",")

# Select only IDs, each one row
data <- warnd %>%
  distinct(external_id)

# load stage 1 data for demographics
data_s1 <- read.csv("data/TIER3_WARND_stage1_c1234_trainingset_v2026_02_13.csv", sep = ",")

# Merge the data by participant id
stages <- merge(data, data_s1, by = "external_id")

# Dataframe with only variables of interest
demo <- stages[,c("external_id", "gender",
                  "nationality", "age")]

# Describe basic demographics

summary(demo)
sd(demo$age, na.rm = TRUE)
table(demo$gender)
table(demo$nationality)

# compliance for the affect items for all participants ###------

warnd <- warnd |> 
  filter(!is.na(counter))

# Select only relevant affect items
affect_items <- c("sad_d", "stressed_d", 
                  "overwhelm_d", "nervous_d", "ruminate_d", 
                  "irritable_d", "cheerful_d", 
                  "motivated_d", "relaxed_d")

warnd_ema <- warnd[, c("external_id", affect_items)]

# Remove rows with complete missingness for the used (affect) items
warnd_ema <- warnd_ema |>
  filter(!if_all(all_of(affect_items), is.na))

# Compute compliance

compliance_ema  <- esmpack::calc.nomiss(external_id, external_id, warnd_ema)

# Inspect compliance 
table(compliance_ema)

summary(compliance_ema)
# New compliance:
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 1.0    96.0   190.0   177.8   258.0   338.0 

# That is all!----

