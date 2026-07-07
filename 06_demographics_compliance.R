# This script derives basic demographic summaries for the sample

# Sample descriptives------------
# load stage 2 processed data (because this one has 1 column per person)
data <- readRDS("complete.RDS")

# load stage 1 data for demographics
data_s1 <- read.csv("data/TIER3_WARND_stage1_c1234_trainingset_v2026_02_13.csv", sep = ",")

# Merge the data by participant id
stages <- merge(data, data_s1, by = "external_id")

# Dataframe with only variables of interest
demo <- stages[,c("external_id", "gender",
                  "nationality", "age", "class_belong")]

# Describe basic demographics

summary(demo)
sd(demo$age, na.rm = TRUE)
table(demo$gender)
table(demo$nationality)

# compliance for the affect items for all participants ###------
# Load full data
warnd <- read.csv("data/WARND_stage2_c1234_trainingset_around_30min_v2025_11_10.csv", sep = ";")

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

# That is all!----

