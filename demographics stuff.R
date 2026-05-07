# This script derives basic demographic summaries for the sample

# load stage 2 processed data (because this one has 1 column per person)
data <- readRDS('complete.RDS')

# load stage 1 data for demographics
data_s1 <- read.csv('data/TIER3_WARND_stage1_c1234_trainingset_v2026_02_13.csv', sep = ',')

# Merge the data by participant id
stages <- merge(data, data_s1, by = "external_id")

# Dataframe with only variables of interest
demo <- stages[,c("external_id", "sex", "gender",
                  "nationality", "age")]

# Describe basic demographics

summary(demo)
sd(demo$age, na.rm = TRUE)
table(demo$sex)
table(demo$gender)
table(demo$nationality)

