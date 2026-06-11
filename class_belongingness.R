# This file extracts Level-2 class belongingness per person 

# Load LatentGold model 2 output 
ml_lpa <- read.table('lpa/Model4.txt', header = TRUE, sep = "", dec = ".")

# Load final dataset
final <- readRDS('cr_rel.RDS')

# Only keep the class belonginess per person
class_belong <-tapply(ml_lpa$Modal, ml_lpa$external_id, mean)
# to data frame 
class_pp <- data.frame(names(class_belong), class_belong)
# Change id column name to match other dataframes
colnames(class_pp)[1] <- 'external_id'

# Merge with the dataset, keep all participants
full <- merge(final, class_pp, by = 'external_id', all = TRUE)

# Save complete file
saveRDS(full, 'complete.RDS')

# See how many belong to which class
table(full$class_belong)
#  1   2   3   4 
# 371 287 235 214


