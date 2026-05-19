library(tidyr)
library(dplyr)
library(ggplot2)

assessment_sd <- c(-0.25,-0.01,0.60,-0.23)
maha_dist <- c(-0.12,0.92,-0.74,-0.19)
robust_pca <- c(-0.26,0.96,-0.57,-0.12)
antonym <- c(-0.04,0.18,-0.12,-0.05)
rt <- c(-0.25,0.06,-0.24,1.26)
longstring <- c(-0.32,-0.53,0.74,0.96)
mode <- c(-0.39,-0.72,1.15,0.82)
profile <- c('Careful', 'Inconsistent, Variable', 'Invariable', 'Slow RT')

# Create dataframe
indices_centred <- data.frame(profile,assessment_sd,maha_dist,robust_pca,antonym,rt,longstring,mode)

# Long format
indices_long <-indices_centred %>%
  pivot_longer(
    cols = -profile,
    names_to = 'index',
    values_to = 'distance')

# Plot 
ggplot(indices_long, 
       aes(x = factor(profile, labels = c('Careful','Inconsistent',
                                          'Invariable','Slow RT')),
           y = distance, fill = factor(index, levels = c('assessment_sd','longstring',
                                           'mode','maha_dist','robust_pca',
                                           'antonym','rt'),
                                       labels = c('Within-Assessment SD','Longstring Count',
                                                                    'Mode Count','Mahalanobis Distance','Robust PCA',
                                                                    'Antonym Violation','Average RT')))) +
  geom_bar(stat = 'identity', position = position_dodge()) +
  labs(x = 'Profile', y = 'Distance from Means (in SDs)',
       fill = 'Careless Responding Index') +
  scale_fill_manual(values = c('azure3', 'cadetblue3', 'deepskyblue4', 'olivedrab', 
                               'palegreen3', 'seagreen1', 'snow4')) +
  theme_minimal(base_size = 14)

