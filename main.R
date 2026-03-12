# In this file, we can start doing the analysis.
library(ggplot2)

theme_set(theme_bw() +
            theme(panel.border     = element_blank(), 
                  panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(), 
                  axis.line        = element_line(colour = "black")))

df_indices <- readRDS("lpa/df_indices.RDS")
dfa_omega_pp <- readRDS("rel_coef/dfa_omega_pp.rds")

summary(dfa_omega_pp)

ggplot(dfa_omega_pp, aes(x = omega_pa)) + 
  geom_histogram(aes(y = after_stat(density))) +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega[PA]^w),
       y = "Density")

ggplot(dfa_omega_pp, aes(x = omega_na)) + 
  geom_histogram(aes(y = after_stat(density))) +
  geom_density(linewidth = 2) + 
  labs(x = expression(omega["NA"]^w),
       y = "Density")


cor(dfa_omega_pp$omega_pa, dfa_omega_pp$omega_na, use = "pair")

ggplot(dfa_omega_pp, aes(x = omega_pa, y = omega_na)) +
  geom_point(size = 2, shape = 19) +
  geom_abline(linewidth = 2) +
  labs(x = expression(omega["PA"]^w),
       y = expression(omega["NA"]^w)) + 
  ggpubr::stat_cor()

