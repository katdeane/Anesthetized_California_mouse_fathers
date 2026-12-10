# ITPC noise, quiet vs loud, normalized to virgin mean per call

library(afex)
library(gt)
library(qvalue)
library(knitr)
library(kableExtra)
library(car)
library(tidyverse)
library(gridExtra)
library(scales)
library(readxl)
library(psych)
library(lme4)
library(lmerTest)
library(emmeans)
library(performance)
library(RColorBrewer)
library(here)

mar.tab <- function(t) {
  m <- matrix(t)
  dim(m) <- dim(t)
  dimnames(m) <- dimnames(t)
  m <- rbind(m, colSums(m))
  m <- cbind(m, rowSums(m))
  dimnames(m)[[1]][nrow(m)] <- "Total"
  dimnames(m)[[2]][ncol(m)] <- "Total"
  names(dimnames(m)) <- names(dimnames(t))
  return(m)
}

pct.mar.tab <- function(t, d=1) {
  m <- matrix(t)
  dim(m) <- dim(t)
  dimnames(m) <- dimnames(t)
  names(dimnames(m)) <- names(dimnames(t))
  m <- round(100*prop.table(m, d))
  return(m)
}

kable.tab <- function(t, ...) {
  h <- c(1, ncol(t))
  names(h) <- names(dimnames(t))
  kable(t, format="latex", booktab=TRUE, ...)  %>%
    add_header_above(h)
}

dodge <- position_dodge(width=0.9)


# Introduction

# This is the statistical script handling all of the loud vs quiet data, where responses to the 5 loudest and quietest calls (determined by rms) are pooled and normalized to the pooled quietest calls. Similarly, responses the loud and quiet noise are normalized to the quiet noise. The same comparison is made across inter-trial phase coherence averages across frequency band.


# Get Data

## noise itpc means

pcal_PMP_itpc_nb <-  read_csv("D:/Anesthetized_California_mouse_fathers/output/DataforStatsPMPVMP/PMP_ITPC_NoiseBurst_HighLow.csv")

pcal_VMP_itpc_nb <-  read_csv("D:/Anesthetized_California_mouse_fathers/output/DataforStatsPMPVMP/VMP_ITPC_NoiseBurst_HighLow.csv")

pcal_itpc_nb <- 
  bind_rows(pcal_PMP_itpc_nb, pcal_VMP_itpc_nb) %>%
  mutate(Group = factor(if_else(Group == "PMP", "Fathers", "Virgins"),
                        levels=c("Virgins", "Fathers")))

# mutate rows longer
pcal_itpc_nb_norm <- pcal_itpc_nb %>%
  pivot_longer(cols = c(Theta_norm, Alpha_norm, Beta_norm, GammaLow_norm, GammaHigh_norm), names_to="Freq", values_to="NormPower") %>%
  mutate(Freq = factor(Freq,
                       levels=c("Theta_norm", "Alpha_norm",
                                "Beta_norm", "GammaLow_norm", "GammaHigh_norm")))

pcal_itpc_nb_mean <- pcal_itpc_nb %>%
  pivot_longer(cols = c(Theta_mean, Alpha_mean, Beta_mean, GammaLow_mean, GammaHigh_mean), names_to="Freq", values_to="MeanPower") %>%
  mutate(Freq = factor(Freq,
                       levels=c("Theta_mean", "Alpha_mean",
                                "Beta_mean", "GammaLow_mean", "GammaHigh_mean")))


# remove extra columns and bind back together
drop_cols <- c("Theta_mean", "Theta_pool","Alpha_mean","Alpha_pool","Beta_mean","Beta_pool",
               "GammaLow_mean","GammaLow_pool","GammaHigh_mean","GammaHigh_pool")
pcal_itpc_nb_norm <- pcal_itpc_nb_norm[, setdiff(names(pcal_itpc_nb_norm), drop_cols)]

pcal_itpc_nb <-
  bind_cols(pcal_itpc_nb_norm, select(pcal_itpc_nb_mean, MeanPower))


# Figure 5E Noise ITPC high and low volume

## Using Linear Mixed Effects Models

# ITPC is based on phase and does not need to be log-normalized (homoscedasticity is already achieved)

# full 
nb_itpc_lmer <-
  lmer(NormPower ~ Layer * volume * Freq * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_0_anova.csv")

### `Group` Differences within each and `Layer`/'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume:Layer:Freq) # , lmerTest.limit = 16093)

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume, Layer, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_0_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group:Layer:Freq) # , lmerTest.limit = 16093)

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group, Layer, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_0_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("Layer", "volume", "Group", "Freq"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(Layer, volume, Freq, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  facet_grid(Freq ~ Layer) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_0.png")

# LAYER I
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Freq * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "II"),
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume:Freq) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group:Freq) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group", "Freq"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Freq, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  facet_wrap("Freq") +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I.png")

# LAYER I THETA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "II" & Freq == "Theta_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_TH_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_TH_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_TH_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_TH.png")

# LAYER I ALPHA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "II" & Freq == "Alpha_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_AL_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_AL_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_AL_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_AL.png")

# LAYER I BETA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "II" & Freq == "Beta_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_BE_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_BE_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_BE_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_BE.png")

# LAYER I LOW GAMMA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "II" & Freq == "GammaLow_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_GL_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_GL_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_GL_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_GL.png")

# LAYER I High GAMMA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "II" & Freq == "GammaHigh_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_GH_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_GH_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_GH_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_I_GH.png")


# LAYER II-IV
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Freq * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "IV"),
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume:Freq) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group:Freq) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group", "Freq"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Freq, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  facet_wrap("Freq") +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV.png")

# LAYER I THETA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "IV" & Freq == "Theta_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_TH_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_TH_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_TH_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_TH.png")

# LAYER I ALPHA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "IV" & Freq == "Alpha_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_AL_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_AL_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_AL_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_AL.png")

# LAYER I BETA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "IV" & Freq == "Beta_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_BE_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_BE_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_BE_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_BE.png")

# LAYER I LOW GAMMA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "IV" & Freq == "GammaLow_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_GL_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_GL_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_GL_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_GL.png")

# LAYER I High GAMMA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "IV" & Freq == "GammaHigh_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_GH_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_GH_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_GH_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_IV_GH.png")

# LAYER Va
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Freq * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "Va"),
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume:Freq) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group:Freq) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group", "Freq"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Freq, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  facet_wrap("Freq") +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va.png")

# LAYER I THETA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "Va" & Freq == "Theta_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_TH_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_TH_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_TH_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_TH.png")

# LAYER I ALPHA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "Va" & Freq == "Alpha_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_AL_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_AL_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_AL_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_AL.png")

# LAYER I BETA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "Va" & Freq == "Beta_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_BE_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_BE_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_BE_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_BE.png")

# LAYER I LOW GAMMA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "Va" & Freq == "GammaLow_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_GL_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_GL_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_GL_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_GL.png")

# LAYER I High GAMMA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "Va" & Freq == "GammaHigh_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_GH_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_GH_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_GH_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Va_GH.png")


# LAYER Vb
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Freq * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "Vb"),
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume:Freq) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group:Freq) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group", "Freq"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Freq, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  facet_wrap("Freq") +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb.png")

# LAYER I THETA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "Vb" & Freq == "Theta_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_TH_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_TH_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_TH_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_TH.png")

# LAYER I ALPHA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "Vb" & Freq == "Alpha_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_AL_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_AL_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_AL_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_AL.png")

# LAYER I BETA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "Vb" & Freq == "Beta_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_BE_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_BE_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_BE_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_BE.png")

# LAYER I LOW GAMMA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "Vb" & Freq == "GammaLow_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_GL_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_GL_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_GL_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_GL.png")

# LAYER I High GAMMA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "Vb" & Freq == "GammaHigh_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_GH_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_GH_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_GH_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_Vb_GH.png")


# LAYER VI
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Freq * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "VI"),
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume:Freq) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group:Freq) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group", "Freq"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Freq, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  facet_wrap("Freq") +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI.png")

# LAYER I THETA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "VI" & Freq == "Theta_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_TH_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_TH_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_TH_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_TH.png")

# LAYER I ALPHA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "VI" & Freq == "Alpha_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_AL_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_AL_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_AL_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_AL.png")

# LAYER I BETA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "VI" & Freq == "Beta_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_BE_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_BE_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_BE_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_BE.png")

# LAYER I LOW GAMMA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "VI" & Freq == "GammaLow_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_GL_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_GL_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_GL_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_GL.png")

# LAYER I High GAMMA
nb_itpc_lmer <-
  lmer(NormPower ~ volume * Group + Age + (1 | Animal),
       data=pcal_itpc_nb, 
       subset=(Layer == "VI" & Freq == "GammaHigh_norm"), 
       REML=TRUE)
write.csv(anova(nb_itpc_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_GH_anova.csv")

### `Group` Differences within each and 'Freq'/'volume'

## group-wise per volume
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ Group | volume) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = "volume", adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_GH_posthoc_between.csv")

## volume-wise for fathers
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, pairwise ~ volume | Group) 

nb_itpc_emm_sum <- summary(nb_itpc_emm, by = NULL, adjust = "fdr")
nb_itpc_emm_sum$contrasts

nb_itpc_ef <- 
  eff_size(nb_itpc_emm, sigma=sigma(nb_itpc_lmer),
           edf=df.residual(nb_itpc_lmer))
nb_itpc_ef

write_csv(left_join(as_tibble(nb_itpc_emm_sum$contrasts),
                    mutate(as_tibble(nb_itpc_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_GH_posthoc_within.csv")

# Plot 
nb_itpc_emm <- 
  emmeans(nb_itpc_lmer, specs=c("volume", "Group"))

nb_itpc_emm %>%
  as_tibble() %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

nb_itpc_emm %>%
  as_tibble() %>%
  ggplot(aes(x=volume, y=emmean, group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=lower.CL, ymax=upper.CL), 
                width=0.5, position=dodge) +
  ggtitle("Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normitpc_noise_volume_VI_GH.png")