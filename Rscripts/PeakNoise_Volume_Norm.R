# Peak pup noise, quiet vs loud, normalized to virgin mean per call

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

## pup noisealizations peak amp

pcal_PMP_ratio_nb <-  read_csv("D:/Anesthetized_California_mouse_fathers/output/DataforStatsPMPVMP/PMP_NoiseBurst_HighLow.csv")
table(pcal_PMP_ratio_nb$Group)

pcal_VMP_ratio_nb <-  read_csv("D:/Anesthetized_California_mouse_fathers/output/DataforStatsPMPVMP/VMP_NoiseBurst_HighLow.csv")
table(pcal_VMP_ratio_nb$Group)

pcal_ratio <- 
  bind_rows(pcal_PMP_ratio_nb, pcal_VMP_ratio_nb) %>%
  mutate(Group = factor(if_else(Group == "PMP", "Father", "Virgin"),
                        levels = c("Virgin", "Father")))


# Figure 3E noise burst high and low volume

## Using Linear Mixed Effects Models

# Do the analysis on log peak amplitudes due to known heteroscedasticity. 

# layers
nb_peak_lmer <-
  lmer(log(NormPeakAmp) ~ Layer * volume * Group + Age + (1 | Animal),
       data=pcal_ratio, 
       subset=(Layer != "All"),
       REML=TRUE)
write.csv(anova(nb_peak_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_0_anova.csv")

# AVREC
nb_peak_lay_lmer <-
  lmer(log(NormPeakAmp) ~ volume * Group + Age + (1 + Group | Animal),
       data=pcal_ratio, 
       subset=(Layer == "All"),
       REML=TRUE)
write.csv(anova(nb_peak_lay_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_AVREC_anova.csv")


### `Group` Differences within each and `Layer`

# This computes and tests the `Group` difference interaction at each level of `Layer`.  It indicates whether the difference between peak call power and resting power is significantly different for virgins vs. fathers.

## group-wise per volume
nb_peak_emm <- 
  emmeans(nb_peak_lmer, pairwise ~ Group | volume:Layer) # , lmerTest.limit = 16093)

nb_peak_emm_sum <- summary(nb_peak_emm, by = "volume", adjust = "fdr")
nb_peak_emm_sum$contrasts

nb_peak_ef <- 
  eff_size(nb_peak_emm, sigma=sigma(nb_peak_lmer),
           edf=df.residual(nb_peak_lmer))
nb_peak_ef

write_csv(left_join(as_tibble(nb_peak_emm_sum$contrasts),
                    mutate(as_tibble(nb_peak_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume, Layer),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_0_posthoc_between.csv")

nb_peak_lay_emm <- 
  emmeans(nb_peak_lay_lmer, pairwise ~ Group | volume)
nb_peak_lay_emm$contrasts
summary(nb_peak_lay_emm$contrasts, by=NULL, adjust="fdr")

nb_peak_lay_ef <- 
  eff_size(nb_peak_lay_emm, sigma=sigma(nb_peak_lay_lmer),
           edf=df.residual(nb_peak_lay_lmer))
nb_peak_lay_ef

write_csv(left_join(as_tibble(nb_peak_lay_emm$contrasts),
                    mutate(as_tibble(nb_peak_lay_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_AVREC_posthoc_between.csv")

## volume-wise for fathers
nb_peak_emm <- 
  emmeans(nb_peak_lmer, pairwise ~ volume | Group:Layer) # , lmerTest.limit = 16093)

nb_peak_emm_sum <- summary(nb_peak_emm, by = NULL, adjust = "fdr")
nb_peak_emm_sum$contrasts

nb_peak_ef <- 
  eff_size(nb_peak_emm, sigma=sigma(nb_peak_lmer),
           edf=df.residual(nb_peak_lmer))
nb_peak_ef

write_csv(left_join(as_tibble(nb_peak_emm_sum$contrasts),
                    mutate(as_tibble(nb_peak_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group, Layer),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_0_posthoc_within.csv")

nb_peak_lay_emm <- 
  emmeans(nb_peak_lay_lmer, pairwise ~ volume | Group)
nb_peak_lay_emm$contrasts
summary(nb_peak_lay_emm$contrasts, by=NULL, adjust="fdr")

nb_peak_lay_ef <- 
  eff_size(nb_peak_lay_emm, sigma=sigma(nb_peak_lay_lmer),
           edf=df.residual(nb_peak_lay_lmer))
nb_peak_lay_ef

write_csv(left_join(as_tibble(nb_peak_lay_emm$contrasts),
                    mutate(as_tibble(nb_peak_lay_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_AVREC_posthoc_within.csv")

# Plot layer by layer plus marginal

nb_peak_emm <- 
  emmeans(nb_peak_lmer, specs=c("Layer", "volume", "Group"))

lay_nb_peak_emm <-
  emmeans(nb_peak_lay_lmer, specs=c("volume", "Group")) 

lay_nb_peak_t <- lay_nb_peak_emm %>%
  as_tibble() %>%
  rename(asymp.LCL = "lower.CL",
         asymp.UCL = "upper.CL")

l_all_nb_peak_t <- 
  bind_rows(as_tibble(nb_peak_emm),
            lay_nb_peak_t) %>%
  mutate(Layer = fct_expand(Layer, "AVREC", after=0)) %>%
  replace_na(list(Layer = "AVREC"))

l_all_nb_peak_t %>%
  arrange(Layer, volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

l_all_nb_peak_t %>%
  as_tibble() %>%
  ## filter(Freq != "delta") %>%
  ggplot(aes(x=volume, y=exp(emmean), group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=exp(asymp.LCL), ymax=exp(asymp.UCL)), 
                width=0.5, position=dodge) +
  facet_wrap("Layer") +
  ggtitle("Exponentiated Log (Raw Scale) Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_0.pdf")

# Per Layer

# Layer I
nb_peak_lay_lmer <-
  lmer(log(NormPeakAmp) ~ volume * Group + Age + (1 + Group | Animal),
       data=pcal_ratio, 
       subset=(Layer == "II"),
       REML=TRUE)
write.csv(anova(nb_peak_lay_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_I_anova.csv")

# between
nb_peak_lay_emm <- 
  emmeans(nb_peak_lay_lmer, pairwise ~ Group | volume)
nb_peak_lay_emm$contrasts

nb_peak_lay_ef <- 
  eff_size(nb_peak_lay_emm, sigma=sigma(nb_peak_lay_lmer),
           edf=df.residual(nb_peak_lay_lmer))
nb_peak_lay_ef

write_csv(left_join(as_tibble(nb_peak_lay_emm$contrasts),
                    mutate(as_tibble(nb_peak_lay_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_I_posthoc_between.csv")

# within
nb_peak_lay_emm <- 
  emmeans(nb_peak_lay_lmer, pairwise ~ volume | Group)
nb_peak_lay_emm$contrasts

nb_peak_lay_ef <- 
  eff_size(nb_peak_lay_emm, sigma=sigma(nb_peak_lay_lmer),
           edf=df.residual(nb_peak_lay_lmer))
nb_peak_lay_ef

write_csv(left_join(as_tibble(nb_peak_lay_emm$contrasts),
                    mutate(as_tibble(nb_peak_lay_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_I_posthoc_within.csv")

# plot

lay_nb_peak_emm <-
  emmeans(nb_peak_lay_lmer, specs=c("volume", "Group")) 

lay_nb_peak_t <- lay_nb_peak_emm %>%
  as_tibble() %>%
  rename(asymp.LCL = "lower.CL",
         asymp.UCL = "upper.CL")

lay_nb_peak_t %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

lay_nb_peak_t %>%
  as_tibble() %>%
  ## filter(Freq != "delta") %>%
  ggplot(aes(x=volume, y=exp(emmean), group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=exp(asymp.LCL), ymax=exp(asymp.UCL)), 
                width=0.5, position=dodge) +
  ggtitle("Exponentiated Log (Raw Scale) Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_I.pdf")

# Layer II-IV
nb_peak_lay_lmer <-
  lmer(log(NormPeakAmp) ~ volume * Group + Age + (1 + Group | Animal),
       data=pcal_ratio, 
       subset=(Layer == "IV"),
       REML=TRUE)
write.csv(anova(nb_peak_lay_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_IV_anova.csv")

# between
nb_peak_lay_emm <- 
  emmeans(nb_peak_lay_lmer, pairwise ~ Group | volume)
nb_peak_lay_emm$contrasts

nb_peak_lay_ef <- 
  eff_size(nb_peak_lay_emm, sigma=sigma(nb_peak_lay_lmer),
           edf=df.residual(nb_peak_lay_lmer))
nb_peak_lay_ef

write_csv(left_join(as_tibble(nb_peak_lay_emm$contrasts),
                    mutate(as_tibble(nb_peak_lay_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_IV_posthoc_between.csv")

# within
nb_peak_lay_emm <- 
  emmeans(nb_peak_lay_lmer, pairwise ~ volume | Group)
nb_peak_lay_emm$contrasts

nb_peak_lay_ef <- 
  eff_size(nb_peak_lay_emm, sigma=sigma(nb_peak_lay_lmer),
           edf=df.residual(nb_peak_lay_lmer))
nb_peak_lay_ef

write_csv(left_join(as_tibble(nb_peak_lay_emm$contrasts),
                    mutate(as_tibble(nb_peak_lay_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_IV_posthoc_within.csv")

# plot

lay_nb_peak_emm <-
  emmeans(nb_peak_lay_lmer, specs=c("volume", "Group")) 

lay_nb_peak_t <- lay_nb_peak_emm %>%
  as_tibble() %>%
  rename(asymp.LCL = "lower.CL",
         asymp.UCL = "upper.CL")

lay_nb_peak_t %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

lay_nb_peak_t %>%
  as_tibble() %>%
  ## filter(Freq != "delta") %>%
  ggplot(aes(x=volume, y=exp(emmean), group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=exp(asymp.LCL), ymax=exp(asymp.UCL)), 
                width=0.5, position=dodge) +
  ggtitle("Exponentiated Log (Raw Scale) Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_IV.pdf")

# Layer Va
nb_peak_lay_lmer <-
  lmer(log(NormPeakAmp) ~ volume * Group + Age + (1 + Group | Animal),
       data=pcal_ratio, 
       subset=(Layer == "Va"),
       REML=TRUE)
write.csv(anova(nb_peak_lay_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_Va_anova.csv")

# between
nb_peak_lay_emm <- 
  emmeans(nb_peak_lay_lmer, pairwise ~ Group | volume)
nb_peak_lay_emm$contrasts

nb_peak_lay_ef <- 
  eff_size(nb_peak_lay_emm, sigma=sigma(nb_peak_lay_lmer),
           edf=df.residual(nb_peak_lay_lmer))
nb_peak_lay_ef

write_csv(left_join(as_tibble(nb_peak_lay_emm$contrasts),
                    mutate(as_tibble(nb_peak_lay_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_Va_posthoc_between.csv")

# within
nb_peak_lay_emm <- 
  emmeans(nb_peak_lay_lmer, pairwise ~ volume | Group)
nb_peak_lay_emm$contrasts

nb_peak_lay_ef <- 
  eff_size(nb_peak_lay_emm, sigma=sigma(nb_peak_lay_lmer),
           edf=df.residual(nb_peak_lay_lmer))
nb_peak_lay_ef

write_csv(left_join(as_tibble(nb_peak_lay_emm$contrasts),
                    mutate(as_tibble(nb_peak_lay_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_Va_posthoc_within.csv")

# plot

lay_nb_peak_emm <-
  emmeans(nb_peak_lay_lmer, specs=c("volume", "Group")) 

lay_nb_peak_t <- lay_nb_peak_emm %>%
  as_tibble() %>%
  rename(asymp.LCL = "lower.CL",
         asymp.UCL = "upper.CL")

lay_nb_peak_t %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

lay_nb_peak_t %>%
  as_tibble() %>%
  ## filter(Freq != "delta") %>%
  ggplot(aes(x=volume, y=exp(emmean), group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=exp(asymp.LCL), ymax=exp(asymp.UCL)), 
                width=0.5, position=dodge) +
  ggtitle("Exponentiated Log (Raw Scale) Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_Va.pdf")

# Layer Vb
nb_peak_lay_lmer <-
  lmer(log(NormPeakAmp) ~ volume * Group + Age + (1 + Group | Animal),
       data=pcal_ratio, 
       subset=(Layer == "Vb"),
       REML=TRUE)
write.csv(anova(nb_peak_lay_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_Vb_anova.csv")

# between
nb_peak_lay_emm <- 
  emmeans(nb_peak_lay_lmer, pairwise ~ Group | volume)
nb_peak_lay_emm$contrasts

nb_peak_lay_ef <- 
  eff_size(nb_peak_lay_emm, sigma=sigma(nb_peak_lay_lmer),
           edf=df.residual(nb_peak_lay_lmer))
nb_peak_lay_ef

write_csv(left_join(as_tibble(nb_peak_lay_emm$contrasts),
                    mutate(as_tibble(nb_peak_lay_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_Vb_posthoc_between.csv")

# within
nb_peak_lay_emm <- 
  emmeans(nb_peak_lay_lmer, pairwise ~ volume | Group)
nb_peak_lay_emm$contrasts

nb_peak_lay_ef <- 
  eff_size(nb_peak_lay_emm, sigma=sigma(nb_peak_lay_lmer),
           edf=df.residual(nb_peak_lay_lmer))
nb_peak_lay_ef

write_csv(left_join(as_tibble(nb_peak_lay_emm$contrasts),
                    mutate(as_tibble(nb_peak_lay_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_Vb_posthoc_within.csv")

# plot

lay_nb_peak_emm <-
  emmeans(nb_peak_lay_lmer, specs=c("volume", "Group")) 

lay_nb_peak_t <- lay_nb_peak_emm %>%
  as_tibble() %>%
  rename(asymp.LCL = "lower.CL",
         asymp.UCL = "upper.CL")

lay_nb_peak_t %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

lay_nb_peak_t %>%
  as_tibble() %>%
  ## filter(Freq != "delta") %>%
  ggplot(aes(x=volume, y=exp(emmean), group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=exp(asymp.LCL), ymax=exp(asymp.UCL)), 
                width=0.5, position=dodge) +
  ggtitle("Exponentiated Log (Raw Scale) Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_Vb.pdf")

# Layer VI
nb_peak_lay_lmer <-
  lmer(log(NormPeakAmp) ~ volume * Group + Age + (1 + Group | Animal),
       data=pcal_ratio, 
       subset=(Layer == "VI"),
       REML=TRUE)
write.csv(anova(nb_peak_lay_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_VI_anova.csv")

# between
nb_peak_lay_emm <- 
  emmeans(nb_peak_lay_lmer, pairwise ~ Group | volume)
nb_peak_lay_emm$contrasts

nb_peak_lay_ef <- 
  eff_size(nb_peak_lay_emm, sigma=sigma(nb_peak_lay_lmer),
           edf=df.residual(nb_peak_lay_lmer))
nb_peak_lay_ef

write_csv(left_join(as_tibble(nb_peak_lay_emm$contrasts),
                    mutate(as_tibble(nb_peak_lay_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, volume),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_VI_posthoc_between.csv")

# within
nb_peak_lay_emm <- 
  emmeans(nb_peak_lay_lmer, pairwise ~ volume | Group)
nb_peak_lay_emm$contrasts

nb_peak_lay_ef <- 
  eff_size(nb_peak_lay_emm, sigma=sigma(nb_peak_lay_lmer),
           edf=df.residual(nb_peak_lay_lmer))
nb_peak_lay_ef

write_csv(left_join(as_tibble(nb_peak_lay_emm$contrasts),
                    mutate(as_tibble(nb_peak_lay_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Group),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_VI_posthoc_within.csv")

# plot

lay_nb_peak_emm <-
  emmeans(nb_peak_lay_lmer, specs=c("volume", "Group")) 

lay_nb_peak_t <- lay_nb_peak_emm %>%
  as_tibble() %>%
  rename(asymp.LCL = "lower.CL",
         asymp.UCL = "upper.CL")

lay_nb_peak_t %>%
  arrange(volume, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

lay_nb_peak_t %>%
  as_tibble() %>%
  ## filter(Freq != "delta") %>%
  ggplot(aes(x=volume, y=exp(emmean), group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=exp(asymp.LCL), ymax=exp(asymp.UCL)), 
                width=0.5, position=dodge) +
  ggtitle("Exponentiated Log (Raw Scale) Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/normpeak_noise_volume_VI.pdf")

