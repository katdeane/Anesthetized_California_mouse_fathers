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

# Get Data 

pcal_PMP_peak_pc <-  read_csv("D:/Anesthetized_California_mouse_fathers/output/DataforStatsPMPVMP/PMP_PupCall_SingleTrialPeaks.csv")

pcal_VMP_peak_pc <-  read_csv("D:/Anesthetized_California_mouse_fathers/output/DataforStatsPMPVMP/VMP_PupCall_SingleTrialPeaks.csv")

pcal2_peak_pc <- 
  bind_rows(pcal_PMP_peak_pc, pcal_VMP_peak_pc) %>%
  mutate(Group = factor(if_else(Group == "PMP", "Fathers", "Virgins"),
                        levels=c("Virgins", "Fathers")),
         Call = ordered(OrderofCall))
pcal_peak_pc <- pcal2_peak_pc

pcal_PMP_peak_ct <-
  read_csv("D:/Anesthetized_California_mouse_fathers/output/DataforStatsPMPVMP/PMP_5HzClickTrain_SingleTrialPeaks.csv")

pcal_VMP_peak_ct <-
  read_csv("D:/Anesthetized_California_mouse_fathers/output/DataforStatsPMPVMP/VMP_5HzClickTrain_SingleTrialPeaks.csv")

pcal_peak_ct <- 
  bind_rows(pcal_PMP_peak_ct, pcal_VMP_peak_ct) %>%
  mutate(Group = factor(if_else(Group == "PMP", "Fathers", "Virgins"),
                        levels=c("Virgins", "Fathers")),
         Click = ordered(OrderofClick))

pcal_PMP_peak_nb <-
  read_csv("D:/Anesthetized_California_mouse_fathers/output/DataforStatsPMPVMP/PMP_NoiseBurst_SingleTrialPeaks.csv")

pcal_VMP_peak_nb <-
  read_csv("D:/Anesthetized_California_mouse_fathers/output/DataforStatsPMPVMP/VMP_NoiseBurst_SingleTrialPeaks.csv")

pcal_peak_nb <- 
  bind_rows(pcal_PMP_peak_nb, pcal_VMP_peak_nb) %>%
  mutate(Group = factor(if_else(Group == "PMP", "Fathers", "Virgins"),
                        levels=c("Virgins", "Fathers")),
         dB = ordered(dB))

# Figure 2E 

## Using Linear Mixed Effects Models

# Do the analysis on log peak amplitudes due to known heteroscedasticity. 

pc_peak_lmer <-
  lmer(log(PeakAmp) ~ Layer * Call * Group + Age + (1 | Animal), 
       data=pcal_peak_pc, 
       subset=(Layer != "All" & Call %in% c(1, 18, 30, 44, 60)),
       REML=TRUE)
icc(pc_peak_lmer)
write.csv(anova(pc_peak_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/peak_voc_anova.csv")

pc_peak_avrec_emm <- 
  emmeans(pc_peak_lmer, pairwise ~ Group | Call:Layer)
pc_peak_avrec_emm$contrasts
contr_fdr <- summary(pc_peak_avrec_emm$contrasts, by="Call", adjust="fdr")

pc_peak_avrec_ef <- 
  eff_size(pc_peak_avrec_emm, sigma=sigma(pc_peak_lmer),
           edf=df.residual(pc_peak_lmer))
pc_peak_avrec_ef

write_csv(left_join(as_tibble(contr_fdr),
                    mutate(as_tibble(pc_peak_avrec_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Call,Layer),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/peak_voc_posthoc.csv")

### Illustrate Why Age & Group are problematic

avg_dat <- pcal_peak_pc %>%
  filter(Layer == "All") %>%
  summarise(meanPeak = mean(PeakAmp, na.rm = TRUE),
            .by=c("Group", "Animal", "Age")) %>%
  mutate(zAge = scale(Age), zGroup = scale(as.numeric(Group)))

ggplot(avg_dat, aes(x=Group, y=Age)) +
  geom_boxplot(outlier.shape = NA, width=.5) +
  geom_jitter(width=.1, alpha = .5)
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/age-and-group.pdf")

agelist <- unique(pcal_peak_pc[9])
grouplist <- c(1,1,1,1,1,1,1,1,2,2,2,2,2,2)
print(cor(grouplist,agelist))
write.csv(cor(grouplist,agelist),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/age-and-group.csv")

# AVREC
pc_peak_avrec_lmer <-
  lmer(log(PeakAmp) ~ Call * Group + Age + (1 | Animal),
       data=pcal_peak_pc, 
       subset=(Layer == "All" & Call %in% c(1, 18, 30, 44, 60)),
       REML=TRUE)

pc_peak_avrec_emm <- 
  emmeans(pc_peak_avrec_lmer, pairwise ~ Group | Call)
pc_peak_avrec_emm$contrasts
contr_fdr <- summary(pc_peak_avrec_emm$contrasts, by=NULL, adjust="fdr")

pc_peak_avrec_ef <- 
  eff_size(pc_peak_avrec_emm, sigma=sigma(pc_peak_avrec_lmer),
           edf=df.residual(pc_peak_avrec_lmer))
pc_peak_avrec_ef

write_csv(left_join(as_tibble(contr_fdr),
                    mutate(as_tibble(pc_peak_avrec_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Call),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/peak_voc_AVREC_posthoc.csv")


## Plot layer by layer plus marginal

pc_peak_emm <- 
  emmeans(pc_peak_lmer, specs=c("Layer", "Call", "Group"))

l_marg_pc_peak_emm <-
  emmeans(pc_peak_avrec_lmer, specs=c("Call", "Group"))

pc_peak_t <- 
  bind_rows(as_tibble(pc_peak_emm),
            as_tibble(l_marg_pc_peak_emm)) %>%
  mutate(Layer = fct_expand(Layer, "AVREC", after=0)) %>%
  replace_na(list(Layer = "AVREC"))

pc_peak_t %>%
  arrange(Layer, Call, Group) %>%
  ## rename(`exp(emmean)` = response) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

pc_peak_t %>%
  as_tibble() %>%
  ## filter(Freq != "delta") %>%
  ggplot(aes(x=Call, y=exp(emmean), group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=exp(asymp.LCL), ymax=exp(asymp.UCL)), 
                width=0.5, position=dodge) +
  facet_wrap("Layer") +
  ggtitle("Exponentiated Log (Raw Scale) Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/peak_voc.pdf")

# Figure 2F

## Using Linear Mixed Effects Models

# Do the analysis on log peak amplitudes due to known heteroscedasticity. 

ct_peak_lmer <-
  lmer(log(PeakAmp) ~ Layer * Click * Group + Age + (1 | Animal),
       data=pcal_peak_ct, 
       subset=(Layer != "All" & Click %in% c(1, 5, 10)),
       REML=TRUE)
icc(ct_peak_lmer)
write.csv(anova(ct_peak_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/peak_click_anova.csv")

## `Group` Differences within each `Click` and `Layer`

ct_peak_emm <- 
  emmeans(ct_peak_lmer, pairwise ~ Group | Click:Layer)
ct_peak_emm$contrasts
contr_fdr <- summary(ct_peak_emm$contrasts, by=NULL, adjust="fdr")


ct_peak_ef <- 
  eff_size(ct_peak_emm, sigma=sigma(ct_peak_lmer),
           edf=df.residual(ct_peak_lmer))
ct_peak_ef

write_csv(left_join(as_tibble(contr_fdr),
                    mutate(as_tibble(ct_peak_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Click, Layer),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/peak_click_posthocs.csv")

## AVREC

ct_peak_avrec_lmer <-
  lmer(log(PeakAmp) ~ Click * Group + Age + (1 | Animal),
       data=pcal_peak_ct, 
       subset=(Layer == "All" & Click %in% c(1, 5, 10)),
       REML=TRUE)
icc(ct_peak_avrec_lmer)

ct_peak_avrec_emm <- 
  emmeans(ct_peak_avrec_lmer, pairwise ~ Group | Click)
ct_peak_avrec_emm$contrasts
contr_fdr <- summary(ct_peak_avrec_emm$contrasts, by=NULL, adjust="fdr")

ct_peak_avrec_ef <- 
  eff_size(ct_peak_avrec_emm, sigma=sigma(ct_peak_avrec_lmer),
           edf=df.residual(ct_peak_avrec_lmer))
ct_peak_avrec_ef

write_csv(left_join(as_tibble(contr_fdr),
                    mutate(as_tibble(ct_peak_avrec_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Click),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/peak_click_AVREC_posthocs.csv")

# Plot layer by layer plus marginal

ct_peak_emm <- 
  emmeans(ct_peak_lmer, specs=c("Layer", "Click", "Group"))

l_marg_ct_peak_emm <-
  emmeans(ct_peak_avrec_lmer, specs=c("Click", "Group")) 

l_marg_ct_peak_t <- l_marg_ct_peak_emm %>%
  as_tibble() %>%
  rename(asymp.LCL = "lower.CL",
         asymp.UCL = "upper.CL")

ct_peak_t <- 
  bind_rows(as_tibble(ct_peak_emm),
            l_marg_ct_peak_t) %>%
  mutate(Layer = fct_expand(Layer, "AVREC", after=0)) %>%
  replace_na(list(Layer = "AVREC"))

ct_peak_t %>%
  arrange(Layer, Click, Group) %>%
  mutate(`exp(emmean)` = exp(emmean)) %>%
  kable(digits=4, booktabs=TRUE, longtable=TRUE,
        caption="Means and 95\\% CIs to use for figures") %>%
  kable_styling(full_width=FALSE)

ct_peak_t %>%
  as_tibble() %>%
  ## filter(Freq != "delta") %>%
  ggplot(aes(x=Click, y=exp(emmean), group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position=dodge) +
  geom_errorbar(aes(ymin=exp(asymp.LCL), ymax=exp(asymp.UCL)), 
                width=0.5, position=dodge) +
  facet_wrap("Layer") +
  ggtitle("Exponentiated Log (Raw Scale) Power Values (95% CIs)")
ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/peak_click.pdf")


# No Figure, just stats out

## Using Linear Mixed Effects Models

# Do the analysis on log peak amplitudes due to known heteroscedasticity. 

nb_peak_lmer <-
  lmer(log(PeakAmp) ~ Layer * dB * Group + Age + (1 | Animal),
       data=pcal_peak_nb, 
       subset=(Layer != "All" & dB %in% c(20, 50)),
       REML=TRUE)
icc(nb_peak_lmer)
write.csv(anova(nb_peak_lmer),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/peak_noise_anova.csv")

## `Group` Differences within each `dB` and `Layer`

nb_peak_emm <- 
  emmeans(nb_peak_lmer, pairwise ~ Group | dB:Layer)
nb_peak_emm$contrasts
contr_fdr <- summary(nb_peak_emm$contrasts, by=NULL, adjust="fdr")


nb_peak_ef <- 
  eff_size(nb_peak_emm, sigma=sigma(nb_peak_lmer),
           edf=df.residual(nb_peak_lmer))
nb_peak_ef

write_csv(left_join(as_tibble(contr_fdr),
                    mutate(as_tibble(nb_peak_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, dB, Layer),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/peak_noise_posthocs.csv")

## AVREC

nb_peak_avrec_lmer <-
  lmer(log(PeakAmp) ~ dB * Group + Age + (1 | Animal),
       data=pcal_peak_nb, 
       subset=(Layer == "All" & dB %in% c(20, 50)),
       REML=TRUE)
icc(nb_peak_avrec_lmer)

nb_peak_avrec_emm <- 
  emmeans(nb_peak_avrec_lmer, pairwise ~ Group | dB)
nb_peak_avrec_emm$contrasts
contr_fdr <- summary(nb_peak_avrec_emm$contrasts, by=NULL, adjust="fdr")

nb_peak_avrec_ef <- 
  eff_size(nb_peak_avrec_emm, sigma=sigma(nb_peak_avrec_lmer),
           edf=df.residual(nb_peak_avrec_lmer))
nb_peak_avrec_ef

write_csv(left_join(as_tibble(contr_fdr),
                    mutate(as_tibble(nb_peak_avrec_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, dB),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/peak_noise_AVREC_posthocs.csv")

