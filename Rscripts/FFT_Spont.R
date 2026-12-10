# adapted from Michael A Erickson
# to account for heteroscadasicity, log(power) in lmer and then plot exp(emmeans)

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

# Load Data

spont_fft <- read_csv("D:/Anesthetized_California_mouse_fathers/output/DataforStatsPMPVMP/VMPvPMP_AB_Spontaneous_FFTData.csv")

# assign frequency columns an umbrella tag

spont_fft_l <- spont_fft %>%
  pivot_longer(delta:highgam, names_to="Freq", values_to="Power") %>%
  mutate(Freq = factor(Freq,
                       levels=c("delta", "theta", "alpha",
                                "beta", "lowgam", "highgam")))

## Multi-level ANOVA with log power values on SPONTANEOUS data
# all layers 
l_all_spont <-
  lmer(log(Power) ~ Layer * Freq * Group + Age + (1 | Subject), spont_fft_l,
       subset=(Freq != "delta"),
       REML=TRUE)
write.csv(anova(l_all_spont),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/fftspont_0_anova.csv")

# bar plots 
emm_4plot <- emmeans(l_all_spont, specs=c("Layer", "Freq", "Group"))
emm_4plot %>%
  as_tibble() %>%
  ggplot(aes(x=Freq, y=exp(emmean), group=Group, color=Group, fill=Group)) +
  geom_bar(stat="identity", position="dodge") +
  geom_errorbar(aes(ymin=asymp.LCL, ymax=exp(asymp.UCL)), width=0.9, position="dodge")  + 
  facet_wrap("Layer")

ggsave("D:/Anesthetized_California_mouse_fathers/output/StatsOut/fftspont_0.pdf")


## layer I
l_all_spont <-
  lmer(log(Power) ~ Freq * Group + Age + (1 | Subject), spont_fft_l,
       subset=(Layer == "II" & Freq != "delta"),
       REML=TRUE)
write.csv(anova(l_all_spont),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/fftspont_I_anova.csv")

# post hoc contrasts 
l_spont_emm <- emmeans(l_all_spont, pairwise ~ Group | Freq)
contr_fdr <- summary(l_spont_emm$contrasts, by = NULL, adjust = "fdr")
# effect size
l_spont_ef <-
  eff_size(l_spont_emm, sigma=sigma(l_all_spont),
           edf=df.residual(l_all_spont))
write_csv(left_join(as_tibble(contr_fdr),
                    mutate(as_tibble(l_spont_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/fftspont_I_emmeans.csv")

## layer IV
l_all_spont <-
  lmer(log(Power) ~ Freq * Group + Age + (1 | Subject), spont_fft_l,
       subset=(Layer == "IV" & Freq != "delta"),
       REML=TRUE)
write.csv(anova(l_all_spont),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/fftspont_IV_anova.csv")

# post hoc contrasts 
l_spont_emm <- emmeans(l_all_spont, pairwise ~ Group | Freq)
contr_fdr <- summary(l_spont_emm$contrasts, by = NULL, adjust = "fdr")
# effect size
l_spont_ef <-
  eff_size(l_spont_emm, sigma=sigma(l_all_spont),
           edf=df.residual(l_all_spont))
write_csv(left_join(as_tibble(contr_fdr),
                    mutate(as_tibble(l_spont_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/fftspont_IV_emmeans.csv")

## layer Va
l_all_spont <-
  lmer(log(Power) ~ Freq * Group + Age + (1 | Subject), spont_fft_l,
       subset=(Layer == "Va" & Freq != "delta"),
       REML=TRUE)
write.csv(anova(l_all_spont),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/fftspont_Va_anova.csv")

# post hoc contrasts 
l_spont_emm <- emmeans(l_all_spont, pairwise ~ Group | Freq)
contr_fdr <- summary(l_spont_emm$contrasts, by = NULL, adjust = "fdr")
# effect size
l_spont_ef <-
  eff_size(l_spont_emm, sigma=sigma(l_all_spont),
           edf=df.residual(l_all_spont))
write_csv(left_join(as_tibble(contr_fdr),
                    mutate(as_tibble(l_spont_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/fftspont_Va_emmeans.csv")

## layer Vb
l_all_spont <-
  lmer(log(Power) ~ Freq * Group + Age + (1 | Subject), spont_fft_l,
       subset=(Layer == "Vb" & Freq != "delta"),
       REML=TRUE)
write.csv(anova(l_all_spont),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/fftspont_Vb_anova.csv")

# post hoc contrasts 
l_spont_emm <- emmeans(l_all_spont, pairwise ~ Group | Freq)
contr_fdr <- summary(l_spont_emm$contrasts, by = NULL, adjust = "fdr")
# effect size
l_spont_ef <-
  eff_size(l_spont_emm, sigma=sigma(l_all_spont),
           edf=df.residual(l_all_spont))
write_csv(left_join(as_tibble(contr_fdr),
                    mutate(as_tibble(l_spont_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/fftspont_Vb_emmeans.csv")

## layer VI
l_all_spont <-
  lmer(log(Power) ~ Freq * Group + Age + (1 | Subject), spont_fft_l,
       subset=(Layer == "VI" & Freq != "delta"),
       REML=TRUE)
write.csv(anova(l_all_spont),"D:/Anesthetized_California_mouse_fathers/output/StatsOut/fftspont_VI_anova.csv")

# post hoc contrasts 
l_spont_emm <- emmeans(l_all_spont, pairwise ~ Group | Freq)
contr_fdr <- summary(l_spont_emm$contrasts, by = NULL, adjust = "fdr")
# effect size
l_spont_ef <-
  eff_size(l_spont_emm, sigma=sigma(l_all_spont),
           edf=df.residual(l_all_spont))
write_csv(left_join(as_tibble(contr_fdr),
                    mutate(as_tibble(l_spont_ef),
                           contrast = str_remove_all(contrast, '[()]')),
                    by = join_by(contrast, Freq),
                    suffix=c(".contr", ".eff_size")),
          "D:/Anesthetized_California_mouse_fathers/output/StatsOut/fftspont_VI_emmeans.csv")


