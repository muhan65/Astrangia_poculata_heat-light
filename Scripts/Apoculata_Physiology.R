#Astrangia poculata heat & light: Analyses of physiological traits
#This script was used to analyze physiological traits, including baseline spectroscopic comparison
#by Mu-Han Chen December 2026
#Note: In this script: Apo = white corals, Sym = brown corals, State = Phenotype
#Statistics: for every trait
#(1) full model ~ State*Heat*Light + (1|Genet) + (1|Tank), with Tukey pairwise comparisons for Heat, Light and State
#(2) White and Brown analysed separately: ~ Treatment + (1|Genet) + (1|Tank), with Tukey pairwise comparisons and letters


data <- read.csv("../Data/Metadata_Astrangia_Clean_May1.csv")

library(dplyr)
library(ggplot2)
library(lmerTest)  
library(multcomp)
library(performance)
library(MuMIn)
library(scales)
library(pavo)
library(gridExtra)
library(writexl)
library(tidyverse)
library(ordinal)
library(car)
library(emmeans)


#format the data frame
data$Stat_treat <- sub("_.*", "", data$Sample_ID)
data$Stat_treat = as.factor(data$Stat_treat)
data$Genet = as.factor(data$Genet)
data$Tank = as.factor(data$Tank)
data$State = factor(data$State, 
                    levels = c("Apo", "Sym"),
                    labels = c("White", "Brown"))
data$Light = factor(data$Light, 
                    levels = c("Dark", "Control", "High_Light"),
                    labels = c("Dark", "Control", "High"))
data$Treatment = factor(data$Treatment,
                        levels = c("NL_C", "CL_C","HL_C",
                                   "NL_H", "CL_H", "HL_H"))
data$Heat = as.factor(data$Heat)

#----------Functions to remove outliers based on IQR method----------
detect_outlier <- function(x) {
  Quantile1 <- quantile(x, probs=.25)
  Quantile3 <- quantile(x, probs=.75)
  IQR = Quantile3-Quantile1
  x > Quantile3 + (IQR*1.5) | x < Quantile1 - (IQR*1.5)
}
remove_outlier <- function(dataframe,
                           columns=names(dataframe)) {
  for (col in columns) {
    dataframe <- dataframe[!detect_outlier(dataframe[[col]]), ]
  }
  print("Remove outliers")
  print(dataframe)
}


#----------Symbiont density----------
Sym.den <- data %>%
  mutate(Sym_cell_per_area = (Sym_density*Total_Slurry)/(Surface_area*0.01)) %>% #change surface area from mm^2 to cm^2
  na.omit(Sym.den) #remove NA/NaN

Sym.den_IQR <- remove_outlier(Sym.den, 'Sym_cell_per_area')
Sym.den.W <- Sym.den_IQR %>% filter(State=="White")
Sym.den.B <- Sym.den_IQR %>% filter(State=="Brown")

fig_Sym.den <- ggplot(Sym.den_IQR, aes(x = Light, y = Sym_cell_per_area, fill = interaction(Heat, Light), color = interaction(Heat, Light))) +
  geom_boxplot(alpha = 0.6, outlier.colour = NA, linewidth = 1, position = position_dodge(width = 0.8)) +
  geom_point(aes(shape = State), size = 3, stroke = 1, position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  facet_wrap(~ State) +
  ylab(expression(Symbiont~Density~(cells/cm^2))) +
  xlab("Light Treatment") +
  scale_color_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_fill_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_shape_manual(values = c("White" = 1, "Brown" = 19)) +
  scale_y_continuous(labels = scientific_format()) +
  theme_classic() +
  theme(
    plot.title = element_blank(),
    axis.ticks = element_line(linewidth = 1),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    legend.position = "none",
    strip.background = element_rect(color = "black", fill = NA, linewidth = 1),
    strip.text = element_text(size = 14, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid = element_line(color = "gray90")
  )
fig_Sym.den
ggsave("../Figures/Symbiont Density.svg", fig_Sym.den, width = 7, height = 4.68, units = "in", device = "svg")

#statistics 
lm_Sym.den <- lmer(Sym_cell_per_area ~ State*Heat*Light + (1|Genet) + (1|Tank), data = Sym.den_IQR)
anova(lm_Sym.den, type = 3)
pairs(emmeans(lm_Sym.den, ~ Heat),  adjust = "tukey")
pairs(emmeans(lm_Sym.den, ~ Light), adjust = "tukey")
pairs(emmeans(lm_Sym.den, ~ State), adjust = "tukey")

lm_Sym.den.W_treat <- lmer(Sym_cell_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Sym.den.W)
summary(lm_Sym.den.W_treat)
emm_Sym.den.W <- emmeans(lm_Sym.den.W_treat, ~ Treatment)
pairs(emm_Sym.den.W, adjust = "tukey")
cld(emm_Sym.den.W, adjust = "tukey", Letters = letters)

lm_Sym.den.B_treat <- lmer(Sym_cell_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Sym.den.B)
summary(lm_Sym.den.B_treat)
emm_Sym.den.B <- emmeans(lm_Sym.den.B_treat, ~ Treatment)
pairs(emm_Sym.den.B, adjust = "tukey")
cld(emm_Sym.den.B, adjust = "tukey", Letters = letters)


#----------Chlorophyll a----------
Sym_chl <- Sym.den %>%
  mutate(Chla_per_area = ((Chl_a*5)/(Surface_area*0.01))) %>% #extrapolated to symbiont slurry volume (5 mL) #change surface area from mm^2 to cm^2
  mutate(Chlc2_per_area = ((Chl_c2*5)/(Surface_area*0.01))) %>%
  mutate(Chla_per_cell = Chla_per_area/Sym_cell_per_area) %>%
  mutate(Chlc2_per_cell = Chlc2_per_area/Sym_cell_per_area) %>%
  na.omit(Sym_chl) 

Chla_IQR <- remove_outlier(Sym_chl,'Chla_per_area')
Chla.cell_IQR <- remove_outlier(Sym_chl,'Chla_per_cell')
Chla.W <- Chla_IQR %>% filter(State == "White")
Chla.B <- Chla_IQR %>% filter(State == "Brown")
Chla.cell.W <- Chla.cell_IQR %>% filter(State == "White")
Chla.cell.B <- Chla.cell_IQR %>% filter(State == "Brown")

fig_Chla <- ggplot(Chla_IQR, aes(x = Light, y = Chla_per_area, fill = interaction(Heat, Light), color = interaction(Heat, Light))) +
  geom_boxplot(alpha = 0.6, outlier.colour = NA, linewidth = 1, position = position_dodge(width = 0.8)) +
  geom_point(aes(shape = State), size = 3, stroke = 1, position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  facet_wrap(~ State) +
  ylab(expression(Chlorophyll~a~(μg/cm^2))) +
  xlab("Light Treatment") +
  scale_color_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_fill_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_shape_manual(values = c("White" = 1, "Brown" = 19)) +
  theme_classic() +
  theme(
    plot.title = element_blank(),
    axis.ticks = element_line(linewidth = 1),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    legend.position = "none",
    strip.background = element_rect(color = "black", fill = NA, linewidth = 1),
    strip.text = element_text(size = 14, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid = element_line(color = "gray90")
  )
fig_Chla
ggsave("../Figures/Chla.svg", fig_Chla, width = 7, height = 4.68, units = "in", device = "svg")

#statistics 
lm_Chla <- lmer(Chla_per_area ~ State*Heat*Light + (1|Genet) + (1|Tank), data = Chla_IQR)
anova(lm_Chla, type = 3)
pairs(emmeans(lm_Chla, ~ Heat),  adjust = "tukey")
pairs(emmeans(lm_Chla, ~ Light), adjust = "tukey")
pairs(emmeans(lm_Chla, ~ State), adjust = "tukey")

lm_Chla.W_treat <- lmer(Chla_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Chla.W)
summary(lm_Chla.W_treat)
emm_Chla.W <- emmeans(lm_Chla.W_treat, ~ Treatment)
pairs(emm_Chla.W, adjust = "tukey")
cld(emm_Chla.W, adjust = "tukey", Letters = letters)

lm_Chla.B_treat <- lmer(Chla_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Chla.B)
summary(lm_Chla.B_treat)
emm_Chla.B <- emmeans(lm_Chla.B_treat, ~ Treatment)
pairs(emm_Chla.B, adjust = "tukey")
cld(emm_Chla.B, adjust = "tukey", Letters = letters)


#----------Chlorophyll c2----------
Chlc2_IQR <- remove_outlier(Sym_chl,'Chlc2_per_area')
Chlc2.cell_IQR <- remove_outlier(Sym_chl,'Chlc2_per_cell')
Chlc2.W <- Chlc2_IQR %>% filter(State == "White")
Chlc2.B <- Chlc2_IQR %>% filter(State == "Brown")
Chlc2.cell.W <- Chlc2.cell_IQR %>% filter(State == "White")
Chlc2.cell.B <- Chlc2.cell_IQR %>% filter(State == "Brown")

fig_Chlc2 <- ggplot(Chlc2_IQR, aes(x = Light, y = Chlc2_per_area, fill = interaction(Heat, Light), color = interaction(Heat, Light))) +
  geom_boxplot(alpha = 0.6, outlier.colour = NA, linewidth = 1, position = position_dodge(width = 0.8)) +
  geom_point(aes(shape = State), size = 3, stroke = 1, position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  facet_wrap(~ State) +
  ylab(expression(Chlorophyll~c2~(μg/cm^2))) +
  xlab("Light Treatment") +
  scale_color_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_fill_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_shape_manual(values = c("White" = 1, "Brown" = 19)) +
  theme_classic() +
  theme(
    plot.title = element_blank(),
    axis.ticks = element_line(linewidth = 1),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    legend.position = "none",
    strip.background = element_rect(color = "black", fill = NA, linewidth = 1),
    strip.text = element_text(size = 14, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid = element_line(color = "gray90")
  )
fig_Chlc2
ggsave("../Figures/Chlc2.svg", fig_Chlc2, width = 7, height = 4.68, units = "in", device = "svg")

#statistics 
lm_Chlc2 <- lmer(Chlc2_per_area ~ State*Heat*Light + (1|Genet) + (1|Tank), data = Chlc2_IQR)
pairs(emmeans(lm_Chlc2, ~ Heat),  adjust = "tukey")
pairs(emmeans(lm_Chlc2, ~ Light), adjust = "tukey")
pairs(emmeans(lm_Chlc2, ~ State), adjust = "tukey")

lm_Chlc2.W_treat <- lmer(Chlc2_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Chlc2.W)
summary(lm_Chlc2.W_treat)
emm_Chlc2.W <- emmeans(lm_Chlc2.W_treat, ~ Treatment)
pairs(emm_Chlc2.W, adjust = "tukey")
cld(emm_Chlc2.W, adjust = "tukey", Letters = letters)

lm_Chlc2.B_treat <- lmer(Chlc2_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Chlc2.B)
summary(lm_Chlc2.B_treat)
emm_Chlc2.B <- emmeans(lm_Chlc2.B_treat, ~ Treatment)
pairs(emm_Chlc2.B, adjust = "tukey")
cld(emm_Chlc2.B, adjust = "tukey", Letters = letters)


#----------Host carbohydrate----------
Carb <- data %>%
  mutate(Sym_cell_per_area = (Sym_density*Total_Slurry)/(Surface_area*0.01)) %>% #change surface area from mm^2 to cm^2
  mutate(Carb_host_per_area = ((Carb_host*Total_Slurry)/(Surface_area*0.01))) %>%  #change surface area from mm^2 to cm^2
  mutate(Carb_sym_per_area = ((Carb_sym*Total_Slurry)/(Surface_area*0.01))) %>%  #change surface area from mm^2 to cm^2
  na.omit() #remove NA/NaN
Carb_host_IQR <- remove_outlier(Carb,'Carb_host_per_area')
Carb_host.W <- Carb_host_IQR %>% filter(State == "White")
Carb_host.B <- Carb_host_IQR %>% filter(State == "Brown")

fig_Carb_host <- ggplot(Carb_host_IQR, aes(x = Light, y = Carb_host_per_area, fill = interaction(Heat, Light), color = interaction(Heat, Light))) +
  geom_boxplot(alpha = 0.6, outlier.colour = NA, linewidth = 1, position = position_dodge(width = 0.8)) +
  geom_point(aes(shape = State), size = 3, stroke = 1, position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  facet_wrap(~ State) +
  ylab(expression(Host~Carbohydrate~(μg/cm^2))) +
  xlab("Light Treatment") +
  scale_color_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_fill_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_shape_manual(values = c("White" = 1, "Brown" = 19)) +
  theme_classic() +
  theme(
    plot.title = element_blank(),
    axis.ticks = element_line(linewidth = 1),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    legend.position = "none",
    strip.background = element_rect(color = "black", fill = NA, linewidth = 1),
    strip.text = element_text(size = 14, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid = element_line(color = "gray90")
  )
fig_Carb_host
ggsave("../Figures/Carb_host.svg", fig_Carb_host, width = 7, height = 4.68, units = "in", device = "svg")

#statistics 
lm_Carb_host <- lmer(Carb_host_per_area ~ State*Heat*Light + (1|Genet) + (1|Tank), data = Carb_host_IQR)
anova(lm_Carb_host, type = 3)
pairs(emmeans(lm_Carb_host, ~ Heat),  adjust = "tukey")
pairs(emmeans(lm_Carb_host, ~ Light), adjust = "tukey")
pairs(emmeans(lm_Carb_host, ~ State), adjust = "tukey")

lm_Carb_host.W_treat <- lmer(Carb_host_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Carb_host.W)
summary(lm_Carb_host.W_treat)
emm_Carb_host.W <- emmeans(lm_Carb_host.W_treat, ~ Treatment)
pairs(emm_Carb_host.W, adjust = "tukey")
cld(emm_Carb_host.W, adjust = "tukey", Letters = letters)

lm_Carb_host.B_treat <- lmer(Carb_host_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Carb_host.B)
summary(lm_Carb_host.B_treat)
emm_Carb_host.B <- emmeans(lm_Carb_host.B_treat, ~ Treatment)
pairs(emm_Carb_host.B, adjust = "tukey")
cld(emm_Carb_host.B, adjust = "tukey", Letters = letters)


#----------Symbiont carbohydrate----------
Carb_sym_IQR <- remove_outlier(Carb,'Carb_sym_per_area')
Carb_sym.W <- Carb_sym_IQR %>% filter(State == "White")
Carb_sym.B <- Carb_sym_IQR %>% filter(State == "Brown")

fig_Carb_sym <- ggplot(Carb_sym_IQR, aes(x = Light, y = Carb_sym_per_area, fill = interaction(Heat, Light), color = interaction(Heat, Light))) +
  geom_boxplot(alpha = 0.6, outlier.colour = NA, linewidth = 1, position = position_dodge(width = 0.8)) +
  geom_point(aes(shape = State), size = 3, stroke = 1, position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  facet_wrap(~ State) +
  ylab(expression(Symbiont~Carbohydrate~(μg/cm^2))) +
  xlab("Light Treatment") +
  scale_color_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_fill_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_shape_manual(values = c("White" = 1, "Brown" = 19)) +
  theme_classic() +
  theme(
    plot.title = element_blank(),
    axis.ticks = element_line(linewidth = 1),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    legend.position = "none",
    strip.background = element_rect(color = "black", fill = NA, linewidth = 1),
    strip.text = element_text(size = 14, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid = element_line(color = "gray90")
  )
fig_Carb_sym
ggsave("../Figures/Carb_symbiont.svg", fig_Carb_sym, width = 7, height = 4.68, units = "in", device = "svg")

#statistics 
lm_Carb_sym <- lmer(Carb_sym_per_area ~ State*Heat*Light + (1|Genet) + (1|Tank), data = Carb_sym_IQR)
anova(lm_Carb_sym, type = 3)
pairs(emmeans(lm_Carb_sym, ~ Heat | Light), adjust = "tukey")
pairs(emmeans(lm_Carb_sym, ~ Heat),  adjust = "tukey")
pairs(emmeans(lm_Carb_sym, ~ Light), adjust = "tukey")
pairs(emmeans(lm_Carb_sym, ~ State), adjust = "tukey")

lm_Carb_sym.W_treat <- lmer(Carb_sym_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Carb_sym.W)
summary(lm_Carb_sym.W_treat)
emm_Carb_sym.W <- emmeans(lm_Carb_sym.W_treat, ~ Treatment)
pairs(emm_Carb_sym.W, adjust = "tukey")
cld(emm_Carb_sym.W, adjust = "tukey", Letters = letters)

lm_Carb_sym.B_treat <- lmer(Carb_sym_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Carb_sym.B)
summary(lm_Carb_sym.B_treat)
emm_Carb_sym.B <- emmeans(lm_Carb_sym.B_treat, ~ Treatment)
pairs(emm_Carb_sym.B, adjust = "tukey")
cld(emm_Carb_sym.B, adjust = "tukey", Letters = letters)


#----------Host protein----------
Protein <- data %>%
  mutate(Sym_cell_per_area = (Sym_density*Total_Slurry)/(Surface_area*0.01)) %>% #change surface area from mm^2 to cm^2
  mutate(Protein_host_per_area = (((Protein_host/0.08)*Total_Slurry)/(Surface_area*0.01))) %>% #dilution=0.08;change surface area from mm^2 to cm^2
  mutate(Protein_sym_per_area = (((Protein_sym/0.08)*Total_Slurry)/(Surface_area*0.01))) %>% #dilution=0.08;change surface area from mm^2 to cm^2
  na.omit(Protein) #remove NA/NaN

Protein_host_IQR <- remove_outlier(Protein,'Protein_host_per_area')
Protein_host.W <- Protein_host_IQR %>% filter(State == "White")
Protein_host.B <- Protein_host_IQR %>% filter(State == "Brown")

fig_Protein_host <- ggplot(Protein_host_IQR, aes(x = Light, y = Protein_host_per_area, fill = interaction(Heat, Light), color = interaction(Heat, Light))) +
  geom_boxplot(alpha = 0.6, outlier.colour = NA, linewidth = 1, position = position_dodge(width = 0.8)) +
  geom_point(aes(shape = State), size = 3, stroke = 1, position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  facet_wrap(~ State) +
  ylab(expression(Host~Protein~(μg/cm^2))) +
  xlab("Light Treatment") +
  scale_color_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_fill_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_shape_manual(values = c("White" = 1, "Brown" = 19)) +
  theme_classic() +
  theme(
    plot.title = element_blank(),
    axis.ticks = element_line(linewidth = 1),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    legend.position = "none",
    strip.background = element_rect(color = "black", fill = NA, linewidth = 1),
    strip.text = element_text(size = 14, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid = element_line(color = "gray90")
  )
fig_Protein_host
ggsave("../Figures/Protein_host.svg", fig_Protein_host, width = 7, height = 4.68, units = "in", device = "svg")

#statistics 
lm_Protein_host <- lmer(Protein_host_per_area ~ State*Heat*Light + (1|Genet) + (1|Tank), data = Protein_host_IQR)
pairs(emmeans(lm_Protein_host, ~ Heat),  adjust = "tukey")
pairs(emmeans(lm_Protein_host, ~ Light), adjust = "tukey")
pairs(emmeans(lm_Protein_host, ~ State), adjust = "tukey")

lm_Protein_host.W_treat <- lmer(Protein_host_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Protein_host.W)
summary(lm_Protein_host.W_treat)
emm_Protein_host.W <- emmeans(lm_Protein_host.W_treat, ~ Treatment)
pairs(emm_Protein_host.W, adjust = "tukey")
cld(emm_Protein_host.W, adjust = "tukey", Letters = letters)

lm_Protein_host.B_treat <- lmer(Protein_host_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Protein_host.B)
summary(lm_Protein_host.B_treat)
emm_Protein_host.B <- emmeans(lm_Protein_host.B_treat, ~ Treatment)
pairs(emm_Protein_host.B, adjust = "tukey")
cld(emm_Protein_host.B, adjust = "tukey", Letters = letters)


#----------Symbiont protein----------
Protein_sym_IQR <- remove_outlier(Protein,'Protein_sym_per_area')
Protein_sym.W <- Protein_sym_IQR %>% filter(State == "White")
Protein_sym.B <- Protein_sym_IQR %>% filter(State == "Brown")

fig_Protein_symbiont <- ggplot(Protein_sym_IQR, aes(x = Light, y = Protein_sym_per_area, fill = interaction(Heat, Light), color = interaction(Heat, Light))) +
  geom_boxplot(alpha = 0.6, outlier.colour = NA, linewidth = 1, position = position_dodge(width = 0.8)) +
  geom_point(aes(shape = State), size = 3, stroke = 1, position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  facet_wrap(~ State) +
  ylab(expression(Symbiont~Protein~(μg/cm^2))) +
  xlab("Light Treatment") +
  scale_color_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_fill_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_shape_manual(values = c("White" = 1, "Brown" = 19)) +
  theme_classic() +
  theme(
    plot.title = element_blank(),
    axis.ticks = element_line(linewidth = 1),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    legend.position = "none",
    strip.background = element_rect(color = "black", fill = NA, linewidth = 1),
    strip.text = element_text(size = 14, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid = element_line(color = "gray90")
  )
fig_Protein_symbiont
ggsave("../Figures/Protein_symbiont.svg", fig_Protein_symbiont, width = 7, height = 4.68, units = "in", device = "svg")

#statistics 
lm_Protein_sym <- lmer(Protein_sym_per_area ~ State*Heat*Light + (1|Genet) + (1|Tank), data = Protein_sym_IQR)
pairs(emmeans(lm_Protein_sym, ~ Heat),  adjust = "tukey")
pairs(emmeans(lm_Protein_sym, ~ Light), adjust = "tukey")
pairs(emmeans(lm_Protein_sym, ~ State), adjust = "tukey")

lm_Protein_sym.W_treat <- lmer(Protein_sym_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Protein_sym.W)
summary(lm_Protein_sym.W_treat)
emm_Protein_sym.W <- emmeans(lm_Protein_sym.W_treat, ~ Treatment)
pairs(emm_Protein_sym.W, adjust = "tukey")
cld(emm_Protein_sym.W, adjust = "tukey", Letters = letters)

lm_Protein_sym.B_treat <- lmer(Protein_sym_per_area ~ Treatment + (1|Genet) + (1|Tank), data = Protein_sym.B)
summary(lm_Protein_sym.B_treat)
emm_Protein_sym.B <- emmeans(lm_Protein_sym.B_treat, ~ Treatment)
pairs(emm_Protein_sym.B, adjust = "tukey")
cld(emm_Protein_sym.B, adjust = "tukey", Letters = letters)


#----------Photochemical efficiency----------
PAM <- data%>%
  mutate(PAM_change=(PAM_d13-PAM_d6)/PAM_d6) %>%
  filter_all(all_vars(!is.infinite(.)))
PAM_IQR <- remove_outlier(PAM,'PAM_d13')
PAM.W <- PAM_IQR %>% filter(State=="White")
PAM.B <- PAM_IQR %>% filter(State=="Brown")

fig_PAM_d13 <- ggplot(PAM_IQR, aes(x = Light, y = PAM_d13, fill = interaction(Heat, Light), color = interaction(Heat, Light))) +
  geom_boxplot(alpha = 0.6, outlier.colour = NA, linewidth = 1, position = position_dodge(width = 0.8)) +
  geom_point(aes(shape = State), size = 3, stroke = 1, position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  facet_wrap(~ State) +
  ylab("Photochemical Efficiency on Day 13 (Fv/Fm)") +
  xlab("Light Treatment") +
  scale_color_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_fill_manual(values = c(
    "Control.Control" = "royalblue",
    "Control.High" = "steelblue1",
    "Control.Dark" = "navy",
    "Heat.Control" = "palevioletred1",
    "Heat.High" = "rosybrown1",
    "Heat.Dark" = "deeppink4")) +
  scale_shape_manual(values = c("White" = 1, "Brown" = 19)) +
  theme_classic() +
  theme(
    plot.title = element_blank(),
    axis.ticks = element_line(linewidth = 1),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    legend.position = "none",
    strip.background = element_rect(color = "black", fill = NA, linewidth = 1),
    strip.text = element_text(size = 14, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid = element_line(color = "gray90")
  )
fig_PAM_d13
ggsave("../Figures/PAM_d13.svg", fig_PAM_d13, width = 7, height = 4.68, units = "in", device = "svg")

#statistics 
lm_PAM <- lmer(PAM_d13 ~ State*Heat*Light + (1|Genet) + (1|Tank), data = PAM_IQR)
anova(lm_PAM, type = 3)
pairs(emmeans(lm_PAM, ~ Light | State), adjust = "tukey")
pairs(emmeans(lm_PAM, ~ Heat),  adjust = "tukey")
pairs(emmeans(lm_PAM, ~ Light), adjust = "tukey")
pairs(emmeans(lm_PAM, ~ State), adjust = "tukey")

lm_PAM.W_treat <- lmer(PAM_d13 ~ Treatment + (1|Genet) + (1|Tank), data = PAM.W)
summary(lm_PAM.W_treat)
emm_PAM.W <- emmeans(lm_PAM.W_treat, ~ Treatment)
pairs(emm_PAM.W, adjust = "tukey")
cld(emm_PAM.W, adjust = "tukey", Letters = letters)

lm_PAM.B_treat <- lmer(PAM_d13 ~ Treatment + (1|Genet) + (1|Tank), data = PAM.B)
summary(lm_PAM.B_treat)
emm_PAM.B <- emmeans(lm_PAM.B_treat, ~ Treatment)
pairs(emm_PAM.B, adjust = "tukey")
cld(emm_PAM.B, adjust = "tukey", Letters = letters)


#----------Feeding behavior----------
Feeding <- data %>%
  dplyr::select(Sample_ID, Genet, Tank, State, Treatment, Light, Heat,
                Feeding_d2, Feeding_d6, Feeding_d9, Feeding_d13) %>%
  tidyr::pivot_longer(cols = starts_with("Feeding_d"), names_to = "Day", values_to = "Feeding") %>%
  dplyr::mutate(Day = dplyr::case_when(
    Day == "Feeding_d2" ~ "2",
    Day == "Feeding_d6" ~ "6",
    Day == "Feeding_d9" ~ "9",
    Day == "Feeding_d13" ~ "13"),
    Day = factor(Day, levels = c("2", "6", "9", "13")),
    Feeding = as.numeric(as.character(Feeding)),
    Treatment = factor(Treatment,
                       levels = c("NL_C", "CL_C", "HL_C", "NL_H", "CL_H", "HL_H")),
    Heat = factor(Heat, levels = c("Control", "Heat"))
  )

fig_Feeding <- ggplot(Feeding, aes(x = Day, y = Feeding, color = Treatment, group = Treatment,shape = State)) +
  geom_jitter(width = 0.12, height = 0.08, size = 2.5, alpha = 0.8, stroke=1) +
  stat_summary(fun = median, geom = "line", linewidth = 0.8) +
  facet_grid(State ~ Heat) +
  scale_color_manual(name = "Treatment",
                     limits = c("NL_C", "CL_C", "HL_C", "NL_H", "CL_H", "HL_H"),
                     values = c("navy","royalblue","steelblue1","deeppink4","palevioletred1","rosybrown1"),
                     labels = c("Control Temp, Dark", "Control Temp, Control Light", "Control Temp, High Light",
                                "Heated, Dark", "Heated, Control Light", "Heated, High Light")) +
  scale_y_continuous(breaks = 1:5) +
  scale_shape_manual(values = c("White" = 1, "Brown" = 19))+
  labs(x = "Day", y = "Feeding behavior score", color = "Treatment") +
  guides(
    color = "none",
    shape = "none"
  )+
  theme_classic() +
  theme(
    plot.title = element_blank(),
    axis.ticks = element_line(linewidth = 1),
    axis.text.x = element_text(size = 11, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.position = "right",
    strip.background = element_rect(color = "black", fill = NA, linewidth = 1),
    strip.text = element_text(size = 14, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid = element_line(color = "gray90")
  )
fig_Feeding
ggsave("../Figures/Feeding.svg", fig_Feeding, width = 7, height = 4.68, units = "in", device = "svg")

#statistics 
# Feeding score is ordinal, so clmm is used instead of lmer; Day is included as a covariate
Feeding$Feeding <- as.factor(Feeding$Feeding)
Feeding$Treatment <- factor(Feeding$Treatment,
                            levels = c("NL_C", "CL_C", "HL_C", "NL_H", "CL_H", "HL_H"))

lm_Feeding <- clmm(Feeding ~ Day + State*Heat*Light + (1|Genet) + (1|Tank), data = Feeding)
anova(lm_Feeding, type = 3)
pairs(emmeans(lm_Feeding, ~ Heat),  adjust = "tukey")
pairs(emmeans(lm_Feeding, ~ Light), adjust = "tukey")
pairs(emmeans(lm_Feeding, ~ State), adjust = "tukey")

Feeding.W <- Feeding %>% filter(State == "White") %>% droplevels()
lm_Feeding.W_treat <- clmm(Feeding ~ Day + Treatment + (1|Genet) + (1|Tank), data = Feeding.W)
summary(lm_Feeding.W_treat)
emm_Feeding.W <- emmeans(lm_Feeding.W_treat, ~ Treatment)
pairs(emm_Feeding.W, adjust = "tukey")
cld(emm_Feeding.W, adjust = "tukey", Letters = letters)

Feeding.B <- Feeding %>% filter(State == "Brown") %>% droplevels()
lm_Feeding.B_treat <- clmm(Feeding ~ Day + Treatment + (1|Genet) + (1|Tank), data = Feeding.B)
summary(lm_Feeding.B_treat)
emm_Feeding.B <- emmeans(lm_Feeding.B_treat, ~ Treatment)
pairs(emm_Feeding.B, adjust = "tukey")
cld(emm_Feeding.B, adjust = "tukey", Letters = letters)


#----------Baseline spectroscopic traits----------
Astrangia_symbiotic <- read.csv("../Data/Astrangia_sym_spectro.csv")
Astrangia_Aposymbiotic <- read.csv("../Data/Astrangia_apo_spectro.csv")
dim(Astrangia_symbiotic); summary(Astrangia_symbiotic); head(Astrangia_symbiotic)#Get data information 
dim(Astrangia_Aposymbiotic); summary(Astrangia_Aposymbiotic); head(Astrangia_Aposymbiotic)#Get data information 

#'Data frames must be converted to rspec objects to use in further pavo functions. Wavelenght range needs to be selected for data analysis. The wavelenght range 400-750nm is selected because it is the spectral range of solar radiation that photosynthetic organisms, such as corals, are able to use in the process of photosynthesis.NOTE: The  exact values of the selected wavelenght range must be introduced in the lim argument.
#Convert data frames to rspec objects with specific wl range
Astrangia_symbiotic <-as.rspec(Astrangia_symbiotic,whichwl = 1,interp = FALSE,lim = c(450,750)); 
Astrangia_Aposymbiotic <-as.rspec(Astrangia_Aposymbiotic,whichwl = 1,interp = FALSE,lim = c(450,750))
is.rspec(Astrangia_symbiotic); is.rspec(Astrangia_Aposymbiotic) #Corroborate if data frames are rspec objects


##----------Reflectance----------
#'Reflectance data obtained from spectrophotometer requires further processing before analysis. Processing involves quality control and averaging data.
#'Values between 725 and 750 nm can be used as “quality control” for reflectance spectra. Deviation from 100% of reflectance in the range between 725 and 750 nm highlights the amount of uncontrolled residual scattering of this determination. For a reflectance spectrum to be accepted as correct, the amount of residual scattering must be lower than 20% (Reflectance range between 725-750 nm must be higher than 80%). To visualize and corroborate this condition it is suggested to plot the spectra. Note: reflectance spectrum with more than 20% of residual scattering should not be considered. 
par(mfrow=c(1,2))#Format plot
par(mar=c(4,4,2,2))#Format plot margins
plot(Astrangia_symbiotic,ylab="Reflectance (R)",main="Astrangia symbiotic (R)", ylim=c(0,100)); 
plot(Astrangia_Aposymbiotic,ylab="Reflectance (R)",main="Astrangia aposymbiotic (R)", ylim=c(0,100)) #Plot reflectance spectra

#Averaging spectra
par(mfrow = c(1, 1), cex.axis = 1.4, cex.lab = 1.6, family = "sans", font.lab = 2, mar = c(5.5, 5.5, 2, 2))
aggplot(Astrangia_symbiotic, FUN.center = mean, FUN.error = function(x) sd(x), lcol = "tan4", shadecol = "tan4", xlab = "Wavelength (nm)", ylab = "Reflectance (R)", ylim = c(0, 100), lwd = 2.5)
par(new = TRUE)
aggplot(Astrangia_Aposymbiotic, FUN.center = mean, FUN.error = function(x) sd(x), lcol = "wheat2", shadecol = "wheat3", xlab = "Wavelength (nm)", ylab = "Reflectance (R)", ylim = c(0, 100), lwd = 2.5)


##----------Absorptance----------
#'Estimated absorbance spectra according to Shibata (1969) and Enriquez et al (2005) can be calculated from reflectance data as D=log (1/R). Absorbance along the wavelenght range of 720 − 750 nm reflects primarily the amount of light losses through scattering. Subtracting absorbance at 750 nm to the whole spectrum allows the correction for residual scattering and non-pigmented absorption. In other words, at 750 nm there is no absorption from photosynthetic tissue. Data frame conversion to rspec object allows to efficiently perform perform mathematical operations to the whole spectra for data corrections.
D_Astrangia_symbiotic<-Astrangia_symbiotic; D_Astrangia_symbiotic[,2:6]<-(log10(1/(Astrangia_symbiotic/100)[,2:6]))#Calculate absorbance D=log(1/R)
D_Astrangia_Aposymbiotic<-Astrangia_Aposymbiotic; D_Astrangia_Aposymbiotic[,2:6]<-(log10(1/(Astrangia_Aposymbiotic/100)[,2:6]))#Calculate absorbance D=log(1/R)

par(mfrow = c(1, 1), cex.axis = 1.0, cex.lab = 1.2, family = "sans", font.lab = 2, mar = c(5.5, 5.5, 2, 2))
aggplot(D_Astrangia_symbiotic, FUN.center = mean, FUN.error = function(x) sd(x), lcol = "tan4", shadecol = "tan4", xlab = "Wavelength (nm)", ylab = "log(1/R)", ylim = c(0, 1.3), lwd = 2.5)
par(new = TRUE)
aggplot(D_Astrangia_Aposymbiotic, FUN.center = mean, FUN.error = function(x) sd(x), lcol = "wheat2", shadecol = "wheat3", xlab = "Wavelength (nm)", ylab = "log(1/R)", ylim = c(0, 1.3), lwd = 2.5)

#'Physicists developed the term absorptance (A) to denote the fraction of incident light absorbed by a particular surface. For physiological purposes, absorptance describes the relative amount of solar energy that has the potential to be used in photosynthesis for organic carbon fixation. Absorptance (A) can be derived from transmitted (T) and reflected (R) light measurements, as: A=1-T-R. For organisms with an skeleton, which transmits an insignificant fraction of light (for corals with skeleton thickness >3 mm; see Enríquez et al 2005), absorptance can be calculated as the average value of: A=1-R.
A_Astrangia_symbiotic<-Astrangia_symbiotic; A_Astrangia_symbiotic[,2:6]<-(100-(Astrangia_symbiotic)[,2:6])#Calculate absorbance A=1-R
A_Astrangia_Aposymbiotic<-Astrangia_Aposymbiotic; A_Astrangia_Aposymbiotic[,2:6]<-(100-(Astrangia_Aposymbiotic)[,2:6])#Calculate absorbance A=1-R

par(mfrow = c(1, 1), cex.axis = 1.4, cex.lab = 1.6, family = "sans", font.lab = 2, mar = c(5.5, 5.5, 2, 2))
aggplot(A_Astrangia_symbiotic, FUN.center = mean, FUN.error = function(x) sd(x), lcol = "tan4", shadecol = "tan4", xlab = "Wavelength (nm)", ylab = "Absorptance (x100)", ylim = c(0, 100), lwd = 2.5)
par(new = TRUE)
aggplot(A_Astrangia_Aposymbiotic, FUN.center = mean,FUN.error = function(x) sd(x), lcol = "wheat2", shadecol = "wheat3",xlab = "Wavelength (nm)", ylab = "Absorptance (x100)", ylim = c(0, 100), lwd = 2.5)

#Average absorptance
write_xlsx(A_Astrangia_symbiotic, "../Data/A_Astrangia_symbiotic.xlsx")
write_xlsx(A_Astrangia_Aposymbiotic, "../Data/A_Astrangia_Aposymbiotic.xlsx")