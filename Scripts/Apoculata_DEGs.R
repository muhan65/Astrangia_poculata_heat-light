#Astrangia poculata heat & light: differentially expressed genes (DEGs)
#This script was used to extract DEGs for downstream analyses
#by Mu-Han Chen December 2026
#Note: In this script: Apo = white corals, Sym = brown corals, State = Phenotype

load("dds_baseline.RData")
load("dds.RData")

library(DESeq2)

#----------Main effects----------
#State baseline 
res_baseline <- results(dds_host.baseline, contrast=c("State", "Sym", "Apo"))
head(res_baseline)
summary(res_baseline)
#LFC > 0 (up)       : 7, 0.035%
#LFC < 0 (down)     : 2, 0.0099%

#State main effect
res_state <- results(dds_host, contrast=c("State", "Sym", "Apo"))
summary(res_state)
#LFC > 0 (up)       : 80, 0.28%
#LFC < 0 (down)     : 156, 0.56%

#Heat main effect
res_heat <- results (dds_host, contrast=c("Heat", "Heat", "Control"))
summary(res_heat)
#LFC > 0 (up)       : 2667, 9.5%
#LFC < 0 (down)     : 2731, 9.7%

res_high.light <- results (dds_host, contrast=c("Light", "High_Light", "Control"))
summary(res_high.light)
#LFC > 0 (up)       : 629, 2.2%
#LFC < 0 (down)     : 764, 2.7%

res_dark <- results (dds_host, contrast=c("Light", "Dark", "Control"))
summary(res_dark)
#LFC > 0 (up)       : 589, 2.1%
#LFC < 0 (down)     : 346, 1.2%


#----------Interactive effects----------
#State x Heat
resultsNames(dds.SxH)
#[1] "Intercept"                   "State_Sym_vs_Apo"           
#[3] "Heat_Heat_vs_Control"        "Light_Dark_vs_Control"      
#[5] "Light_High_Light_vs_Control" "StateSym.HeatHeat"  

res_SxH <- results(dds.SxH, name = "StateSym.HeatHeat")
summary(res_SxH)
#LFC > 0 (up)       : 0, 0%
#LFC < 0 (down)     : 0, 0%

res_Apo_heat <- results(dds.SxH, name = "Heat_Heat_vs_Control")
summary(res_Apo_heat)
res_Sym_heat <- results(dds.SxH, contrast = list(c("Heat_Heat_vs_Control", "StateSym.HeatHeat")))
summary(res_Sym_heat)

#State x Light
resultsNames(dds.SxL)
#[1] "Intercept"                   "State_Sym_vs_Apo"           
#[3] "Heat_Heat_vs_Control"        "Light_Dark_vs_Control"      
#[5] "Light_High_Light_vs_Control" "StateSym.LightDark"         
#[7] "StateSym.LightHigh_Light" 

res_SxHL <- results(dds.SxL, name = "StateSym.LightHigh_Light")
summary(res_SxHL)
#LFC > 0 (up)       : 6, 0.021%
#LFC < 0 (down)     : 11, 0.039%
res_SxD <- results(dds.SxL, name = "StateSym.LightDark")
summary(res_SxD)
#LFC > 0 (up)       : 10, 0.036%
#LFC < 0 (down)     : 12, 0.043%

res_Apo_dark <- results(dds.SxL, name = "Light_Dark_vs_Control")
summary(res_Apo_dark)
res_Sym_dark <- results(dds.SxL, contrast = list(c("Light_Dark_vs_Control", "StateSym.LightDark")))
summary(res_Sym_dark)

#Heat x Light
resultsNames(dds.HxL)
#[1] "Intercept"                   "State_Sym_vs_Apo"           
#[3] "Heat_Heat_vs_Control"        "Light_Dark_vs_Control"      
#[5] "Light_High_Light_vs_Control" "HeatHeat.LightDark"         
#[7] "HeatHeat.LightHigh_Light"

res_HxHL <- results(dds.HxL, name = "HeatHeat.LightHigh_Light")
summary(res_HxHL)
#LFC > 0 (up)       : 0, 0%
#LFC < 0 (down)     : 2, 0.0071%
res_HxD <- results(dds.HxL, name = "HeatHeat.LightDark")
summary(res_HxD)
#LFC > 0 (up)       : 9, 0.032%
#LFC < 0 (down)     : 4, 0.014%

res_control.light_heat <- results(dds.HxL, name = "Heat_Heat_vs_Control")
summary(res_control.light_heat)
res_high.light_heat <- results(dds.HxL, contrast = list(c("Heat_Heat_vs_Control", "HeatHeat.LightHigh_Light")))
summary(res_high.light_heat)
res_dark_heat <- results(dds.HxL, contrast = list(c("Heat_Heat_vs_Control", "HeatHeat.LightDark")))
summary(res_dark_heat)

#State x Heat x Light
resultsNames(dds.SxHxL)
#[1] "Intercept" [2] "State_Sym_vs_Apo" [3] "Heat_Heat_vs_Control"             
#[4] "Light_Dark_vs_Control" [5] "Light_High_Light_vs_Control"      
#[6] "StateSym.HeatHeat" [7] "StateSym.LightDark"               
#[8] "StateSym.LightHigh_Light" [9] "HeatHeat.LightDark"               
#[10] "HeatHeat.LightHigh_Light" [11] "StateSym.HeatHeat.LightDark"      
#[12] "StateSym.HeatHeat.LightHigh_Light"

res_SxHxHL <- results(dds.SxHxL, name = "StateSym.HeatHeat.LightHigh_Light")
summary(res_SxHxHL)
#LFC > 0 (up)       : 0, 0%
#LFC < 0 (down)     : 3, 0.011%
res_SxHxD <- results(dds.SxHxL, name = "StateSym.HeatHeat.LightDark")
summary(res_SxHxD)
#LFC > 0 (up)       : 3, 0.011%
#LFC < 0 (down)     : 2, 0.0071%

res_Apo_heat_dark <- results(dds.SxHxL,
                             contrast = list(c("Heat_Heat_vs_Control", "HeatHeat.LightDark")))
summary(res_Apo_heat_dark)
res_Sym_heat_dark <- results(dds.SxHxL,
                             contrast = list(c("Heat_Heat_vs_Control", "StateSym.HeatHeat",
                                               "HeatHeat.LightDard" <- "HeatHeat.LightDark",
                                               "StateSym.HeatHeat.LightDark")))
summary(res_Sym_heat_dark )



save(res_baseline, res_state, res_heat, res_high.light, res_dark,
     res_SxH, res_Apo_heat, res_Sym_heat,
     res_SxHL, res_SxD, res_Apo_dark, res_Sym_dark,
     res_HxHL, res_HxD, res_control.light_heat, res_high.light_heat,
     res_SxHxHL, res_SxHxD, res_Apo_heat_dark, res_Sym_heat_dark,
     file = "res.RData")

#prepare GOMWU input files
export_for_GOMWU <- function(res, filename) {
  df <- data.frame(
    genes = rownames(res),
    signedlogP  = ifelse(is.na(res$pvalue), NA, -log10(res$pvalue) * sign(res$log2FoldChange))
  )
  df <- df[!is.na(df$signedlogP), ]
  write.csv(df, file = filename, row.names = FALSE, quote = FALSE)
}

export_for_GOMWU(res_state,       "State_signedP.csv")
export_for_GOMWU(res_heat,        "Heat_signedP.csv")
export_for_GOMWU(res_dark,  "Dark_signedP.csv")
export_for_GOMWU(res_high.light,  "High.Light_signedP.csv")
export_for_GOMWU(res_SxH,         "SxH_signedP.csv")
export_for_GOMWU(res_SxD,    "SxD_signedP.csv")
export_for_GOMWU(res_SxHL,    "SxHL_signedP.csv")
export_for_GOMWU(res_HxD,    "HxD_signedP.csv")
export_for_GOMWU(res_HxHL,    "HxHL_signedP.csv")
export_for_GOMWU(res_SxHxD,   "SxHxD_signedP.csv")
export_for_GOMWU(res_SxHxHL,   "SxHxHL_signedP.csv")

#----------DEG Venn Diagram----------

library(eulerr)

DEG_heat <- rownames(res_heat)[!is.na(res_heat$padj) & res_heat$padj < 0.1]
DEG_dark <- rownames(res_dark)[!is.na(res_dark$padj) & res_dark$padj < 0.1]
DEG_high.light <- rownames(res_high.light)[!is.na(res_high.light$padj) & res_high.light$padj < 0.1]

length(DEG_heat) #5398
length(DEG_dark) #935
length(DEG_high.light) #1393

deg_sets <- list("Heat" = DEG_heat, "Dark" = DEG_dark, "High Light" = DEG_high.light)
fit <- euler(deg_sets)
DEG_Euler <- plot(fit, quantities = TRUE, labels = TRUE, edges = TRUE,
                  fills = list(fill = c("palevioletred1", "navy", "steelblue1"), alpha = 0.6))
DEG_Euler
ggsave("../Figures/DEG Euler Diagram_fixed.svg", DEG_Euler, width = 7, height = 7, units = "in", device = "svg")
