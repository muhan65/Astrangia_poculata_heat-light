#Astrangia poculata heat & light: reads to DESeq2
#This script was used for DESeq2 processing
#by Mu-Han Chen December 2026
#Note: In this script: Apo = white corals, Sym = brown corals, State = Phenotype

library(ggplot2)
library(DESeq2)
library(tidyverse)
library(arrayQualityMetrics)

#----------Prepare countData----------
#import count data
countData <- read.table("../Data/holobiont_counts.txt")
colnames(countData) <- sub("^X([^_]+)_.*", "\\1", colnames(countData))

new_order = sort(colnames(countData)) #reorder columns based on column names
countData <- countData[, new_order]
colnames(countData)

#separate host and symbiont counts 
head(grep("Sym.*", row.names(countData),ignore.case = T)) #identify where symbiont genes start
#832 833 834 835 836 837
new_order = sort(rownames(countData)) #reorder rows based on row names
countData <- countData[new_order, ]
countData <- countData[!grepl("^_", rownames(countData)), , drop = FALSE]
head(grep("Sym.*", row.names(countData),ignore.case = T)) #identify where symbiont genes start in new order
#45671 45672 45673 45674 45675 45676

#create countData for host and symbiont
countData_host <- countData[1:45670,]
countData_sym <- countData[45671:79126, ]

totalCounts=colSums(countData)
totalCounts_host=colSums(countData_host)
max(totalCounts_host) #699708
min(totalCounts_host) #79402
mean(totalCounts_host)
totalCounts_sym=colSums(countData_sym)
max(totalCounts_sym) #95119
min(totalCounts_sym) #964

#----------Prepare colData----------
df <- read.csv("../Data/Metadata_Astrangia_Clean_May1.csv")
colData <- df %>%
  dplyr::select(c("Nubin_ID", "Tank", "Genet", "State", "Treatment", "Light", "Heat"))
row.names(colData) = colData$Nubin_ID
colData <- colData %>%
  dplyr::select(-"Nubin_ID")
colData <- colData[colnames(countData), , drop = FALSE]

#double check whether rownames(colData) matches colnames(countData)
identical(rownames(colData), colnames(countData))

#----------Check Symbiont-to-Host read count ratio----------
symcheck <- data.frame(Sample_ID = rownames(colData),
                       Host_counts = totalCounts_host,
                       Sym_counts = totalCounts_sym,
                       Sym_Host_ratio = totalCounts_sym / totalCounts_host,
                       State = colData$State,
                       Heat = colData$Heat,
                       Light = colData$Light)
symcheck$ID_State_Treatment <- with(symcheck, paste(Sample_ID, State, Heat, Light, sep = "_"))
symcheck_ord <- symcheck %>%
  arrange(Sym_Host_ratio) %>%
  mutate(ID_State_Treatment = factor(ID_State_Treatment, levels = ID_State_Treatment))
fig_symcheck <- ggplot(symcheck_ord, aes(x = ID_State_Treatment, y = Sym_Host_ratio, fill = State)) +
  geom_col() +
  scale_fill_manual(values = c("Apo" = "wheat2", "Sym" = "tan4"),
                    labels = c("Apo" = "White", "Sym" = "Brown"),
                    name = "Symbiotic phenotype") +
  labs(x = "Sample",
       y = "Symbiont/host read-count ratio") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
        legend.title = element_text(face = "bold")
  )
fig_symcheck
ggsave("../Figures/Symbiont-Host-Ratio.svg", fig_symcheck, width = 11.24 , height = 3.54, units = "in", device = "svg")
save(colData, totalCounts_host, totalCounts_sym, symcheck, file="symcheck.RData")

#prepare colData to include S:H read ratio as a factor
symcheck_merge <- symcheck %>%
  dplyr::select(Sample_ID, Sym_Host_ratio)
colData.continous <- as.data.frame(colData) %>%
  tibble::rownames_to_column("Sample_ID") %>%
  left_join(symcheck_merge, by = "Sample_ID") %>%
  tibble::column_to_rownames("Sample_ID")

#----------DESeq2 for PCA----------
#remove 5B as it was identified as a clone to 2A & 2B
countData_host.clean <- countData_host[, colnames(countData_host) != "5B", drop = FALSE]
colData.clean <- colData[row.names(colData) != "5B", drop = FALSE,]

#overview without specifying design for PCA and WGCNA
dds_host.PCA <- DESeqDataSetFromMatrix(countData = countData_host.clean,
                                       colData = colData.clean,
                                       design = ~1)
keep.PCA <- rowSums(counts(dds_host.PCA)) >= 10
dds_host.PCA <- dds_host.PCA[keep.PCA,]
dds_host.PCA #dim: 28083 76 
dds_host.PCA= DESeq(dds_host.PCA)
plotDispEsts(dds_host.PCA, main="Dispersion Uptake")

vsd.ge_host=assay(vst(dds_host.PCA))
rl_host=vst(dds_host.PCA)
e_host=ExpressionSet(assay(rl_host), AnnotatedDataFrame(as.data.frame(colData(rl_host))))
v = setwd("~/Desktop/Apoculata_RE!/Scripts")
arrayQualityMetrics(e_host,outdir=v,intgroup=c("State", "Heat", "Light"),force=T)

#----------DESeq2 for baseline----------
#Extract samples from control temperature and control light conditions for baseline comparison
keep_samples <- with(colData.clean, Heat == "Control" & Light == "Control")
countData_host.control <- countData_host.clean[, keep_samples, drop = FALSE]
colData.control <- colData.clean[keep_samples, , drop = FALSE]
identical(colnames(countData_host.control),rownames(colData.control))

dds_host.baseline <- DESeqDataSetFromMatrix(countData = countData_host.control,
                                            colData = colData.control,
                                            design = ~State)
keep.baseline <- rowSums(counts(dds_host.baseline)) >= 10
dds_host.baseline <- dds_host.baseline[keep.baseline,]
dds_host.baseline #dim: 20195 15
dds_host.baseline= DESeq(dds_host.baseline)
plotDispEsts(dds_host.baseline, main="Dispersion Uptake")

#keep the same set of 20195 genes for baseline vs. pooled state-effect comparison
genes_baseline <- rownames(countData_host.control)[keep.baseline]

dds_host.state <- DESeqDataSetFromMatrix(countData = countData_host.clean[genes_baseline, ],
                                         colData = colData.clean,
                                         design = ~ State + Heat + Light)
dds_host.state #dim: 20195 76 
dds_host.state= DESeq(dds_host.state)
plotDispEsts(dds_host.state, main="Dispersion Uptake")

save(countData_host.control, colData.control, dds_host.baseline, dds_host.state, file = "dds_baseline.RData")


#----------DESeq2 for downstream analysis----------
#Use additive model for main effects
dds_host <- DESeqDataSetFromMatrix(countData = countData_host.clean,
                                   colData = colData.clean,
                                   design = ~ State + Heat + Light)
keep <- rowSums(counts(dds_host)) >= 10
dds_host <- dds_host[keep,]
dds_host #dim: 28083 76 
dds_host= DESeq(dds_host)
plotDispEsts(dds_host, main="Dispersion Uptake")

#State x Heat
dds.SxH <- DESeqDataSetFromMatrix(countData = countData_host.clean,
                                  colData= colData.clean,
                                  design = ~ State+Heat+Light+State:Heat)
keep.SxH <- rowSums(counts(dds.SxH)) >= 10
dds.SxH <- dds.SxH[keep.SxH,]
dds.SxH <- DESeq(dds.SxH)
plotDispEsts(dds.SxH, main="Dispersion Uptake")

#State x Light
dds.SxL <- DESeqDataSetFromMatrix(countData = countData_host.clean,
                                  colData= colData.clean,
                                  design = ~ State+Heat+Light+State:Light)
keep.SxL <- rowSums(counts(dds.SxL)) >= 10
dds.SxL <- dds.SxL[keep.SxL,]
dds.SxL <- DESeq(dds.SxL)
plotDispEsts(dds.SxL, main="Dispersion Uptake")

#Heat x Light
dds.HxL <- DESeqDataSetFromMatrix(countData = countData_host.clean,
                                  colData= colData.clean,
                                  design = ~ State+Heat+Light+Heat:Light)
keep.HxL <- rowSums(counts(dds.HxL)) >= 10
dds.HxL <- dds.HxL[keep.HxL,]
dds.HxL <- DESeq(dds.HxL)
plotDispEsts(dds.HxL, main="Dispersion Uptake")

#State x Heat x Light
dds.SxHxL <- DESeqDataSetFromMatrix(countData = countData_host.clean,
                                    colData= colData.clean,
                                    design = ~ State*Heat*Light)
keep.SxHxL <- rowSums(counts(dds.SxHxL)) >= 10
dds.SxHxL <- dds.SxHxL[keep.SxHxL,]
dds.SxHxL <- DESeq(dds.SxHxL)
plotDispEsts(dds.SxHxL, main="Dispersion Uptake")


save(countData, colData, countData_host.clean, colData.clean, dds_host.PCA, dds_host,
     dds.SxH, dds.SxL, dds.HxL, dds.SxHxL, file = "dds.RData")
