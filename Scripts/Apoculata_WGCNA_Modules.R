#Astrangia poculata heat & light: WGCNA "heat-light" & "darkness" module 
#This script was used to analyze two WGCNA modules of interest
#by Mu-Han Chen December 2026
#Note: In this script: Apo = white corals, Sym = brown corals, State = Phenotype
#"brown" module = "heat-light" module, "yellow" module = "darkness" module


library(tidyverse)    
library(car)
library(emmeans)

load("WGCNA.RData")

mod     <- "MEyellow"      
fig_dir <- "../Figures"   
tab_dir <- "."          

pal <- c("Control.Control" = "royalblue",
         "Control.High"    = "steelblue1",
         "Control.Dark"    = "navy",
         "Heat.Control"    = "palevioletred1",
         "Heat.High"       = "rosybrown1",
         "Heat.Dark"       = "deeppink4")

light_key  <- c("Dark" = "Dark", "Control light" = "Control", "High light" = "High")
dodge_w    <- 0.8                 
box_offset <- dodge_w / 4         
jitter_w   <- 0.06               

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

stopifnot(mod %in% colnames(MEs))
stopifnot(all(rownames(MEs) == rownames(datTraits)))

#---------- Sample metadata with explicit factor coding----------
meta <- datTraits %>%
  rownames_to_column("sample") %>%
  mutate(
    Heat  = factor(if_else(Heated == 1, "Heat", "Control"),
                   levels = c("Control", "Heat")),
    Light = case_when(Dark == 1          ~ "Dark",
                      Control.Light == 1 ~ "Control light",
                      High.Light == 1    ~ "High light") %>%
      factor(levels = c("Dark", "Control light", "High light")),
    State = case_when(White == 1 ~ "White",
                      Brown == 1 ~ "Brown") %>%
      factor(levels = c("White", "Brown"))
  )

#Coding checks: no NAs, exactly one Light and one State column = 1 per sample
meta %>% dplyr::count(Dark, Control.Light, High.Light, Light)
meta %>% dplyr::count(White, Brown, State)
stopifnot(!anyNA(meta$Light), !anyNA(meta$State))

#----------Data for the chosen module----------
dat <- MEs %>%
  rownames_to_column("sample") %>%
  dplyr::select(sample, ME = all_of(mod)) %>%
  left_join(dplyr::select(meta, sample, Heat, Light, State), by = "sample") %>%
  mutate(
    Group = paste(Heat, unname(light_key[as.character(Light)]), sep = "."),
    x_pt  = as.numeric(Light) + if_else(Heat == "Heat", box_offset, -box_offset)
  )

set.seed(1)
dat <- dat %>% mutate(x_pt = x_pt + runif(n(), -jitter_w, jitter_w))

dat %>% count(State, Light, Heat)   
table(dat$Group)                  

p_me <- ggplot(dat, aes(x = Light, y = ME, fill = Group, color = Group)) +
  geom_boxplot(alpha = 0.6, outlier.colour = NA, linewidth = 1,
               position = position_dodge(width = dodge_w)) +
  geom_point(aes(x = x_pt, shape = State), size = 3, stroke = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 0.8) +
  facet_wrap(~ State) +
  scale_x_discrete(labels = c("Dark", "Control", "High")) +
  scale_color_manual(values = pal) +
  scale_fill_manual(values = pal) +
  scale_shape_manual(values = c("White" = 1, "Brown" = 19)) +
  labs(x = "Light Treatment", y = paste(mod, "eigengene")) +
  theme_classic() +
  theme(
    plot.title       = element_blank(),
    axis.ticks       = element_line(linewidth = 1),
    axis.text.x      = element_text(size = 14),
    axis.text.y      = element_text(size = 14),
    axis.title       = element_text(size = 16),
    axis.title.x     = element_text(size = 16, margin = margin(t = 10)),
    legend.position  = "none",
    strip.background = element_rect(color = "black", fill = NA, linewidth = 1),
    strip.text       = element_text(size = 14, face = "bold"),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid       = element_line(color = "gray90")
  )
print(p_me)

ggsave(file.path(fig_dir, paste0(mod, "_eigengene.svg")), p_me,
       width = 7, height = 4.68, units = "in", device = "svg")

#----------Statistics----------
# Helper: Type II ANOVA (heteroscedasticity-robust) as a tidy table
tidy_anova <- function(fit) {
  Anova(fit, type = 2, white.adjust = TRUE) %>%
    as.data.frame() %>%
    rownames_to_column("term") %>%
    filter(term != "Residuals") %>%
    mutate(module = mod, .before = 1)
}

#----------Full model + diagnostics----------
fit <- lm(ME ~ Heat * Light * State, data = dat)
anova_full <- tidy_anova(fit)
print(anova_full)

#----------Reduced model----------
fit_red <- lm(ME ~ Heat + Light + State, data = dat)
anova_red <- tidy_anova(fit_red)
print(anova_red)

# Heat
emm_heat <- emmeans(fit, ~ Heat)
pairs(emm_heat, adjust = "tukey")

# Light
emm_light <- emmeans(fit, ~ Light)
pairs(emm_light, adjust = "tukey")

# State
emm_state <- emmeans(fit, ~ State)
pairs(emm_state, adjust = "tukey")

write_csv(anova_full,    file.path(tab_dir, paste0(mod, "_anova_full.csv")))
write_csv(anova_red,     file.path(tab_dir, paste0(mod, "_anova_reduced.csv")))
write_csv(contrasts_tbl, file.path(tab_dir, paste0(mod, "_contrasts.csv")))

#----------cell cycle GO terms----------

#----------cell cycle GO terms----------
library(dplyr)
library(readr)
library(ggplot2)

res_file  <- "../GO-MWU/MWU_BP_brown_fisher_Aug26.csv"   
gene_file <- "../GO-MWU/BP_brown_fisher_Aug26.csv"       
out_file  <- "../Figures/MEbrown_cellcycle_repair_GO.svg"
padj_cut  <- 0.05
top_n     <- NULL      

#---------- Cell cycle terms ----------
# Mitotic / general cell cycle, not meiotic
cc_include <- "cell cycle|mitotic cell cycle|mitosis|checkpoint"
cc_exclude <- paste("meio", "mitochondri", "obsolete", "recycling", "integrity", sep = "|")
cc_drop    <- c("nuclear division",         
                "mitotic recombination")    

#---------- DNA repair terms (bulky-lesion / UV-type repair) ----------
rep_terms <- c(
  "nucleotide-excision repair",
  "nucleotide-excision repair, DNA incision",
  "nucleotide-excision repair, DNA gap filling",
  "transcription-coupled nucleotide-excision repair",
  "error-prone translesion synthesis"
)

#---------- Stress terms ----------
str_terms <- c(
  "cellular response to stress"
)

#---------- Read data ----------
res   <- read.table(res_file, header = TRUE, sep = " ", quote = "\"",
                    stringsAsFactors = FALSE, comment.char = "") %>%
  mutate(name = trimws(name))
genes <- read_tsv(gene_file, show_col_types = FALSE) %>%
  mutate(name = trimws(name))

counts <- genes %>%
  group_by(name) %>%
  summarise(n_term = n(), n_mod = sum(value == 1), .groups = "drop")

all_terms <- res %>%
  inner_join(counts, by = "name") %>%
  mutate(match_rep = name %in% rep_terms,
         match_str = name %in% str_terms,
         match_cc  = grepl(cc_include, name, ignore.case = TRUE),
         ok_rep    = match_rep,
         ok_str    = match_str,
         ok_cc     = match_cc & !grepl(cc_exclude, name, ignore.case = TRUE) & !name %in% cc_drop,
         # a term that qualifies for several is placed under DNA repair, then Stress, then Cell cycle
         category  = case_when(ok_rep ~ "DNA repair",
                               ok_str ~ "Stress",
                               ok_cc  ~ "Cell cycle",
                               TRUE   ~ NA_character_),
         sig       = p.adj < padj_cut) %>%
  filter(match_rep | match_str | match_cc) %>%
  arrange(pval)

# check that every requested repair / stress term exists in the results
missing <- setdiff(c(rep_terms, str_terms), all_terms$name)
if (length(missing)) warning("Terms not found in results: ", paste(missing, collapse = "; "))

cat("\nRepair and stress terms requested (before significance filter):\n")
print(as.data.frame(filter(all_terms, ok_rep | ok_str) %>%
                      select(name, n_mod, n_term, pval, p.adj)), row.names = FALSE)

cat("\nKept (significant):\n")
print(as.data.frame(filter(all_terms, sig, !is.na(category)) %>%
                      select(category, name, n_mod, n_term, pval, p.adj)), row.names = FALSE)

cat("\nRemoved (significant terms that matched a pattern but were excluded):\n")
print(as.data.frame(filter(all_terms, sig, is.na(category)) %>%
                      select(name, n_mod, n_term, pval, p.adj)), row.names = FALSE)

#---------- Terms to plot ----------
plot_dat <- all_terms %>%
  filter(sig, !is.na(category)) %>%
  mutate(nlp   = -log10(pval),
         label = paste0(n_mod, "/", n_term),
         category = factor(category, levels = c("Cell cycle", "DNA repair", "Stress"))) %>%
  arrange(category, pval) %>%
  group_by(category) %>%
  { if (is.null(top_n)) . else slice_head(., n = top_n) } %>%
  ungroup()

plot_dat <- plot_dat %>% mutate(name = factor(name, levels = rev(name)))

p_cc <- ggplot(plot_dat, aes(x = nlp, y = name, fill = category)) +
  geom_col(width = 0.8) +
  geom_text(aes(label = label), hjust = 1.1, color = "white", size = 4) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = c("Cell cycle" = "grey30",
                               "DNA repair" = "grey30",
                               "Stress"     = "grey30"), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = expression(P~value~(-log[10])), y = NULL) +
  theme_classic(base_size = 14) +
  theme(axis.text  = element_text(color = "black", size = 12),
        axis.ticks = element_line(linewidth = 0.8),
        plot.title = element_blank(),
        strip.text        = element_blank(),
        strip.background  = element_blank(),
        panel.spacing.y   = unit(0.6, "lines"))
print(p_cc)

ggsave(out_file, p_cc, width = 8, height = 5, device = "svg")

#----------immune GO terms----------
library(dplyr)
library(readr)
library(ggplot2)

res_file  <- "../GO-MWU/MWU_BP_yellow_fisher_Aug26.csv"   
gene_file <- "../GO-MWU/BP_yellow_fisher_Aug26.csv"       
out_file  <- "../Figures/MEyellow_immune_stress_GO.svg"
padj_cut  <- 0.05
top_n     <- NULL     

imm_include <- paste("immun", "defen[cs]e", "inflammat", "innate", "cytokine", "interleukin",
                     "toll", "nf-kappab", "nik/nf", "antivir", "antibacter", "antimicrob",
                     "response to (bacteri|virus|viral|fung|pathogen|biotic|other organism)",
                     "phagocyt", "pattern recognition", "lipopolysaccharide",
                     "peptidoglycan",
                     sep = "|")

imm_exclude <- paste(
  "obsolete",
  "adaptive", "t cell", "t-cell", "b cell", "b-cell", "lymphocyte", "antigen",
  "mhc", "immunoglobulin", "isotype", "somatic (recombination|diversification|hypermutation)",
  "v\\(d\\)j", "thymic", "thymus",
  "leukocyte", "myeloid", "neutrophil", "macrophage", "monocyte", "granulocyte",
  "eosinophil", "mast cell", "dendritic cell", "natural killer", "hematopoie",
  "haemopoie", "platelet", "erythro", "megakaryocyte",
  "interferon", "stimulus",
  sep = "|")
imm_drop <- c()        

#---------- Stress terms ----------
# Stress-related: general stress, heat / temperature, light / radiation, oxidative,
# hypoxia, protein-folding (unfolded protein response), DNA damage, osmotic.
# Note: "stimulus" is NOT excluded here, so "response to temperature stimulus" is kept.
str_include <- paste("stress", "heat", "temperature", "response to (light|radiation|ultraviolet|uv)",
                     "light stimulus", "hypox", "oxygen levels", "reactive oxygen",
                     "unfolded protein", "protein folding",
                     "dna damage", "osmotic",
                     sep = "|")
str_exclude <- paste("obsolete", "stress fiber", "meio", "heat generation", sep = "|")
str_drop <- c()        # exact stress term names to drop

res   <- read.table(res_file, header = TRUE, sep = " ", quote = "\"",
                    stringsAsFactors = FALSE, comment.char = "")
genes <- read_tsv(gene_file, show_col_types = FALSE)

counts <- genes %>%
  group_by(name) %>%
  summarise(n_term = n(), n_mod = sum(value == 1), .groups = "drop")

all_terms <- res %>%
  inner_join(counts, by = "name") %>%
  mutate(match_imm = grepl(imm_include, name, ignore.case = TRUE),
         match_str = grepl(str_include, name, ignore.case = TRUE),
         ok_imm    = match_imm & !grepl(imm_exclude, name, ignore.case = TRUE) & !name %in% imm_drop,
         ok_str    = match_str & !grepl(str_exclude, name, ignore.case = TRUE) & !name %in% str_drop,
         category  = case_when(ok_imm ~ "Immune",
                               ok_str ~ "Stress",
                               TRUE   ~ NA_character_),
         sig       = p.adj < padj_cut) %>%
  filter(match_imm | match_str) %>%
  arrange(pval)

both <- filter(all_terms, ok_imm, ok_str)
if (nrow(both) > 0) {
  cat("\nTerms qualifying as both immune and stress (placed under Immune):\n")
  print(as.data.frame(select(both, name, pval, p.adj)), row.names = FALSE)
}

cat("\nKept (significant):\n")
print(as.data.frame(filter(all_terms, sig, !is.na(category)) %>%
                      select(category, name, n_mod, n_term, pval, p.adj)), row.names = FALSE)

cat("\nRemoved (significant terms that matched a pattern but were excluded):\n")
print(as.data.frame(filter(all_terms, sig, is.na(category)) %>%
                      select(name, n_mod, n_term, pval, p.adj)), row.names = FALSE)
# write.csv(all_terms, "yellow_immune_stress_terms_all.csv", row.names = FALSE)

plot_dat <- all_terms %>%
  filter(sig, !is.na(category)) %>%
  mutate(nlp   = -log10(pval),
         label = paste0(n_mod, "/", n_term),
         category = factor(category, levels = c("Immune", "Stress"))) %>%
  arrange(category, pval) %>%
  group_by(category) %>%
  { if (is.null(top_n)) . else slice_head(., n = top_n) } %>%
  ungroup()

plot_dat <- plot_dat %>% mutate(name = factor(name, levels = rev(name)))

p_is <- ggplot(plot_dat, aes(x = nlp, y = name, fill = category)) +
  geom_col(width = 0.8) +
  geom_text(aes(label = label), hjust = 1.1, color = "white", size = 4) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = c(Immune = "grey30", Stress = "grey30"), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
  labs(x = expression(P~value~(-log[10])), y = NULL) +
  theme_classic(base_size = 14) +
  theme(axis.text  = element_text(color = "black", size = 12),
        axis.ticks = element_line(linewidth = 0.8),
        plot.title = element_blank(),
        strip.text        = element_blank(),
        strip.background  = element_blank(),
        panel.spacing.y   = unit(0.6, "lines"))
print(p_is)

ggsave("../Figures/MEyellow_immune_GO.svg", p_is, width = 8, height = 4.53, device = "svg")

#---------- Gene heatmaps (LFC): cell cycle genes in brown module, immune genes in yellow module ----------
setwd("~/Desktop/Apoculata_finale/Script")

library(DESeq2)
library(tidyverse)   
library(pheatmap)

load("dds.RData")    
stopifnot(exists("dds.SxHxL"))

padj_cut <- 0.05
lfc_cap  <- 2                                  
deg_lfc_min <- 0                              
state_map <- c(White = "Apo", Brown = "Sym")   

label_overrides <- character(0)

#---------- Gene annotation (labels for heatmap rows) ----------
iso2gene <- read.csv("../Data/apoculata_iso2gene.csv", stringsAsFactors = FALSE) %>%
  mutate(gene_abbreviation = str_extract(GO_Description, "(?<=\\bGN=)[^ ]+"),
         gene_abbreviation = ifelse(is.na(gene_abbreviation) | gene_abbreviation == "",
                                    gene, gene_abbreviation),
         gene_abbreviation = str_to_upper(gene_abbreviation))

make_labels <- function(gene_ids) {
  labs <- iso2gene$gene_abbreviation[match(gene_ids, iso2gene$gene)]
  labs[is.na(labs)] <- gene_ids[is.na(labs)]     
    ov  <- setNames(label_overrides, str_to_upper(names(label_overrides)))
  hit <- str_to_upper(gene_ids) %in% names(ov)
  labs[hit] <- ov[str_to_upper(gene_ids[hit])]
  
  make.unique(labs)
}

#---------- Heatmap annotation colours (treatment) ----------
treat_cols <- c("Control temperature, Dark"       = "navy",
                "Control temperature, High light" = "steelblue1",
                "Heat, Dark"                      = "deeppink4",
                "Heat, Control light"             = "palevioletred1",
                "Heat, High light"                = "rosybrown1")
treat_order <- c("Dark", "High light", "Heat + Dark", "Heat", "Heat + High light")
treat_key <- c("Heat"              = "Heat, Control light",
               "High light"        = "Control temperature, High light",
               "Dark"              = "Control temperature, Dark",
               "Heat + High light" = "Heat, High light",
               "Heat + Dark"       = "Heat, Dark")

rn <- resultsNames(dds.SxHxL)
print(rn)

white_coefs <- list(
  "Heat"              = c("Heat_Heat_vs_Control"),
  "High light"        = c("Light_High_Light_vs_Control"),
  "Dark"              = c("Light_Dark_vs_Control"),
  "Heat + High light" = c("Heat_Heat_vs_Control", "Light_High_Light_vs_Control",
                          "HeatHeat.LightHigh_Light"),
  "Heat + Dark"       = c("Heat_Heat_vs_Control", "Light_Dark_vs_Control",
                          "HeatHeat.LightDark")
)

sym_extra <- list(
  "Heat"              = c("StateSym.HeatHeat"),
  "High light"        = c("StateSym.LightHigh_Light"),
  "Dark"              = c("StateSym.LightDark"),
  "Heat + High light" = c("StateSym.HeatHeat", "StateSym.LightHigh_Light",
                          "StateSym.HeatHeat.LightHigh_Light"),
  "Heat + Dark"       = c("StateSym.HeatHeat", "StateSym.LightDark",
                          "StateSym.HeatHeat.LightDark")
)

coef_sets <- c(
  setNames(white_coefs, paste("White", names(white_coefs), sep = "|")),
  setNames(Map(c, white_coefs, sym_extra), paste("Brown", names(white_coefs), sep = "|"))
)
stopifnot(all(unlist(coef_sets) %in% rn))

res_list <- lapply(coef_sets, function(coefs) {
  v <- setNames(rep(0, length(rn)), rn)
  v[coefs] <- 1
  results(dds.SxHxL, contrast = v)
})
lfc_mat  <- sapply(res_list, function(r) r$log2FoldChange)
padj_mat <- sapply(res_list, function(r) r$padj)
rownames(lfc_mat) <- rownames(padj_mat) <- rownames(dds.SxHxL)

ok <- complete.cases(lfc_mat)                      # drop genes with NA LFC
lfc_mat  <- lfc_mat[ok, ]
padj_mat <- padj_mat[ok, ]

is_deg <- rowSums(padj_mat < padj_cut & abs(lfc_mat) >= deg_lfc_min, na.rm = TRUE) > 0
cat("\nDEGs in at least one condition:", sum(is_deg), "of", length(is_deg), "genes\n")
cat("\nLFC matrix:", nrow(lfc_mat), "genes x", ncol(lfc_mat), "groups\n")

# =====================================================================================
# 2. GO TERMS -> GENES (same term selection as the GO bar plot scripts)
# =====================================================================================

#---------- Cell cycle (brown module) ----------
cc_include <- "cell cycle|mitotic cell cycle|mitosis|checkpoint"
cc_exclude <- paste("meio", "mitochondri", "obsolete", "recycling", "integrity", sep = "|")
cc_drop    <- c("nuclear division", "mitotic recombination")
rep_terms  <- c("nucleotide-excision repair",
                "nucleotide-excision repair, DNA incision",
                "nucleotide-excision repair, DNA gap filling",
                "transcription-coupled nucleotide-excision repair",
                "error-prone translesion synthesis")
cc_str_terms <- c("cellular response to stress")

classify_cc <- function(df) {
  df %>%
    mutate(match_rep = name %in% rep_terms,
           match_str = name %in% cc_str_terms,
           match_cc  = grepl(cc_include, name, ignore.case = TRUE),
           ok_cc     = match_cc & !grepl(cc_exclude, name, ignore.case = TRUE) & !name %in% cc_drop,
           category  = case_when(match_rep ~ "DNA repair",
                                 match_str ~ "Stress",
                                 ok_cc     ~ "Cell cycle",
                                 TRUE      ~ NA_character_),
           sig       = p.adj < padj_cut)
}

#---------- Immune (yellow module) ----------
imm_include <- paste("immun", "defen[cs]e", "inflammat", "innate", "cytokine", "interleukin",
                     "toll", "nf-kappab", "nik/nf", "antivir", "antibacter", "antimicrob",
                     "response to (bacteri|virus|viral|fung|pathogen|biotic|other organism)",
                     "phagocyt", "pattern recognition", "lipopolysaccharide",
                     "peptidoglycan", sep = "|")
imm_exclude <- paste(
  "obsolete",
  "adaptive", "t cell", "t-cell", "b cell", "b-cell", "lymphocyte", "antigen",
  "mhc", "immunoglobulin", "isotype", "somatic (recombination|diversification|hypermutation)",
  "v\\(d\\)j", "thymic", "thymus",
  "leukocyte", "myeloid", "neutrophil", "macrophage", "monocyte", "granulocyte",
  "eosinophil", "mast cell", "dendritic cell", "natural killer", "hematopoie",
  "haemopoie", "platelet", "erythro", "megakaryocyte",
  "interferon", "stimulus", sep = "|")
imm_drop <- c()

classify_imm <- function(df) {
  df %>%
    mutate(match_imm = grepl(imm_include, name, ignore.case = TRUE),
           ok_imm    = match_imm & !grepl(imm_exclude, name, ignore.case = TRUE) & !name %in% imm_drop,
           category  = if_else(ok_imm, "Immune", NA_character_),
           sig       = p.adj < padj_cut)
}

#---------- module genes carrying the selected, significant terms ----------
gene_col_override <- NULL        # e.g. "seq"
gene_col_candidates <- c("seq", "gene", "genes", "Gene", "gene_id", "id", "ID", "transcript")

get_term_genes <- function(res_file, gene_file, classify, keep_category) {
  res   <- read.table(res_file, header = TRUE, sep = " ", quote = "\"",
                      stringsAsFactors = FALSE, comment.char = "") %>%
    mutate(name = trimws(name))
  genes <- read_tsv(gene_file, show_col_types = FALSE) %>%
    mutate(name = trimws(name))
  
  gene_col <- if (!is.null(gene_col_override)) gene_col_override else
    intersect(gene_col_candidates, names(genes))[1]
  if (is.na(gene_col) || !gene_col %in% names(genes))
    stop("Can't find the gene ID column in ", basename(gene_file),
         ". Columns are: ", paste(names(genes), collapse = ", "),
         ". Set gene_col_override to the right one.")
  message("Gene ID column in ", basename(gene_file), ": '", gene_col, "'")
  
  terms <- res %>% classify() %>% filter(sig, category == keep_category)
  message(keep_category, ": ", nrow(terms), " significant terms")
  
  genes %>%
    mutate(gene = .data[[gene_col]]) %>%
    filter(value == 1, name %in% terms$name) %>%   # value 1 = module member
    dplyr::distinct(gene, name)
}

cc_genes  <- get_term_genes("../GO-MWU/MWU_BP_brown_fisher_Aug26.csv",
                            "../GO-MWU/BP_brown_fisher_Aug26.csv",
                            classify_cc, "Cell cycle")
imm_genes <- get_term_genes("../GO-MWU/MWU_BP_yellow_fisher_Aug26.csv",
                            "../GO-MWU/BP_yellow_fisher_Aug26.csv",
                            classify_imm, "Immune")

cat("\nCell cycle:", n_distinct(cc_genes$gene), "genes;",
    "found in LFC matrix:", sum(unique(cc_genes$gene) %in% rownames(lfc_mat)), "\n")
cat("Immune:", n_distinct(imm_genes$gene), "genes;",
    "found in LFC matrix:", sum(unique(imm_genes$gene) %in% rownames(lfc_mat)), "\n")

write_csv(cc_genes  %>% mutate(DEG_any = gene %in% names(is_deg)[is_deg]),
          "heatmap_genes_cellcycle_brown.csv")
write_csv(imm_genes %>% mutate(DEG_any = gene %in% names(is_deg)[is_deg]),
          "heatmap_genes_immune_yellow.csv")

#---------- Heatmap ----------
make_heatmap <- function(gene_tbl, show_rownames = NULL) {
  g   <- intersect(unique(gene_tbl$gene), rownames(lfc_mat))
  g_deg <- g[is_deg[g]]                            # keep only DEGs (>= 1 condition)
  message(length(g), " module genes with the selected terms -> ", length(g_deg), " DEGs shown")
  col_order <- paste(rep(c("White", "Brown"), each = length(treat_order)),
                     treat_order, sep = "|")
  mat <- lfc_mat[g_deg, col_order, drop = FALSE]
  padj_sub <- padj_mat[g_deg, col_order, drop = FALSE]
  stars <- matrix(ifelse(!is.na(padj_sub) & padj_sub < padj_cut & abs(mat) >= deg_lfc_min, "*", ""),
                  nrow = nrow(mat), dimnames = dimnames(mat))
  
  mat <- pmax(pmin(mat, lfc_cap), -lfc_cap)        
  if (is.null(show_rownames)) show_rownames <- nrow(mat) <= 60
  
  trt <- sub(".*\\|", "", colnames(mat))
  col_anno <- data.frame(
    Treatment = factor(unname(treat_key[trt]), levels = names(treat_cols)),
    Phenotype = factor(sub("\\|.*", "", colnames(mat)), levels = c("White", "Brown")),
    row.names = colnames(mat))
  
  ph <- pheatmap(mat,
                 color        = colorRampPalette(c("navy", "white", "red3"))(100),
                 breaks       = seq(-lfc_cap, lfc_cap, length.out = 101),
                 cluster_rows = nrow(mat) > 1,
                 treeheight_row = 0,                # keep row clustering, hide the dendrogram
                 cluster_cols = FALSE,
                 gaps_col     = 5,                  # separate White | Brown
                 labels_col   = sub(".*\\|", "", colnames(mat)),
                 annotation_col    = col_anno,
                 annotation_colors = list(Treatment = treat_cols,
                                          Phenotype = c(White = "wheat2", Brown = "tan4")),
                 labels_row        = make_labels(rownames(mat)),
                 show_rownames = show_rownames,
                 display_numbers = stars,           # "*" = DEG (FDR < padj_cut) in that column
                 number_color    = "black",
                 fontsize_number = 14,
                 border_color  = NA,
                 fontsize      = 12,
                 angle_col     = 45,
                 silent        = TRUE)
  ph
}

save_heatmap <- function(ph, file, width, height) {
  svg(file, width = width, height = height)
  grid::grid.draw(ph$gtable)
  dev.off()
}

ph_cc  <- make_heatmap(cc_genes)
ph_imm <- make_heatmap(imm_genes)

grid::grid.newpage(); grid::grid.draw(ph_cc$gtable)
grid::grid.newpage(); grid::grid.draw(ph_imm$gtable)

save_heatmap(ph_cc,  "../Figures/MEbrown_cellcycle_gene_heatmap.svg",  width = 11.46, height = 7)
save_heatmap(ph_imm, "../Figures/MEyellow_immune_gene_heatmap.svg",    width = 10.83, height = 7)

