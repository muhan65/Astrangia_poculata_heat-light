#Astrangia poculata heat & light: baseline GE comparisons & Phenotype effect across treatments
#This script was used to compare baseline GE between white and brown corals 
#and assess whether these differences persist across treatments
#by Mu-Han Chen December 2026
#Note: In this script: Apo = white corals, Sym = brown corals, State = Phenotype


library(DESeq2)
library(dplyr)
library(pheatmap)
library(plotly)
library(lme4)
library(stringr)
library(ggplot2)
library(tibble)
library(tidyr)
library(ggrepel)

load("dds_baseline.RData")
load("dds.RData")
load("symcheck.RData")


#----------Compare S/H ratio between the symbiotic states----------
symcheck_baseline <- symcheck %>%
  filter(Heat == "Control", Light == "Control", State %in% c("Apo", "Sym")) %>%
  mutate(State = factor(State, levels = c("Apo", "Sym")))

wilcox_res <- wilcox.test(Sym_Host_ratio ~ State, data = symcheck_baseline, exact = FALSE)
p_label <- paste0("p = ", format.pval(wilcox_res$p.value, digits = 3, eps = 0.001))
ggplot(symcheck_baseline,
  aes(x = State, y = Sym_Host_ratio, fill = State)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.75) +
  geom_jitter(width = 0.12, size = 2, alpha = 0.8) +
  scale_x_discrete(labels = c("Apo" = "White", "Sym" = "Brown")) +
  scale_fill_manual(values = c("Apo" = "wheat2", "Sym" = "tan4")) +
  scale_y_log10()+
  annotate("text", x = 0.8, y = max(symcheck_baseline$Sym_Host_ratio, na.rm = TRUE) * 1.4,
           label = p_label, size = 4) +
  labs(title = "Baseline", x = "Symbiotic state", y = expression(log[10]~"(Symbiont-to-host read ratio)")) +
  theme_classic() +
  theme(legend.position = "none",
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12),
        axis.title.x = element_blank(),
        plot.title = element_text(size = 12, face = "bold", hjust = 0))
#also test state-effect across treatments 
#change data to symcheck


#----------Prepare input files for GO-MWU analysis----------
res_baseline.comparison <- results (dds_host.baseline, contrast=c("State", "Sym", "Apo"), independentFiltering = FALSE)
head(res_baseline.comparison)
summary(res_baseline.comparison)
#LFC > 0 (up)       : 3, 0.015%
#LFC < 0 (down)     : 0, 0%

res_state <- results (dds_host, contrast=c("State", "Sym", "Apo"), independentFiltering = TRUE)
head(res_state)
summary(res_state)
#LFC > 0 (up)       : 80, 0.28%
#LFC < 0 (down)     : 156, 0.56%

#prepare input files for GO-MWU analysis
GO_state<-mutate(as.data.frame(res_state),negP=-log(pvalue))
GO_state<-mutate(GO_state,signedlogP=case_when(log2FoldChange<0 ~ negP*-1, log2FoldChange>0 ~ negP))
GO_state$genes<-rownames(res_state)
GO_state_signedP<-dplyr::select(GO_state, genes, signedlogP)
write.csv(GO_state_signedP, file="GO_state_signedP.csv", row.names = F, quote = F)
GO_state_fisher <- data.frame(genes = rownames(res_state), significant = ifelse(!is.na(res_state$padj) & res_state$padj < 0.1, 1, 0))
write.csv(GO_state_fisher, file = "GO_state_Fisher.csv", row.names = FALSE, quote = FALSE)
table(GO_state_fisher$significant)

res_state.comparison <- results (dds_host.state, contrast=c("State", "Sym", "Apo"), independentFiltering = FALSE)
head(res_state.comparison)
summary(res_state.comparison)
#LFC > 0 (up)       : 48, 0.24%
#LFC < 0 (down)     : 93, 0.46%

#Create same set of gene background for baseline vs. pooled state-effect comparison
finite_baseline <- !is.na(res_baseline.comparison$pvalue) &
  is.finite(res_baseline.comparison$pvalue) &
  res_baseline.comparison$pvalue > 0
finite_state <- !is.na(res_state.comparison$pvalue) &
  is.finite(res_state.comparison$pvalue) &
  res_state.comparison$pvalue > 0
table(finite_baseline, finite_state)

final_genes <- intersect(rownames(res_baseline.comparison)[finite_baseline],
                         rownames(res_state.comparison)[finite_state])
length(final_genes) #20173

make_GO_MWU_input <- function(res, genes) {
  data.frame(genes = genes,
             signedlogP = -log10(res[genes, "pvalue"]) * sign(res[genes, "log2FoldChange"]))
}

#create GO-MWU input files for baseline vs. pooled state-effect comparison
GO_baseline.comparison_signedP <- make_GO_MWU_input(res_baseline.comparison, final_genes)
write.csv(GO_baseline.comparison_signedP, file="GO_baseline.comparison_signedP.csv", row.names = F, quote = F)
GO_state.comparison_signedP <- make_GO_MWU_input(res_state.comparison, final_genes)
write.csv(GO_state.comparison_signedP, file="GO_state.comparison_signedP.csv", row.names = F, quote = F)


#----------Volcano Plot for baseline comparison----------
BP.GO_baseline <- read.csv("../GO-MWU/MWU_BP_GO_baseline.comparison_signedP.csv", sep="")
BP.GO_baseline$significant <- "Not Sig"
BP.GO_baseline$significant[BP.GO_baseline$delta.rank > 0 & BP.GO_baseline$p.adj < 0.05] <- "Up"
BP.GO_baseline$significant[BP.GO_baseline$delta.rank < 0 & BP.GO_baseline$p.adj < 0.05] <- "Down"
BP.GO_baseline$negLog10Padj <- -log10(BP.GO_baseline$p.adj)

vol.GO_baseline <- ggplot(BP.GO_baseline, aes(x = delta.rank, y = negLog10Padj)) +
  geom_point(aes(fill = significant, color = significant), shape = 21, size = 3, stroke = 1) +
  scale_fill_manual(values = c("Down" = "wheat2", "Not Sig" = "snow3", "Up" = "tan4")) +
  scale_color_manual(values = c("Down" = "black", "Not Sig" = "snow2", "Up" = "black")) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(x = "GO BP Delta Rank", y = expression(-log[10]~italic(Padj))) +
  theme_minimal() +
  theme(plot.title = element_blank(),
        axis.ticks = element_line(linewidth = 1),
        axis.title = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 12),
        panel.grid.major = element_line(color = scales::alpha("grey", 0.1)),
        panel.grid.minor = element_blank(),
        axis.line = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
        legend.position = "none")
vol.GO_baseline
ggsave("../Figures/volcano_symbiosis_baseline_GO.svg", vol.GO_baseline, width = 4.68, height =3.5, units = "in", device = "svg")

#check position of BP terms of interest
plot_ly(data = BP.GO_baseline, x = ~delta.rank,y = ~negLog10Padj,
        type = "scatter",
        mode = "markers",
        color = ~significant,
        colors = c("wheat2", "snow3", "tan4"),
        text = ~paste("Term:", term, "<br>GO:", name, "<br>padj:", negLog10Padj),
        hoverinfo = "text")


#----------Gene heat maps----------
#extract genes of interest from GO BP terms under baseline
go_genes <- read.delim("../GO-MWU/BP_GO_baseline.comparison_signedP.csv", stringsAsFactors = FALSE, check.names = FALSE)
fatty_acid_terms <- c("GO:0006631", "GO:0006635;GO:0019395;GO:0034440") #fatty acid metabolic process #fatty acid oxidation
immune_terms     <- c("GO:0006955", "GO:0045087") #immune response #innate immune response
fatty_acid_genes <- go_genes %>% filter(term %in% fatty_acid_terms) %>% pull(seq) %>% unique()
immune_genes     <- go_genes %>% filter(term %in% immune_terms)     %>% pull(seq) %>% unique()

res_df <- as.data.frame(res_baseline.comparison) %>%
  tibble::rownames_to_column("seq")

#only keep genes with p-value < 0.05 and lfc > 0.5
sig_cutoff_p   <- 0.05
sig_cutoff_lfc <- 0.5
fatty_acid_sig <- res_df %>%
  filter(seq %in% fatty_acid_genes,
         !is.na(pvalue), pvalue < sig_cutoff_p,
         log2FoldChange > 0,
         abs(log2FoldChange) > sig_cutoff_lfc) %>%
  pull(seq)
immune_sig <- res_df %>%
  filter(seq %in% immune_genes,
         !is.na(pvalue), pvalue < sig_cutoff_p,
         log2FoldChange < 0,
         abs(log2FoldChange) > sig_cutoff_lfc) %>%
  pull(seq)
length(fatty_acid_sig) #7
length(immune_sig) #15

vsd_baseline <- vst(dds_host.baseline, blind = FALSE)
vst_counts <- assay(vsd_baseline)
fatty_acid_present <- intersect(fatty_acid_sig, rownames(vst_counts))
immune_present     <- intersect(immune_sig, rownames(vst_counts))
length(fatty_acid_present) #9
length(immune_present) #19

#annotate the genes
iso2gene <- read.csv("../Data/apoculata_iso2gene.csv", stringsAsFactors = FALSE)
#with full name
iso2gene <- iso2gene %>%
  mutate(short_name = str_trim(str_extract(GO_Description, "^[^=]+(?= OS=)")),
         short_name = ifelse(is.na(short_name) | short_name == "", GO_Description, short_name),
         short_name = ifelse(is.na(short_name) | short_name == "", gene, short_name))
make_labels <- function(gene_ids) {
  ann <- iso2gene[match(gene_ids, iso2gene$gene), ]
  labs <- ann$short_name
  labs[is.na(labs)] <- gene_ids[is.na(labs)]   # unannotated -> raw ID
  make.unique(labs)}
#with abbreviation
iso2gene <- iso2gene %>%
  mutate(gene_abbreviation = str_extract(GO_Description, "(?<=\\bGN=)[^ ]+"),
         gene_abbreviation = ifelse(is.na(gene_abbreviation) | gene_abbreviation == "", gene, gene_abbreviation),
         gene_abbreviation = str_to_upper(gene_abbreviation))
make_labels <- function(gene_ids) {
  ann <- iso2gene[match(gene_ids, iso2gene$gene), ]
  labs <- ann$gene_abbreviation
  labs[is.na(labs)] <- gene_ids[is.na(labs)]   # unannotated -> raw ID
  make.unique(labs)}
fatty_acid_labels <- make_labels(fatty_acid_present)
immune_labels <- make_labels(immune_present)

annotation_col <- as.data.frame(colData(vsd_baseline)[, "State", drop = FALSE])
colnames(annotation_col) <- "Phenotype"
annotation_col$Phenotype <- factor(annotation_col$Phenotype, levels = c("Apo", "Sym"))
annotation_colors <- list(Phenotype = c(Apo = "wheat2", Sym = "tan4"))
sample_order <- rownames(annotation_col[order(annotation_col$Phenotype), , drop = FALSE])

fatty_matrix <- vst_counts[fatty_acid_present, sample_order, drop = FALSE]
rownames(fatty_matrix) <- fatty_acid_labels
immune_matrix <- vst_counts[immune_present, sample_order, drop = FALSE]
rownames(immune_matrix) <- immune_labels

# Calculate row Z-scores
row_zscore <- function(mat) {
  t(scale(t(mat)))
}

fatty_z <- row_zscore(fatty_matrix)
immune_z <- row_zscore(immune_matrix)

#use a shared symmetric scale
max_abs <- max(immune_z)

shared_breaks <- seq(-max_abs, max_abs, length.out = 101)
shared_colors <- colorRampPalette(c("#053061", "#4393C3", "#FFFFFF", "#D6604D", "#67001F"))(100)

rownames(fatty_z)[rownames(fatty_z) == "EVM.TU.AP9.2428"] <- "Acyl-CoA desaturase"

pheatmap(
  fatty_z,
  scale = "none",
  breaks = shared_breaks,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  annotation_col = annotation_col[sample_order, , drop = FALSE],
  annotation_colors = annotation_colors,
  color = shared_colors,
  border_color = NA,
  main = "Fatty acid oxidation & metabolic process",
  fontsize_row = 10
)

rownames(immune_z)[rownames(immune_z) == "EVM.TU.AP3.1109"] <- "APLF"

# order rows by hierarchical clustering (same approach as the interaction script)
immune_ord <- hclust(dist(immune_z))$order
immune_z   <- immune_z[immune_ord, , drop = FALSE]
gap_pos <- sum(annotation_col[sample_order, "Phenotype"] == levels(annotation_col$Phenotype)[1])

bi <- pheatmap(
  immune_z,
  scale = "none",
  breaks = shared_breaks,
  cluster_rows = FALSE,        # order already set above, so no dendrogram
  cluster_cols = FALSE,
  gaps_col = gap_pos,          # gap between White and Brown
  show_rownames = TRUE,
  show_colnames = FALSE,
  annotation_col = annotation_col[sample_order, , drop = FALSE],
  annotation_colors = annotation_colors,
  color = shared_colors,
  border_color = NA,
  #main = "Immune response",
  fontsize_row = 10
)

ggsave("../Figures/baseline_immune.svg", bi,
       width = 7.26, height = 3.18, device = "svg")

#----------Correlation: Vst counts vs. S:H ratio----------
#subset S:H ratio table to baseline samples only
baseline_samples <- colnames(dds_host.baseline)

sh_ratio_baseline <- symcheck %>%
  filter(Sample_ID %in% baseline_samples) %>%
  select(Sample_ID, Sym_Host_ratio, State) %>%
  mutate(log_ratio = log(Sym_Host_ratio))
nrow(sh_ratio_baseline) == length(baseline_samples)

vsd_baseline <- vst(dds_host.baseline, blind = FALSE)
vst_counts <- assay(vsd_baseline)
genes_of_interest <- immune_present #change to fatty_acid_present to explore related genes

#create long-format table: gene x sample expression + ratio ----
expr_long <- vst_counts[genes_of_interest, baseline_samples, drop = FALSE] %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "Sample_ID", values_to = "vst_expr") %>%
  left_join(sh_ratio_baseline, by = "Sample_ID") %>%
  left_join(iso2gene %>% select(gene, short_name), by = "gene") %>%
  mutate(label = ifelse(is.na(short_name) | short_name == "", gene, short_name))


#run this if you want gene names as abbreviation
expr_long <- vst_counts[genes_of_interest, baseline_samples, drop = FALSE] %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "Sample_ID", values_to = "vst_expr") %>%
  left_join(sh_ratio_baseline, by = "Sample_ID") %>%
  left_join(iso2gene %>% select(gene, gene_abbreviation), by = "gene") %>%
  mutate(label = ifelse(is.na(gene_abbreviation) | gene_abbreviation == "", gene, gene_abbreviation))

#Spearman correlation
cor_results <- expr_long %>%
  group_by(gene, label) %>%
  summarise(rho  = cor.test(vst_expr, log_ratio, method = "spearman", exact = FALSE)$estimate,
            pval = cor.test(vst_expr, log_ratio, method = "spearman", exact = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  arrange(pval)
print(cor_results, n = Inf)

#browse all the genes of interest together
cor_labels <- cor_results %>%
  mutate(stat_label = paste0("\u03c1 = ", round(rho, 2), "\np = ", format.pval(pval, digits = 2, eps = 0.001)))
ggplot(expr_long, aes(x = log_ratio, y = vst_expr)) +
  geom_point(aes(color = State), size = 2.5, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6) +
  geom_text(data = cor_labels, aes(x = -Inf, y = -Inf, label = stat_label),
            inherit.aes = FALSE, hjust = -0.1, vjust = -0.3, size = 3.5) +
  facet_wrap(~label, scales = "free_y") +
  scale_color_manual(values = c(Apo = "wheat2", Sym = "tan4")) +
  labs(x = expression(log[10]~"(Symbiont-to-host read ratio)"), y = "VST expression",
       title = "Gene expression vs. symbiont load (baseline samples)") +
  theme_bw(base_size = 11) +
  theme(strip.text = element_text(face = "bold"))

#just look at one gene
gene_to_plot <- "ARK-1"
one_gene <- expr_long %>%
  filter(label == gene_to_plot) %>%
  filter(is.finite(vst_expr), is.finite(log_ratio))
one_cor <- cor.test(one_gene$vst_expr, one_gene$log_ratio, method = "spearman", exact = FALSE)
one_label <- paste0("\u03c1 = ", round(unname(one_cor$estimate), 2), "\np = ", format.pval(one_cor$p.value, digits = 2, eps = 0.001))
ggplot(one_gene, aes(x = log_ratio, y = vst_expr)) +
  geom_point(aes(color = State), size = 5, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6) +
  annotate("text",x = -Inf, y = -Inf, label = one_label, hjust = -0.1, vjust = -0.3, size = 5) +
  scale_color_manual(values = c(Apo = "wheat2", Sym = "tan4")) +
  labs(x = expression(log[10]~"(Symbiont-to-host read ratio)"),
       y = "VST expression",
       title = gene_to_plot) +
  theme_bw(base_size = 11)

#check 

immune_baseline <- res_df %>%
  filter(seq %in% immune_sig)
res_state <- results (dds_host.Add, contrast=c("State", "Sym", "Apo"))
res_state_df <- as.data.frame(res_state) %>%
  tibble::rownames_to_column("seq")
immune_state <- res_state_df %>%
  filter(seq %in% immune_sig)
immune_baseline <- res_df %>%
  filter(seq %in% immune_sig)
res_state <- results (dds_host.Add, contrast=c("State", "Sym", "Apo"))
res_state_df <- as.data.frame(res_state) %>%
  tibble::rownames_to_column("seq")
immune_state <- res_state_df %>%
  filter(seq %in% immune_sig)
immune_sig_merged <- merge(
  immune_baseline,
  immune_state,
  by = "seq",
  suffixes = c("_baseline", "_state")
)


library(dplyr)
library(ggplot2)
library(ggrepel)
library(plotly)
library(htmlwidgets)
library(readr)

#----------Baseline vs State main effect: enrichment pattern----------

padj_cut <- 0.05

mwu_base  <- read.delim("../GO-MWU/MWU_BP_GO_baseline.comparison_signedP.csv", sep = " ", stringsAsFactors = FALSE)
mwu_state <- read.delim("../GO-MWU/MWU_BP_GO_state.comparison_signedP.csv",    sep = " ", stringsAsFactors = FALSE)

prep <- function(df) df %>% dplyr::select(term, name, delta.rank, p.adj)

# colors and legend labels for the categories that get plotted
cat_cols <- c(state_only    = "#E69F00",   # significant in State main effect only
              both_same     = "#B4B2A9",   # significant in both, same direction
              both_opposite = "black")     # significant in both, opposite direction

cat_labels <- c(state_only    = "State main effect only",
                both_same     = "Shared, same direction",
                both_opposite = "Shared, opposite direction")

# merge the two contrasts and classify each shared term
m_all <- inner_join(prep(mwu_base), prep(mwu_state),
                    by = "term", suffix = c("_base", "_state")) %>%
  mutate(
    sig_base  = p.adj_base  < padj_cut,
    sig_state = p.adj_state < padj_cut,
    same_sign = sign(delta.rank_base) == sign(delta.rank_state),
    category  = case_when(
      sig_base & sig_state & same_sign  ~ "both_same",
      sig_base & sig_state & !same_sign ~ "both_opposite",
      sig_state & !sig_base             ~ "state_only",
      TRUE                              ~ "background"
    )
  )

# correlation uses ALL shared terms
spear <- suppressWarnings(cor.test(m_all$delta.rank_base, m_all$delta.rank_state, method = "spearman"))
message(sprintf("%d shared terms, Spearman rho = %.2f (p = %.2g)",
                nrow(m_all), spear$estimate, spear$p.value))

# plotting data: only terms with padj < 0.05 (in State main effect, or in both)
m <- m_all %>%
  filter(category != "background") %>%
  mutate(category = factor(category, levels = names(cat_cols))) %>%
  arrange(category)   # opposite-direction terms drawn on top

print(table(m$category))

# shared base theme (same as the heat/light/dark plots)
base_theme <- theme_minimal() +
  theme(
    plot.title = element_blank(),
    axis.ticks = element_line(linewidth = 1),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text  = element_text(size = 12),
    panel.grid.major = element_line(color = scales::alpha("grey", 0.05), linewidth = 0.3),
    panel.grid.minor = element_blank(),
    axis.line = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    legend.position = "none"
  )

# base plot without labels, reused for the static and interactive versions
build_base <- function(data, tooltip = FALSE) {
  ggplot(data, aes(x = delta.rank_base, y = delta.rank_state)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
    geom_abline(slope = 1, intercept = 0, color = "grey40", linetype = "dotted", linewidth = 0.8) +
    {if (tooltip) geom_point(aes(fill = category, text = txt),
                             alpha = 0.9, shape = 21, color = "black", size = 3.5)
      else         geom_point(aes(fill = category),
                              alpha = 0.9, shape = 21, color = "black", size = 3.5)} +
    scale_fill_manual(values = cat_cols, labels = cat_labels, name = NULL) +
    labs(x = expression(bold("Delta rank (Baseline)")),
         y = expression(bold("Delta rank (State main effect)"))) +
    base_theme
}

#----------1. Static plot----------
p_static <- build_base(m) +
  geom_text_repel(data = filter(m, category %in% c("state_only", "both_opposite")),
                  aes(label = name_base,
                      color = ifelse(category == "both_opposite", "black", "#B87A00")),
                  size = 3, max.overlaps = Inf,
                  box.padding = 0.4, min.segment.length = 0,
                  segment.color = "gray50", show.legend = FALSE) +
  scale_color_identity()

print(p_static)
ggsave("../Figures/Baseline vs State main effect.svg", p_static,
       width = 6.91, height = 5.77, units = "in", device = "svg")#----------2. Interactive plotly plot----------

m_int <- m %>%
  mutate(txt = paste0("<b>", name_base, "</b>",
                      "<br>", cat_labels[as.character(category)],
                      "<br>Delta rank baseline: ", round(delta.rank_base, 1),
                      "<br>Delta rank State: ",    round(delta.rank_state, 1),
                      "<br>padj baseline: ", signif(p.adj_base, 2),
                      "<br>padj State: ",    signif(p.adj_state, 2)))

p_int <- build_base(m_int, tooltip = TRUE) +
  theme(legend.position = "right")

p_plotly <- ggplotly(p_int, tooltip = "text") %>%
  layout(legend = list(title = list(text = "")))

p_plotly
saveWidget(p_plotly, "../Figures/Baseline_vs_State_main_effect.html", selfcontained = TRUE)

#----------Table of terms by category----------
term_table <- m %>%
  transmute(category = cat_labels[as.character(category)], term, name = name_base,
            delta.rank_base, delta.rank_state, p.adj_base, p.adj_state)
print(term_table, n = Inf)
write_csv(term_table, "baseline_vs_state_terms.csv")