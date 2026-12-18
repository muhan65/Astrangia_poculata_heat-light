#Astrangia poculata heat & light: Interactive effects on gene expression
#This script was used to examine interactive effects of symbiosis and treatments
#by Mu-Han Chen December 2026
#Note: In this script: Apo = white corals, Sym = brown corals, State = Phenotype
#"brown" module = "heat-light" module, "yellow" module = "darkness" module


library(dplyr)
library(stringr)
library(tibble)
library(pheatmap)
library(DESeq2)
library(ggplot2)

sig_cutoff_p   <- 0.05
sig_cutoff_lfc <- 0.5
term_padj      <- 0.05

module_name <- "brown"
module_file <- "../GO-MWU/BP_brown_fisher_Aug26.csv"

label_overrides <- c("EVM.TU.AP9.1190" = "PPIase")

rep_terms <- c("nucleotide-excision repair",
               "nucleotide-excision repair, DNA incision",
               "nucleotide-excision repair, DNA gap filling",
               "transcription-coupled nucleotide-excision repair",
               "error-prone translesion synthesis")

group_defs <- list(
  "Cell cycle" = list(pattern = "cell cycle|checkpoint", exclude = "meiotic|meiosis"),
  "DNA repair" = list(terms   = rep_terms),
  "Stress"     = list(pattern = "stress|protein folding"),
  "Immune"     = list(pattern = "immune|NF.kappaB"))

heat_track <- list(Heat = c(Heat = "palevioletred1"))
dark_track <- list(Dark = c(Dark = "navy"))

load("dds.RData")
load("res.RData")

iso2gene <- read.csv("../Data/apoculata_iso2gene.csv", stringsAsFactors = FALSE) %>%
  mutate(gene_abbreviation = str_extract(GO_Description, "(?<=\\bGN=)[^ ]+"),
         gene_abbreviation = ifelse(is.na(gene_abbreviation) | gene_abbreviation == "",
                                    gene, gene_abbreviation),
         gene_abbreviation = str_to_upper(gene_abbreviation))

make_labels <- function(gene_ids) {
  labs <- iso2gene$gene_abbreviation[match(gene_ids, iso2gene$gene)]
  labs[is.na(labs)] <- gene_ids[is.na(labs)]      # unannotated -> raw ID
  
  ov  <- setNames(label_overrides, str_to_upper(names(label_overrides)))
  hit <- str_to_upper(gene_ids) %in% names(ov)
  labs[hit] <- ov[str_to_upper(gene_ids[hit])]
  
  make.unique(labs)
}

module_df    <- read.csv(module_file, sep = "\t")
module_genes <- module_df %>% filter(value == 1) %>% pull(seq) %>% unique()
cat(module_name, "module:", length(module_genes), "genes\n")

contrasts <- list(
  HxHL = list(
    res = as.data.frame(res_HxHL) %>% rownames_to_column("seq"),
    mwu = read.csv("../GO-MWU/MWU_BP_GO_HxHL_signedP.csv", sep = "")   %>% mutate(name = trimws(name)),
    go  = read.csv("../GO-MWU/BP_GO_HxHL_signedP.csv",     sep = "\t") %>% mutate(name = trimws(name)),
    lfc = list("Control Light" = res_control.light_heat,
               "High Light"    = res_high.light_heat),
    ann_name = "Light",
    ann_cols = c("Control Light" = "royalblue2", "High Light" = "steelblue1"),
    tracks   = heat_track),                              # Heat, Light
  
  SxH = list(
    res = as.data.frame(res_SxH) %>% rownames_to_column("seq"),
    mwu = read.csv("../GO-MWU/MWU_BP_GO_SxH_signedP.csv", sep = "")   %>% mutate(name = trimws(name)),
    go  = read.csv("../GO-MWU/BP_GO_SxH_signedP.csv",     sep = "\t") %>% mutate(name = trimws(name)),
    lfc = list("White" = res_Apo_heat,
               "Brown" = res_Sym_heat),
    ann_name = "Phenotype",
    ann_cols = c("White" = "wheat2", "Brown" = "tan4"),
    tracks   = heat_track),                              # Heat, Phenotype
  
  SxD = list(
    res = as.data.frame(res_SxD) %>% rownames_to_column("seq"),
    mwu = read.csv("../GO-MWU/MWU_BP_GO_SxD_signedP.csv", sep = "")   %>% mutate(name = trimws(name)),
    go  = read.csv("../GO-MWU/BP_GO_SxD_signedP.csv",     sep = "\t") %>% mutate(name = trimws(name)),
    lfc = list("White" = res_Apo_dark,
               "Brown" = res_Sym_dark),
    ann_name = "Phenotype",
    ann_cols = c("White" = "wheat2", "Brown" = "tan4"),
    tracks   = dark_track),                              # Dark, Phenotype
  
  HxD = list(
    res = as.data.frame(res_HxD) %>% rownames_to_column("seq"),
    mwu = read.csv("../GO-MWU/MWU_BP_GO_HxD_signedP.csv", sep = "")   %>% mutate(name = trimws(name)),
    go  = read.csv("../GO-MWU/BP_GO_HxD_signedP.csv",     sep = "\t") %>% mutate(name = trimws(name)),
    lfc = list("Control Light" = res_control.light_heat,
               "Dark"    = res_dark_heat),
    ann_name = "Light",
    ann_cols = c("Control Light" = "royalblue2", "Dark" = "navy"),
    tracks   = heat_track), 
  
  SxHxD = list(
    res = as.data.frame(res_SxHxD) %>% rownames_to_column("seq"),
    mwu = read.csv("../GO-MWU/MWU_BP_GO_SxHxD_signedP.csv", sep = "")   %>% mutate(name = trimws(name)),
    go  = read.csv("../GO-MWU/BP_GO_SxHxD_signedP.csv",     sep = "\t") %>% mutate(name = trimws(name)),
    lfc = list("White" = res_Apo_heat_dark,
               "Brown" = res_Sym_heat_dark),
    ann_name = "Phenotype",
    ann_cols = c("White" = "wheat2", "Brown" = "tan4"),
    tracks   = c(heat_track, dark_track)))               # Heat, Dark, Phenotype

get_genes <- function(group, contrast, direction) {
  stopifnot(direction %in% c("up", "down"))
  def <- group_defs[[group]]
  cfg <- contrasts[[contrast]]
  
  if (!is.null(def$terms)) {
    keep <- cfg$mwu$name %in% def$terms
  } else {
    keep <- grepl(def$pattern, cfg$mwu$name, ignore.case = TRUE)
    if (!is.null(def$exclude)) keep <- keep & !grepl(def$exclude, cfg$mwu$name, ignore.case = TRUE)
  }
  term_ids <- cfg$mwu$term[keep & cfg$mwu$p.adj < term_padj]
  
  sig <- cfg$res %>% filter(!is.na(pvalue), pvalue < sig_cutoff_p)
  sig <- if (direction == "up") filter(sig, log2FoldChange >  sig_cutoff_lfc)
  else                       filter(sig, log2FoldChange < -sig_cutoff_lfc)
  
  cfg$go %>% filter(term %in% term_ids, seq %in% sig$seq) %>% pull(seq) %>% unique()
}

make_blocks <- function(contrast, groups, direction = "up", priority = groups) {
  if (length(direction) == 1) direction <- setNames(rep(direction, length(groups)), groups)
  
  blocks <- lapply(groups, function(g) get_genes(g, contrast, direction[[g]]))
  names(blocks) <- groups
  
  seen <- c()
  for (g in priority) {
    blocks[[g]] <- setdiff(blocks[[g]], seen)
    seen <- c(seen, blocks[[g]])
  }
  
  cat(contrast, "-", paste0(names(blocks), " (", direction[names(blocks)], "): ", lengths(blocks),
                            collapse = " | "), "\n")
  blocks
}

plot_heatmap <- function(blocks, contrast, bold_module = TRUE) {
  cfg <- contrasts[[contrast]]
  
  blocks <- lapply(blocks, function(g) intersect(g, rownames(dds_host)))
  ids    <- unlist(blocks, use.names = FALSE)
  block  <- rep(names(blocks), lengths(blocks))
  if (length(ids) == 0) stop("No genes to plot")
  
  lfc <- do.call(cbind, lapply(cfg$lfc, function(r) r[ids, "log2FoldChange"]))
  rownames(lfc) <- ids
  
  ok    <- apply(lfc, 1, function(x) all(is.finite(x)))
  lfc   <- lfc[ok, , drop = FALSE]
  block <- block[ok]
  
  ord <- c()
  for (b in names(blocks)) {
    rows <- which(block == b)
    if (length(rows) > 2) rows <- rows[hclust(dist(lfc[rows, ]))$order]
    ord <- c(ord, rows)
  }
  lfc   <- lfc[ord, , drop = FALSE]
  block <- block[ord]
  gaps  <- head(cumsum(rle(block)$lengths), -1)   
  
  in_module <- rownames(lfc) %in% module_genes
  labs      <- make_labels(rownames(lfc))
  rownames(lfc) <- labs
  labels_row <- if (bold_module) {
    as.expression(lapply(seq_along(labs), function(i)
      if (in_module[i]) bquote(bold(.(labs[i]))) else bquote(plain(.(labs[i])))))
  } else labs
  cat(nrow(lfc), "genes,", sum(in_module), "in", module_name, "module\n")
  
  tracks <- cfg$tracks
  
  annotation_col <- data.frame(row.names = colnames(lfc))
  for (tr in names(tracks))
    annotation_col[[tr]] <- factor(names(tracks[[tr]]), levels = names(tracks[[tr]]))
  annotation_col[[cfg$ann_name]] <- factor(colnames(lfc), levels = colnames(lfc))
  
  annotation_colors <- tracks
  annotation_colors[[cfg$ann_name]] <- cfg$ann_cols
  
  lim <- max(abs(lfc))
  
  ht <- pheatmap(lfc,
                 scale = "none",
                 breaks = seq(-lim, lim, length.out = 101),
                 color = colorRampPalette(c("#053061", "#4393C3", "#FFFFFF",
                                            "#D6604D", "#67001F"))(100),
                 cluster_rows = FALSE,           # order set above
                 cluster_cols = FALSE,
                 gaps_col = 1,
                 gaps_row = gaps,
                 labels_row = labels_row,
                 show_colnames = FALSE,
                 annotation_col = annotation_col,
                 annotation_colors = annotation_colors,
                 border_color = NA,
                 fontsize_row = 10)
  
  invisible(ht)
}

# HxHL: cell cycle + DNA repair, up (a gene in both stays in DNA repair)
blocks <- make_blocks("HxHL", c("Cell cycle", "DNA repair"), direction = "up",
                      priority = c("DNA repair", "Cell cycle"))
ht <- plot_heatmap(blocks, "HxHL")
ggsave("../Figures/HxHL_cellcycle_repair.svg", ht$gtable,
       width = 5.63, height = 4.85, device = "svg")

# HxHL: immune, down
blocks <- make_blocks("HxHL", "Immune", direction = "down")
ht <- plot_heatmap(blocks, "HxHL")
ggsave("../Figures/Heatmap_HxHL_immune.svg", ht$gtable,
       width = 5.63, height = 1.65, device = "svg")

# SxH: cell cycle + DNA repair, up
blocks <- make_blocks("SxH", c("Cell cycle"), direction = "up")
ht <- plot_heatmap(blocks, "SxH")
ggsave("../Figures/SxH_cellcycle.svg", ht$gtable,
       width = 5.63, height = 4.35, device = "svg")

# SxH: immune, down
blocks <- make_blocks("SxH", "Immune", direction = "down")
ht <- plot_heatmap(blocks, "SxH")
ggsave("../Figures/SxH_immune_down.svg", ht$gtable,
       width = 5.63, height = 2.20, device = "svg")

# SxD: stress, down (long label for the renamed gene: wider figure)
blocks <- make_blocks("SxD", "Stress", direction = "down")
ht <- plot_heatmap(blocks, "SxD")
ggsave("../Figures/SxD_stress_down.svg", ht$gtable,
       width = 5.63, height = 2.67, device = "svg")

# HxD: cell cycle, up
blocks <- make_blocks("HxD", "Cell cycle", direction = "up")
ht <- plot_heatmap(blocks, "HxD")
ggsave("../Figures/HxD_cellcycle.svg", ht$gtable,
       width = 5.63, height = 1.20, device = "svg")


# SxHxD: stress, down
blocks <- make_blocks("SxHxD", "Stress", direction = "down")
ht <- plot_heatmap(blocks, "SxHxD")
ggsave("../Figures/SxHxD_stress_down.svg", ht$gtable,
       width = 5.63, height = 4.75, device = "svg")
