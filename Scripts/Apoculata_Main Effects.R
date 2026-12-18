#Astrangia poculata heat & light: Main effects of each treatment
#This script was used to investigate the individual effects of heat and light treatments on gene expression
#by Mu-Han Chen December 2026
#Note: In this script: Apo = white corals, Sym = brown corals, State = Phenotype


library(tidyverse)
library(patchwork)
library(ggplot2)
library(forcats)
library(ggrepel)

#----------Upset Plot: Comparison of shared and unique Go terms----------

infiles <- c("Heat" = "../GO-MWU/MWU_BP_GO_heat_signedP.csv",
             "High light" = "../GO-MWU/MWU_BP_GO_high.light_signedP.csv",
             "Dark" = "../GO-MWU/MWU_BP_GO_dark_signedP.csv")
file_delim      <- " "
padj_cutoff     <- 0.05
split_direction <- FALSE 
min_size        <- 1

col_shared <- "black"
col_unique <- "#B4B2A9"

cond_names <- names(infiles)
go <- imap_dfr(infiles, function(f, cond) {
  read_delim(f, delim = file_delim, quote = "\"", show_col_types = FALSE) %>%
    transmute(
      condition   = cond,
      ID          = term,
      Description = name,
      delta.rank  = as.numeric(delta.rank),
      p.adjust    = as.numeric(p.adj)
    )
}) %>%
  # FIX: GO-MWU can give the same merged term (e.g. "GO:0022618;GO:0071826") a
  # different representative name in different runs. Use ONE description per ID
  # so the same term is never split into separate rows in the membership table.
  group_by(ID) %>%
  mutate(Description = dplyr::first(Description)) %>%
  ungroup()

go_sig <- go %>%
  filter(p.adjust < padj_cutoff) %>%
  mutate(condition = if (split_direction) {
    paste(condition, if_else(delta.rank > 0, "up", "down"))
  } else condition) %>%
  distinct(condition, ID, .keep_all = TRUE)

set_names <- if (split_direction) {
  as.vector(rbind(paste(cond_names, "up"), paste(cond_names, "down")))
} else cond_names

membership <- go_sig %>%
  mutate(present = TRUE) %>%
  dplyr::select(ID, Description, condition, present) %>%
  pivot_wider(names_from = condition, values_from = present,
              values_fill = FALSE)

for (s in set_names) if (!s %in% names(membership)) membership[[s]] <- FALSE

# sanity check: every term must appear in exactly one row
stopifnot(!any(duplicated(membership$ID)))

combos <- membership %>%
  dplyr::count(across(all_of(set_names)), name = "n") %>%
  filter(n >= min_size) %>%
  arrange(desc(n)) %>%
  mutate(
    x      = row_number(),
    n_sets = rowSums(across(all_of(set_names))),
    type   = if_else(n_sets > 1, "Shared", "Unique")
  )

set_sizes <- tibble(
  set = factor(set_names, levels = rev(set_names)), 
  n   = colSums(membership[, set_names])
)

p_bars <- ggplot(combos, aes(x, n, fill = type)) +
  geom_col(width = 0.6, colour = "black", linewidth = 0.4) +
  geom_text(aes(label = n), vjust = -0.4, size = 6) +             
  scale_fill_manual(values = c(Shared = col_shared, Unique = col_unique), name = NULL) +
  scale_x_continuous(expand = expansion(add = 0.6)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(y = "GO terms per intersection") +
  theme_classic(base_size = 16) +                                    
  theme(axis.title.x = element_blank(),
        axis.text.x  = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x  = element_line(colour = "black", linewidth = 0.5),
        axis.text.y  = element_text(colour = "black"),
        legend.position = "top",
        legend.justification = "right")

matrix_long <- combos %>%
  dplyr::select(x, all_of(set_names)) %>%
  pivot_longer(-x, names_to = "set", values_to = "member") %>%
  mutate(y = match(set, rev(set_names)))   

links <- matrix_long %>%
  filter(member) %>%
  group_by(x) %>%
  summarise(ymin = min(y), ymax = max(y), .groups = "drop") %>%
  filter(ymax > ymin)

p_matrix <- ggplot() +
  geom_segment(data = links, aes(x = x, xend = x, y = ymin, yend = ymax), linewidth = 1) +
  geom_point(data = matrix_long, aes(x, y, colour = member), size = 4) +
  scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey85"), guide = "none") +
  scale_x_continuous(expand = expansion(add = 0.6)) +
  scale_y_continuous(breaks = seq_along(set_names), labels = rev(set_names),
                     expand = expansion(add = 0.6)) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.title = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(colour = "black", size = 16))

p_sets <- ggplot(set_sizes, aes(n, set, fill = set)) +
  geom_col(width = 0.5) +
  geom_text(aes(label = n), hjust = 1.2, size = 5, colour = "black") +   
  scale_fill_manual(values = c("Heat" = "palevioletred1", "Dark" = "navy", "High light" = "steelblue1"),
                    guide = "none") +
  scale_x_reverse(expand = expansion(mult = c(0.3, 0))) +               
  labs(x = "Total enriched terms") +
  theme_classic(base_size = 16) +
  theme(axis.title.y = element_blank(),
        axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y  = element_blank(),
        axis.text.x  = element_text(colour = "black"))

p <- (plot_spacer() + p_bars + p_sets + p_matrix) +
  plot_layout(ncol = 2, widths = c(1, 3), heights = c(3, 0.6 * length(set_names)))

print(p)

ggsave("../Figures/GO term Upset Plot.svg", p, width = 10, height = 5, units = "in", device = "svg")

term_table <- membership %>%
  mutate(intersection = pmap_chr(
    across(all_of(set_names)),
    function(...) paste(set_names[c(...)], collapse = " + ")
  )) %>%
  dplyr::select(intersection, ID, Description) %>%
  arrange(intersection, ID)

write_csv(term_table, "go_terms_by_intersection.csv")
term_table %>% dplyr::count(intersection, sort = TRUE) %>% print()


#----------Bubble Plot: compare top GO terms----------

files <- c(
  Heat       = "../GO-MWU/MWU_BP_GO_Heat_signedP.csv",
  `High Light` = "../GO-MWU/MWU_BP_GO_High.Light_signedP.csv",
  Dark       = "../GO-MWU/MWU_BP_GO_Dark_signedP.csv"
)
padj_cut <- 0.05
top_n    <- 5     # top terms per effect/direction used to build the term list

all_mwu <- imap_dfr(files, ~ read.table(.x, header = TRUE, sep = " ", quote = "\"",
                                        check.names = FALSE, comment.char = "",
                                        stringsAsFactors = FALSE) %>%
                      mutate(effect = .y)) %>%
  # same fix: one name per term, so a merged term is one row in the bubble plot
  group_by(term) %>%
  mutate(name = dplyr::first(name)) %>%
  ungroup()

# terms to show = union of the top significant terms from each effect and direction
keep_terms <- all_mwu %>%
  filter(p.adj < padj_cut) %>%
  mutate(dir = sign(delta.rank)) %>%
  group_by(effect, dir) %>%
  slice_min(p.adj, n = top_n, with_ties = FALSE) %>%
  pull(name) %>% unique()

plot_dat <- all_mwu %>%
  filter(name %in% keep_terms) %>%
  mutate(
    neglogP = -log10(p.adj),
    sig     = p.adj < padj_cut,
    effect  = factor(effect, levels = names(files))
  )

# order terms by direction/strength (here: mean signed value across effects)
term_order <- plot_dat %>%
  group_by(name) %>%
  summarise(s = sum(sign(delta.rank) * neglogP * sig)) %>%
  arrange(s) %>% pull(name)
plot_dat$name <- factor(plot_dat$name, levels = term_order)

GO_bubble <- ggplot(filter(plot_dat, sig), aes(x = effect, y = name)) +
  geom_point(aes(size = neglogP, colour = delta.rank)) +
  scale_colour_gradient2(low = "navy", mid = "grey90", high = "red3",
                         midpoint = 0,
                         limits = c(-1, 1) * quantile(abs(plot_dat$delta.rank[plot_dat$sig]), 0.9),
                         oob = scales::squish,
                         name = "delta rank") +
  scale_size_continuous(range = c(2, 8), name = expression(-log[10]~padj)) +
  # grey crosses show where a term was tested but not significant
  #geom_point(data = filter(plot_dat, !sig), shape = 4, size = 1.5, colour = "grey70") +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 14) +
  theme(axis.text  = element_text(colour = "black"),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),  # thinner, lighter
        panel.grid.minor = element_blank())
GO_bubble
ggsave("../Figures/GO Bubble_Main effects.svg", GO_bubble, width = 7, height = 7, units = "in", device = "svg")

#----------Compare enrichment pattern of shared terms----------

padj_cut <- 0.05

trt_cols <- c("Heat"       = "palevioletred1",
              "Dark"       = "navy",
              "High Light" = "steelblue1")

mwu_heat <- read.csv("../GO-MWU/MWU_BP_GO_Heat_signedP.csv", sep="")    
mwu_high.light <- read.csv("../GO-MWU/MWU_BP_GO_High.Light_signedP.csv", sep="")    
mwu_dark <- read.csv("../GO-MWU/MWU_BP_GO_Dark_signedP.csv", sep="")    


prep <- function(df) df %>% dplyr::select(term, name, delta.rank, p.adj)
mwu_list <- list("Heat" = prep(mwu_heat),
                 "High Light" = prep(mwu_high.light),
                 "Dark" = prep(mwu_dark))

plot_pair <- function(nameA, nameB) {
  
  m <- inner_join(mwu_list[[nameA]], mwu_list[[nameB]],
                  by = "term", suffix = c("_A", "_B")) %>%
    mutate(
      sigA      = p.adj_A < padj_cut,
      sigB      = p.adj_B < padj_cut,
      same_sign = sign(delta.rank_A) == sign(delta.rank_B),
      category  = case_when(
        sigA & sigB & same_sign  ~ "both_same",
        sigA & sigB & !same_sign ~ "both_opposite",
        sigA | sigB              ~ "one_only",
        TRUE                     ~ "background"
      )
    )
  
  spear <- suppressWarnings(cor.test(m$delta.rank_A, m$delta.rank_B, method = "spearman"))
  both  <- filter(m, sigA, sigB)
  message(sprintf("%s vs %s: %d shared terms, Spearman rho = %.2f (p = %.2g); sig in both = %d (%d same, %d opposite)",
                  nameA, nameB, nrow(m), spear$estimate, spear$p.value,
                  nrow(both), sum(both$same_sign), sum(!both$same_sign)))
  
  shared <- filter(m, category %in% c("both_same", "both_opposite")) %>%
    mutate(fill_group = case_when(
      category == "both_same" ~ "same",
      delta.rank_A > 0        ~ nameA,
      TRUE                    ~ nameB
    ))
  
  p <- ggplot(shared, aes(x = delta.rank_A, y = delta.rank_B)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
    geom_abline(slope = 1, intercept = 0, color = "grey40", linetype = "dotted", linewidth = 0.8) +
    geom_point(aes(fill = fill_group),
               alpha = 0.9, shape = 21, color = "black", size = 3.5) +
    scale_fill_manual(values = c(same = "#B4B2A9", trt_cols)) +
    geom_text_repel(data = filter(shared, category == "both_opposite"),
                    aes(label = name_A), size = 3, color = "black", max.overlaps = 20) +
    labs(x = bquote(bold("Delta rank (" * .(tolower(nameA)) * ")")),
         y = bquote(bold("Delta rank (" * .(tolower(nameB)) * ")"))) +
    theme_minimal() +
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
  
  opp <- shared %>% filter(category == "both_opposite") %>%
    transmute(comparison = paste(nameA, "vs", nameB), term, name = name_A,
              positive_in = fill_group,
              delta.rank_A, delta.rank_B, p.adj_A, p.adj_B)
  
  list(plot = p, opposite = opp)
}

res_hl <- plot_pair("Heat", "High Light")
res_hd <- plot_pair("Heat", "Dark")
res_ld <- plot_pair("High Light", "Dark")

print(res_hl$plot)
print(res_hd$plot)
print(res_ld$plot)

ggsave("../Figures/Heat vs High Light.svg", res_hl$plot, width = 7, height = 4, units = "in", device = "svg")

opp_terms <- bind_rows(res_hl$opposite, res_hd$opposite, res_ld$opposite)
print(opp_terms, n = Inf)
write_csv(opp_terms, "go_opposite_enrichment_terms.csv")

#---------- Unique GO terms per main effect: top 10 up / down ----------
library(tidyverse)

# ---- Settings (edit here) ---------------------------------------------------
padj_cut     <- 0.05        # significance call (corrected p-value)
top_n        <- 10          # per direction, per condition
sig_gene_cut <- -log10(0.05) # gene counts as "in the group" if |value| >= this
x_var        <- "signed_p"   # "signed_p" = direction * -log10(pval); "delta.rank" = delta rank
#bar_col      <- "grey30"
bar_cols <- c(
  "Heat"       = "palevioletred1",
  "High Light" = "steelblue1",
  "Dark"       = "navy"
)
# GO-MWU results tables (one row per term)
mwu_files <- c(Heat         = "../GO-MWU/MWU_BP_GO_heat_signedP.csv",
               `High Light` = "../GO-MWU/MWU_BP_GO_high.light_signedP.csv",
               Dark         = "../GO-MWU/MWU_BP_GO_dark_signedP.csv")

# GO-MWU per-gene tables (tab-delimited; need columns `name` and `value`)
gene_tbl_files <- c(Heat         = "../GO-MWU/BP_GO_Heat_signedP.csv",
                    `High Light` = "../GO-MWU/BP_GO_High.Light_signedP.csv",
                    Dark         = "../GO-MWU/BP_GO_Dark_signedP.csv")

# ---- 1. Load and find terms significant in ONE condition only ---------------
all_mwu <- imap_dfr(mwu_files, ~ read.table(.x, header = TRUE, sep = " ", quote = "\"",
                                            check.names = FALSE, comment.char = "",
                                            stringsAsFactors = FALSE) %>%
                      mutate(effect = .y))

sig <- all_mwu %>% filter(p.adj < padj_cut)

unique_terms <- sig %>%
  group_by(term) %>%
  filter(n_distinct(effect) == 1) %>%      # significant (padj) in exactly one condition
  ungroup() %>%
  mutate(direction = if_else(delta.rank > 0, "Up", "Down"),
         neglogP   = -log10(pval),         # raw p-value, as in the immune/stress figure
         signed_p  = sign(delta.rank) * neglogP)

cat("\nUnique significant terms per condition and direction:\n")
unique_terms %>% dplyr::count(effect, direction) %>% print()

cat("\nUnique terms with padj == 0:", sum(unique_terms$p.adj == 0),
    "| with pval == 0:", sum(unique_terms$pval == 0), "\n")

write_csv(unique_terms %>% dplyr::select(effect, direction, term, name, delta.rank, pval, p.adj),
          "go_unique_terms_all.csv")

# ---- 2. Top N up and down per condition (ranked by p-value) -----------------
top_terms <- unique_terms %>%
  group_by(effect, direction) %>%
  slice_min(pval, n = top_n, with_ties = FALSE) %>%
  ungroup()

# ---- 3. Gene counts for bar labels (k / N) ----------------------------------
# N = genes annotated with the term; k = those significant in the term's direction.
# If the per-gene tables can't be read, the plots are drawn without labels.
count_group <- function(cond) {
  g <- read_tsv(gene_tbl_files[[cond]], show_col_types = FALSE)
  stopifnot(all(c("name", "value") %in% names(g)))
  g %>%
    mutate(value = as.numeric(value)) %>%
    inner_join(top_terms %>% filter(effect == cond) %>% dplyr::select(name, direction),
               by = "name") %>%
    group_by(name, direction) %>%
    summarise(n_term = n(),
              n_grp  = sum(abs(value) >= sig_gene_cut &
                             ((direction == "Up" & value > 0) |
                                (direction == "Down" & value < 0))),
              .groups = "drop") %>%
    mutate(effect = cond)
}

counts <- tryCatch(map_dfr(names(gene_tbl_files), count_group),
                   error = function(e) {
                     message("Gene counts skipped: ", conditionMessage(e))
                     NULL })
has_labels <- !is.null(counts)

if (has_labels) {
  top_terms <- top_terms %>%
    left_join(counts, by = c("name", "direction", "effect")) %>%
    mutate(label = paste0(replace_na(n_grp, 0L), "/", n_term))
}

write_csv(top_terms %>% dplyr::select(effect, direction, term, name, delta.rank, pval, p.adj,
                                      any_of(c("n_grp", "n_term"))),
          "go_unique_terms_top.csv")

# ---- 4. Plot function (same style as the immune/stress figure) --------------
x_lab <- if (x_var == "signed_p") {
  "\u2190 Down      P value (\u2212log10)      Up \u2192"
} else {
  "\u2190 Down      Delta rank      Up \u2192"
}

make_plot <- function(cond) {
  d <- top_terms %>%
    filter(effect == cond) %>%
    mutate(x = .data[[x_var]]) %>%
    arrange(x) %>%
    mutate(name = factor(name, levels = name))   # most positive at top, most negative at bottom
  
  p <- ggplot(d, aes(x = x, y = name)) +
    #geom_col(fill = bar_col, width = 0.8) +
    geom_col(fill = bar_cols[[cond]], width = 0.8) +
    geom_vline(xintercept = 0, colour = "black", linewidth = 0.5) +
    scale_x_continuous(labels = function(v) abs(v),
                       expand = expansion(mult = 0.03)) +
    labs(x = x_lab, y = NULL) +
    theme_classic(base_size = 14) +
    theme(axis.text   = element_text(color = "black", size = 12),
          axis.ticks  = element_line(linewidth = 0.8),
          plot.title  = element_blank())
  
  if (has_labels) {
    p <- p + geom_text(aes(label = label, hjust = if_else(x > 0, 1.1, -0.1)),
                       color = "white", size = 4)
  }
  p
}

# ---- 5. Make the figures (nothing is saved here) ----------------------------
p_heat  <- make_plot("Heat")
p_high  <- make_plot("High Light")
p_dark  <- make_plot("Dark")

p_heat
p_high
p_dark

ggsave("../Figures/GO unique terms_Heat.svg",       p_heat, width = 10.35, height = 5.47, units = "in", device = "svg")
ggsave("../Figures/GO unique terms_High_Light.svg", p_high, width = 12.09, height = 5.47, units = "in", device = "svg")
ggsave("../Figures/GO unique terms_Dark.svg",       p_dark, width = 12.09, height = 5.47, units = "in", device = "svg")
