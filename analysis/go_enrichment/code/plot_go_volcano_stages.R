#!/usr/bin/env Rscript
# Supplementary Figure S3: GO enrichment volcano for stage-specific DE genes (13,894-gene background).
# Each point is a BP term over-represented (fold enrichment > 1) in the up- or down-regulated genes of a stage.
#   x = signed log2 fold enrichment: +log2(observed/expected) for terms from UP-regulated genes (right),
#       -log2(observed/expected) for terms from DOWN-regulated genes (left).  topGO tests over-representation only,
#       so under-represented terms (fold <= 1) are not shown.
#   y = -log10 topGO weight01 p.
# Thresholds: |x| >= 1 (two-fold enrichment) and p < P_CUT. Points inside either threshold are grey.
# Outside them: dark blue = FDR < 0.05 (numbered; key in the caption); light blue = p < P_CUT but FDR >= 0.05.
# Usage: Rscript plot_go_volcano_stages.R <results/BP dir> <output prefix> [P_CUT, default 0.05]
suppressPackageStartupMessages({library(ggplot2); library(ggrepel); library(dplyr); library(readr)})
args <- commandArgs(TRUE); indir <- args[1]; out <- args[2]
p_cut <- if (length(args) >= 3) as.numeric(args[3]) else 0.05
fe_cut <- 1
stages <- c(stage1 = "Stage 1 (6 hpa)", stage2 = "Stage 2 (48-72 hpa)", stage3 = "Stage 3 (7 dpa)")
methods <- c(HO = "HO (homology)", T5 = "T5 (ProtT5-first)", AGG = "AGG (homology-first)")
d <- bind_rows(lapply(names(stages), function(s) bind_rows(lapply(c("up", "down"), function(dir)
  bind_rows(lapply(names(methods), function(m) {
    f <- file.path(indir, sprintf("%s_%s_%s_BP.tsv", s, dir, m))
    if (!file.exists(f)) return(NULL)
    read_tsv(f, show_col_types = FALSE) %>% mutate(stage = stages[[s]], direction = dir, method = methods[[m]])
  }))))))
nominal_lab <- sprintf("p < %s, FDR ≥ 0.05", format(p_cut))
d <- d %>% filter(Significant >= 1, Expected > 0, Significant > Expected) %>%
  mutate(log2FE = log2(Significant / Expected),
         x = ifelse(direction == "up", log2FE, -log2FE),
         y = -log10(pmax(weight01_fisher, 1e-30)),
         passes = log2FE >= fe_cut & weight01_fisher < p_cut,
         tier = factor(case_when(passes & padj < 0.05 ~ "FDR < 0.05",
                                 passes ~ nominal_lab,
                                 TRUE ~ "below thresholds"),
                       levels = c("FDR < 0.05", nominal_lab, "below thresholds")),
         direction = factor(ifelse(direction == "up", "up-regulated genes", "down-regulated genes"),
                            levels = c("up-regulated genes", "down-regulated genes")),
         stage = factor(stage, levels = stages), method = factor(method, levels = methods)) %>%
  arrange(desc(tier))                                     # significant points drawn last (on top)
lab <- d %>% filter(tier == "FDR < 0.05")
key <- lab %>% group_by(Term) %>% summarise(first = min(match(stage, levels(stage)) * 10 - y / 100), .groups = "drop") %>%
  arrange(first) %>% mutate(id = row_number())
lab <- lab %>% left_join(key %>% select(Term, id), by = "Term")
caption <- stringr::str_wrap(paste0("FDR < 0.05 terms: ", paste0(key$id, " ", key$Term, collapse = "; "), "."), 118)
xmax <- ceiling(max(abs(d$x)))
cols <- setNames(c("#0f4a96", "#84b9f3", "#cfcfcf"), levels(d$tier))
p <- ggplot(d, aes(x, y)) +
  geom_vline(xintercept = c(-fe_cut, fe_cut), linetype = "dashed", linewidth = 0.3, colour = "#8a8a8a") +
  geom_hline(yintercept = -log10(p_cut), linetype = "dashed", linewidth = 0.3, colour = "#8a8a8a") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "#bdbdbd") +
  geom_point(aes(colour = tier, fill = tier, shape = direction), size = 1.5, stroke = 0.25, alpha = 0.9) +
  geom_text_repel(data = lab, aes(label = id), size = 8 / .pt, family = "Arial", fontface = "bold", colour = "#0f4a96",
                  min.segment.length = 0, segment.size = 0.2, segment.colour = "#8a8a8a", box.padding = 0.25,
                  point.padding = 0.1, max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = cols, name = NULL, drop = FALSE) + scale_fill_manual(values = cols, name = NULL, drop = FALSE) +
  scale_shape_manual(values = c("up-regulated genes" = 24, "down-regulated genes" = 25), name = NULL) +
  scale_x_continuous(limits = c(-xmax, xmax), breaks = seq(-xmax + xmax %% 2, xmax, by = 2)) +
  facet_grid(method ~ stage) +
  labs(x = expression("GO-term "*log[2]~"fold enrichment  (← down-regulated genes  |  up-regulated genes →)"),
       y = expression(-log[10]~"weight01 p"), caption = caption) +
  theme_minimal(base_size = 9, base_family = "Arial") +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.25),
        strip.text = element_text(face = "bold", size = 10), legend.position = "top", legend.box = "vertical", legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0),
        axis.text = element_text(size = 8, colour = "#4d4d4d"), axis.title = element_text(size = 10),
        legend.text = element_text(size = 9),
        panel.border = element_rect(colour = "#d9d9d9", fill = NA, linewidth = 0.3),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.caption = element_text(hjust = 0, size = 8, colour = "#262626", lineheight = 1.1)) +
  guides(colour = guide_legend(override.aes = list(shape = 21, size = 3, fill = unname(cols))), fill = "none",
         shape = guide_legend(override.aes = list(fill = "#5a5a5a", colour = "#5a5a5a", size = 2.2)))
ggsave(paste0(out, ".pdf"), p, width = 180, height = 235, units = "mm", bg = "white", device = cairo_pdf)
ggsave(paste0(out, ".png"), p, width = 180, height = 235, units = "mm", dpi = 300, device = ragg::agg_png, bg = "white")
write_tsv(d %>% select(stage, direction, method, GO.ID, Term, Annotated, Significant, Expected, weight01_fisher, padj, log2FE, x, tier),
          paste0(out, "_source_data.tsv"))
message("points: ", nrow(d), "; coloured: ", sum(d$tier != "below thresholds"), "; labelled FDR terms: ", nrow(lab))
