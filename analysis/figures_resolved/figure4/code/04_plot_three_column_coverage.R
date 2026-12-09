#!/usr/bin/env Rscript
# COPIED from cloeon_codex/integrated_regeneration_analysis/scripts/04_plot_three_column_coverage.R
# (2026-12-04). Changes vs original:
#   * Input table and output stem taken from the command line:
#       Rscript 04_plot_three_column_coverage.R <04_MATCHED_ANNOTATION_COVERAGE_PANELS.tsv> <output_stem>
#   * Row labels: the gene totals in parentheses are now formatted from the
#     table's total_genes column instead of being hard-coded (the original
#     hard-coded 'All genes (16,335)'; resolved predictions give 16,287).
#     Label text/format is otherwise identical.
# No other change (sizes, fonts, colours, layout unchanged).
# Three-aspect GO coverage figure with an all-gene reference row.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
cli <- commandArgs(trailingOnly = TRUE)
dat <- read.delim(cli[1], check.names = FALSE)
dat$percent <- 100 * dat$genes / dat$total_genes
sources <- c('Homology', 'Added by pLM', 'Added by DeepGO/Plus', 'No annotation')
aspects <- c('BP', 'MF', 'CC')
dat$category <- factor(dat$category, levels = rev(sources))
dat$aspect <- factor(dat$aspect, levels = aspects)
positions <- c('All genes' = 7.55, 'Stage 1' = 6.05,
               'Stage 2' = 5.05, 'Stage 3' = 4.05,
               'Interaction 1 to 2' = 2.40, 'Interaction 2 to 3' = 1.40)
dat$y_position <- unname(positions[dat$contrast])
stopifnot(!anyNA(dat$y_position))

# Shades vary by GO aspect within each annotation source.
shades <- c(
  'BP|Homology' = '#214F75', 'MF|Homology' = '#5283A9', 'CC|Homology' = '#91B5CF',
  'BP|Added by pLM' = '#237B66', 'MF|Added by pLM' = '#5CA58D',
  'CC|Added by pLM' = '#9BCDBB',
  'BP|Added by DeepGO/Plus' = '#B98420',
  'MF|Added by DeepGO/Plus' = '#D6AE56',
  'CC|Added by DeepGO/Plus' = '#EDD696',
  'BP|No annotation' = '#A9AFB4', 'MF|No annotation' = '#CDD1D4',
  'CC|No annotation' = '#E9EBED')
dat$shade <- paste(dat$aspect, dat$category, sep = '|')
stopifnot(all(dat$shade %in% names(shades)))

# Segment labels are calculated from complete bars, including tiny segments.
dat$x_mid <- NA_real_
for (key in unique(paste(dat$aspect, dat$contrast, sep = '|'))) {
  ix <- which(paste(dat$aspect, dat$contrast, sep = '|') == key)
  ix <- ix[order(match(as.character(dat$category[ix]), sources))]
  dat$x_mid[ix] <- cumsum(dat$percent[ix]) - dat$percent[ix] / 2
}
dat$inside <- ifelse(as.character(dat$category) %in% sources[1:2] &
                       dat$percent >= 11, paste0(round(dat$percent), '%'), NA_character_)
dat$text_color <- ifelse(
  (dat$aspect == 'BP' & as.character(dat$category) %in% sources[1:2]) |
    (dat$aspect == 'MF' & as.character(dat$category) == 'Homology'),
  '#FFFFFF', '#183846')

row_short <- c('All genes' = 'All genes', 'Stage 1' = 'Stage 1',
               'Stage 2' = 'Stage 2', 'Stage 3' = 'Stage 3',
               'Interaction 1 to 2' = 'Int. 1 to 2',
               'Interaction 2 to 3' = 'Int. 2 to 3')
row_totals <- tapply(dat$total_genes, dat$contrast, function(v) {
  stopifnot(length(unique(v)) == 1); v[1] })
row_labels <- paste0(unname(row_short[names(positions)]), ' (',
                     formatC(row_totals[names(positions)], format = 'd', big.mark = ','), ')')
reference <- dat[dat$panel == 'A', ]
de <- dat[dat$panel == 'B', ]
chart <- ggplot(dat, aes(x = percent, y = y_position, fill = shade,
                         group = category)) +
  geom_col(data = reference, width = 0.48, orientation = 'y',
           colour = 'white', linewidth = 0.16) +
  geom_col(data = de, width = 0.65, orientation = 'y',
           colour = 'white', linewidth = 0.16) +
  geom_text(data = subset(dat, !is.na(inside)),
            aes(x = x_mid, y = y_position, label = inside, colour = text_color),
            inherit.aes = FALSE, fontface = 'bold', size = 2.9,
            show.legend = FALSE) +
  scale_colour_identity() +
  scale_fill_manual(values = shades, guide = 'none') +
  scale_x_continuous(breaks = c(0, 50, 100),
                     labels = function(x) paste0(x, '%'), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.75, 7.95), breaks = unname(positions),
                     labels = row_labels, expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 100), expand = FALSE) +
  facet_grid(. ~ aspect) +
  labs(title = 'Gene Ontology annotation coverage',
       subtitle = 'All genes above; stage-specific and interaction DE sets below',
       x = 'Share of genes in set', y = NULL) +
  theme_bw(base_size = 10.5, base_family = 'sans') +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = '#E7EBEE', linewidth = 0.25),
        panel.border = element_rect(colour = '#BFC8CE', fill = NA, linewidth = 0.3),
        panel.spacing.x = unit(10, 'mm'),
        axis.ticks.y = element_blank(),
        axis.text.y = element_text(size = 9.7, colour = '#35434D'),
        axis.text.x = element_text(size = 9.5, colour = '#35434D'),
        axis.title.x = element_text(size = 10.5, margin = margin(t = 7)),
        strip.background = element_rect(fill = '#F3F6F7', colour = '#CAD3D8',
                                        linewidth = 0.3),
        strip.text.x = element_text(face = 'bold', size = 11.5,
                                    colour = '#293842', margin = margin(5, 0, 5, 0)),
        plot.title = element_text(face = 'bold', size = 13.5,
                                  colour = '#263540', margin = margin(b = 3)),
        plot.subtitle = element_text(size = 10, colour = '#4A5B64',
                                     margin = margin(b = 8)),
        plot.margin = margin(5, 7, 2, 4))

# One compact source key; shade depth is explained in a second line.
key <- data.frame(x = c(0.18, 3.85, 0.18, 3.85),
                  y = c(2.55, 2.55, 1.75, 1.75),
                  label = c('HO aggregate', 'pLM extension',
                            'DeepGO extension', 'No GO annotation'),
                  fill = c('#5283A9', '#5CA58D', '#D6AE56', '#CDD1D4'))
key_plot <- ggplot(key, aes(x = x, y = y)) +
  geom_point(aes(fill = fill), shape = 22, size = 4.5, colour = 'white') +
  geom_text(aes(x = x + 0.24, label = label), hjust = 0,
            size = 3.15, colour = '#35434D') +
  annotate('text', x = 0.18, y = 0.67,
           label = 'Within each category: BP dark  |  MF medium  |  CC light',
           hjust = 0, size = 3.0, colour = '#52616B') +
  scale_fill_identity() +
  scale_x_continuous(limits = c(0, 7.2), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.35, 2.9), expand = c(0, 0)) +
  theme_void() + theme(plot.margin = margin(0, 8, 0, 8))

combined <- chart / key_plot + plot_layout(heights = c(1, 0.12))
stem <- cli[2]
ggsave(paste0(stem, '.pdf'), combined, width = 7.2, height = 6.8,
       units = 'in', device = cairo_pdf, bg = 'white')
ggsave(paste0(stem, '.png'), combined, width = 7.2, height = 6.8,
       units = 'in', dpi = 600, bg = 'white')
svg(paste0(stem, '.svg'), width = 7.2, height = 6.8, bg = 'white')
print(combined)
dev.off()
