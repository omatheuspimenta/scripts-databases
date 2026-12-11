# Regenerates Supplementary Figure 17 with neutral ratio labels and no "matched depth" claim (Round 3, Minor 4/Major 2). Run from 4_comment/.
# Figures for reviewer comment #4 (reference bias against R570).
# PNG (300 dpi), SVG and PDF; Arial; no in-figure titles -- see figure_legends.txt.
#
#   Rscript scripts/make_figures.R
#
# Species groups are an ordered divergence scale, not independent categories, so
# figures use a single hue with emphasis or small multiples rather than a
# categorical palette. The only two-series figure (lost vs gained genes) uses
# series slots 1 and 2, which pass every gate on all pairs.

suppressPackageStartupMessages({
  library(systemfonts)
  library(readr); library(dplyr); library(tidyr); library(ggplot2)
  library(forcats); library(scales); library(stringr)
})

FONT <- "Arial"
fontdir <- path.expand("~/.local/share/fonts")
if (file.exists(file.path(fontdir, "LiberationSans-Regular.ttf"))) {
  register_font(FONT,
    plain      = file.path(fontdir, "LiberationSans-Regular.ttf"),
    bold       = file.path(fontdir, "LiberationSans-Bold.ttf"),
    italic     = file.path(fontdir, "LiberationSans-Italic.ttf"),
    bolditalic = file.path(fontdir, "LiberationSans-BoldItalic.ttf"))
} else { warning("Liberation Sans not found"); FONT <- "sans" }

FIGDIR <- "../round3/figures"; dir.create(FIGDIR, showWarnings = FALSE)
S1 <- "#2a78d6"; S2 <- "#eb6834"; CRIT <- "#d03b3b"
SURFACE <- "#fcfcfb"; INK <- "#0b0b0b"; INK2 <- "#52514e"
MUTED <- "#898781"; GRID <- "#e1e0d9"; AXIS <- "#c3c2b7"

theme_sr <- function(base_size = 11) {
  theme_minimal(base_size = base_size, base_family = FONT) +
    theme(
      plot.background  = element_rect(fill = SURFACE, colour = NA),
      panel.background = element_rect(fill = SURFACE, colour = NA),
      panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.line.x      = element_line(colour = AXIS, linewidth = 0.4),
      axis.ticks       = element_blank(),
      axis.text        = element_text(colour = INK2, size = rel(0.9)),
      axis.title       = element_text(colour = INK, size = rel(0.95)),
      legend.position  = "top", legend.justification = "left",
      legend.title     = element_blank(),
      legend.text      = element_text(colour = INK, size = rel(0.9)),
      legend.key.size  = unit(9, "pt"), legend.margin = margin(b = 2),
      strip.text       = element_text(colour = INK, face = "bold",
                                      size = rel(0.85), hjust = 0),
      plot.margin      = margin(10, 16, 8, 10)
    )
}

save_fig <- function(plot, name, width, height) {
  ggsave(file.path(FIGDIR, paste0(name, ".png")), plot, device = ragg::agg_png,
         width = width, height = height, units = "in", dpi = 300, bg = SURFACE)
  p <- file.path(FIGDIR, paste0(name, ".svg"))
  ggsave(p, plot, device = svglite::svglite, width = width, height = height,
         units = "in", bg = SURFACE)
  svg <- readLines(p, warn = FALSE)
  writeLines(gsub('font-family: "Liberation Sans";',
                  'font-family: Arial, "Liberation Sans", Helvetica, sans-serif;',
                  svg, fixed = TRUE), p)
  ggsave(file.path(FIGDIR, paste0(name, ".pdf")), plot, device = cairo_pdf,
         width = width, height = height, units = "in", bg = SURFACE)
  cat(sprintf("  %-42s %.1f x %.1f in\n", name, width, height))
}

GROUP_LEVELS <- c("R570 (reference genotype)",
                  "Saccharum hybrid cultivar (non-R570)",
                  "Saccharum officinarum", "Saccharum spontaneum",
                  "Tripidium arundinaceum (outgroup)")
# shorter labels for axes
SHORT <- c("R570 (reference genotype)" = "R570 (reference)",
           "Saccharum hybrid cultivar (non-R570)" = "Hybrid cultivar (non-R570)",
           "Saccharum officinarum" = "S. officinarum",
           "Saccharum spontaneum" = "S. spontaneum",
           "Tripidium arundinaceum (outgroup)" = "Tripidium (outgroup)")
shorten <- function(x) unname(ifelse(is.na(SHORT[x]), x, SHORT[x]))

ann <- read_tsv("annotation/analysis_set.tsv", show_col_types = FALSE) %>%
  filter(species_group %in% GROUP_LEVELS) %>%
  mutate(grp = factor(shorten(species_group), levels = shorten(GROUP_LEVELS)))
cat(sprintf("loaded %d runs\n", nrow(ann)))

# Groups represented by a single BioProject are confounded with that study, so
# their model-derived estimates are shown in a muted colour throughout.
nproj <- read_tsv("tables/SupplementaryTable16_mapping_by_species_group.tsv",
                  show_col_types = FALSE) %>%
  select(species_group, n_bioprojects) %>%
  mutate(grp = shorten(species_group),
         confounded = ifelse(n_bioprojects == 1,
                             "Single BioProject \u2014 confounded with study",
                             "Multiple BioProjects"))
CONF_COL <- c("Multiple BioProjects" = S1,
              "Single BioProject \u2014 confounded with study" = MUTED)

# ── Fig 1 — model-adjusted species effect on mapping rate ────────────────────
# Supplementary Figure 17: within-BioProject gene loss (study and protocol shared)
s9b <- read_tsv("tables/SupplementaryTable25_within_project_gene_loss.tsv",
                show_col_types = FALSE) %>%
  mutate(label = paste0(shorten(comparison_group), "\n",
                        bioproject, "  \u2013  vs ", shorten(baseline_group)),
         label = fct_reorder(label, pct_of_baseline_reliable_set),
         # a contrast is evidence of reference bias only if the loss is
         # asymmetric; symmetric change is a biological or technical difference
         asym = factor(asymmetric, levels = c("yes", "no"),
                       labels = c("Lost-to-gained ratio of 2 or more",
                                  "Lost-to-gained ratio below 2")))
p6 <- ggplot(s9b, aes(pct_of_baseline_reliable_set, label, fill = asym)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%  (%s genes, ratio %.1f\u00d7)",
                                pct_of_baseline_reliable_set,
                                comma(genes_lost_vs_baseline), lost_to_gained_ratio)),
            hjust = -0.06, size = 2.8, colour = INK, family = FONT) +
  scale_fill_manual(values = c("Lost-to-gained ratio of 2 or more" = S1,
                               "Lost-to-gained ratio below 2" = "#9cc0ea")) +
  scale_x_continuous(labels = label_percent(scale = 1),
                     expand = expansion(mult = c(0, 0.46))) +
  labs(x = "Share of the baseline gene set undetectable in the comparison group",
       y = NULL) +
  theme_sr() + theme(panel.grid.major.y = element_blank())
save_fig(p6, "SupplementaryFigure17_within_project_gene_loss", 9.2, 6.0)
