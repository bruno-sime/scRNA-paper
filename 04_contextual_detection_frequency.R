library(Seurat)
library(ggplot2)

all_cells <- JoinLayers(readRDS("outputs/rds/all_cells.rds"))
strict <- JoinLayers(readRDS("outputs/rds/strict.rds"))

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

# Detection frequency is calculated from raw counts. Subsetting cannot restore
# molecules that were not sequenced; it changes the reference population used
# for feature selection and differential-expression testing. These quantities
# therefore describe contextual dilution/enrichment, not expression gain.
all_counts <- GetAssayData(all_cells, assay = "RNA", layer = "counts")
strict_cells <- intersect(colnames(strict), colnames(all_counts))
background_cells <- setdiff(colnames(all_counts), strict_cells)

if (length(strict_cells) == 0 || length(background_cells) == 0) {
  stop("Target or background cell set is empty.")
}

pct_all <- rowMeans(all_counts > 0)
pct_target <- rowMeans(all_counts[, strict_cells, drop = FALSE] > 0)
pct_background <- rowMeans(all_counts[, background_cells, drop = FALSE] > 0)

context_df <- data.frame(
  gene = rownames(all_counts),
  pct_all = pct_all,
  pct_target = pct_target,
  pct_background = pct_background,
  contextual_frequency_difference = pct_target - pct_all,
  target_background_difference = pct_target - pct_background,
  target_background_ratio = (pct_target + 1e-6) / (pct_background + 1e-6),
  stringsAsFactors = FALSE
)

context_df$gene_class <- ifelse(
  context_df$pct_target >= 0.20 & context_df$target_background_ratio >= 2,
  "target_enriched",
  "other"
)

write.csv(
  context_df,
  "outputs/tables/contextual_detection_frequency.csv",
  row.names = FALSE
)

p_scatter <- ggplot(
  context_df,
  aes(x = pct_all, y = pct_target, color = gene_class)
) +
  geom_point(alpha = 0.35, size = 1.1) +
  geom_abline(slope = 1, intercept = 0, color = "#444444", linetype = "dashed") +
  scale_color_manual(values = c(
    "other" = "#21918c",
    "target_enriched" = "#cc3311"
  )) +
  labs(
    title = "Contextual detection frequency",
    subtitle = "Raw-count detection in all cells and in the strict target subset",
    x = "Fraction detected among all cells",
    y = "Fraction detected among target-selected cells",
    color = "Gene class"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )

ggsave(
  "outputs/figures/fig14_contextual_detection_frequency.png",
  p_scatter,
  width = 8,
  height = 6,
  dpi = 300
)
ggsave(
  "outputs/figures/fig14_contextual_detection_frequency.pdf",
  p_scatter,
  width = 8,
  height = 6,
  device = cairo_pdf
)
