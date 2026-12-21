library(Seurat)
library(ggplot2)
library(cowplot)

set.seed(42)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

save_publication_plot <- function(filename, plot_object, width, height) {
  ggsave(
    file.path("outputs/figures", paste0(filename, ".png")),
    plot_object,
    width = width,
    height = height,
    dpi = 300
  )
  ggsave(
    file.path("outputs/figures", paste0(filename, ".pdf")),
    plot_object,
    width = width,
    height = height,
    device = cairo_pdf
  )
}

# Figure 1: separate embeddings for the three explicitly defined cell universes.
baseline <- JoinLayers(readRDS("outputs/rds/baseline.rds"))
loose <- JoinLayers(readRDS("outputs/rds/loose.rds"))
strict <- JoinLayers(readRDS("outputs/rds/strict.rds"))

make_umap_panel <- function(object, title) {
  DimPlot(object, reduction = "umap", label = TRUE, pt.size = 0.7) +
    ggtitle(title) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      legend.position = "none"
    )
}

umap_figure <- plot_grid(
  make_umap_panel(baseline, "Full-data baseline"),
  make_umap_panel(loose, "Loose refinement"),
  make_umap_panel(strict, "Strict refinement"),
  ncol = 3,
  labels = c("A", "B", "C")
)

save_publication_plot(
  "fig1_umap_comparison",
  umap_figure,
  width = 15,
  height = 5
)

# Figure 13: exact sensitivity output from the same score definition and strict
# inequality used by the strict branch.
sensitivity <- read.csv(
  "outputs/tables/sensitivity.csv",
  stringsAsFactors = FALSE
)

threshold_figure <- ggplot(
  sensitivity,
  aes(x = quantile, y = n_cells_strictly_above)
) +
  geom_line(color = "#21918c", linewidth = 1.0) +
  geom_point(aes(size = n_cells_equal_to_threshold), color = "#174A7E") +
  geom_vline(xintercept = 0.90, linetype = "dashed", color = "#cc3311") +
  scale_x_continuous(
    breaks = seq(0.50, 1.00, by = 0.10),
    limits = c(0.50, 1.00)
  ) +
  labs(
    title = "Strict-score threshold sensitivity",
    subtitle = "Dashed line: prespecified 90th-percentile operating point",
    x = "Empirical score quantile",
    y = "Cells strictly above threshold",
    size = "Ties at threshold"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5)
  )

save_publication_plot(
  "fig13_threshold_vs_cells",
  threshold_figure,
  width = 8,
  height = 5
)
