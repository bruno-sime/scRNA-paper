library(Seurat)
library(ggplot2)
library(cowplot)
library(dplyr)
library(tidyr)
library(scales)

save_pub_plot <- function(filename_base, plot_obj, width, height, dpi = 300) {
  ggsave(paste0("outputs/figures/", filename_base, ".png"), plot_obj, width = width, height = height, dpi = dpi)
  ggsave(paste0("outputs/figures/", filename_base, ".pdf"), plot_obj, width = width, height = height, device = cairo_pdf)
}

# ===== SETUP =====
set.seed(42)
dir.create("outputs/figures", showWarnings = FALSE)

baseline <- readRDS("outputs/rds/baseline.rds")
loose <- readRDS("outputs/rds/loose.rds")
strict <- readRDS("outputs/rds/strict.rds")

# Load processed data
sensitivity_data <- read.csv("outputs/tables/sensitivity.csv")
summary_metrics <- read.csv("outputs/tables/summary_metrics.csv")

# ===== Figure 1: UMAP Comparison =====
baseline <- JoinLayers(baseline)
loose <- JoinLayers(loose)
strict <- JoinLayers(strict)

# Create a combined UMAP plot
p1_baseline <- DimPlot(baseline, reduction = "umap", label = TRUE, pt.size = 1) +
  ggtitle("Baseline (Traditional)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.position = "none")

p1_loose <- DimPlot(loose, reduction = "umap", label = TRUE, pt.size = 1) +
  ggtitle("Loose (Proposed Method)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.position = "none")

p1_strict <- DimPlot(strict, reduction = "umap", label = TRUE, pt.size = 1) +
  ggtitle("Strict (Conservative)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        legend.position = "none")

p1 <- plot_grid(p1_baseline, p1_loose, p1_strict, ncol = 3)
save_pub_plot("fig1_umap_comparison", p1, width = 16, height = 5)

# ===== Figure 2: Quality Metrics Comparison =====
# Number of cells
p2a <- summary_metrics %>%
  ggplot(aes(x = reorder(method, -cells), y = cells, fill = method)) +
  geom_bar(stat = "identity", color = "black", size = 0.7) +
  geom_text(aes(label = cells), vjust = -0.5, size = 4) +
  scale_fill_manual(values = c("baseline" = "#440154", "loose" = "#21918c", "strict" = "#fde724")) +
  labs(x = "Method", y = "Number of Cells") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text = element_text(size = 11),
        axis.title = element_text(size = 12, face = "bold"),
        plot.title = element_text(hjust = 0.5, face = "bold"))

# Number of clusters
p2b <- summary_metrics %>%
  ggplot(aes(x = reorder(method, -clusters), y = clusters, fill = method)) +
  geom_bar(stat = "identity", color = "black", size = 0.7) +
  geom_text(aes(label = clusters), vjust = -0.5, size = 4) +
  scale_fill_manual(values = c("baseline" = "#440154", "loose" = "#21918c", "strict" = "#fde724")) +
  labs(x = "Method", y = "Number of Clusters") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text = element_text(size = 11),
        axis.title = element_text(size = 12, face = "bold"))

# Unique markers
p2c <- summary_metrics %>%
  ggplot(aes(x = reorder(method, -markers), y = markers, fill = method)) +
  geom_bar(stat = "identity", color = "black", size = 0.7) +
  geom_text(aes(label = round(markers, 0)), vjust = -0.5, size = 4) +
  scale_fill_manual(values = c("baseline" = "#440154", "loose" = "#21918c", "strict" = "#fde724")) +
  labs(x = "Method", y = "Unique Markers") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text = element_text(size = 11),
        axis.title = element_text(size = 12, face = "bold"))

# Entropy
p2d <- summary_metrics %>%
  ggplot(aes(x = reorder(method, entropy), y = entropy, fill = method)) +
  geom_bar(stat = "identity", color = "black", size = 0.7) +
  geom_text(aes(label = round(entropy, 3)), vjust = -0.5, size = 4) +
  scale_fill_manual(values = c("baseline" = "#440154", "loose" = "#21918c", "strict" = "#fde724")) +
  labs(x = "Method", y = "Cluster Entropy") +
  theme_minimal() +
  theme(legend.position = "none",
        axis.text = element_text(size = 11),
        axis.title = element_text(size = 12, face = "bold"))

p2 <- plot_grid(p2a, p2b, p2c, p2d, ncol = 4, labels = c("A", "B", "C", "D"))
save_pub_plot("fig2_quality_metrics", p2, width = 16, height = 4)

# ===== Figure 3: Sensitivity Analysis =====
p3 <- sensitivity_data %>%
  ggplot(aes(x = threshold, y = n_cells)) +
  geom_line(size = 1, color = "#21918c") +
  geom_point(size = 3, color = "#21918c") +
  labs(x = "Marker Score Threshold", y = "Number of Cells Retained") +
  theme_minimal() +
  theme(axis.text = element_text(size = 11),
        axis.title = element_text(size = 12, face = "bold"),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
  ggtitle("Sensitivity to Threshold Selection")

save_pub_plot("fig3_sensitivity_analysis", p3, width = 8, height = 5)

# ===== Figure 4: Cluster Distribution =====
df_clusters <- data.frame(
  method = c(rep("baseline", table(Idents(baseline)) %>% length()),
             rep("loose", table(Idents(loose)) %>% length()),
             rep("strict", table(Idents(strict)) %>% length())),
  cluster_size = c(as.numeric(table(Idents(baseline))),
                   as.numeric(table(Idents(loose))),
                   as.numeric(table(Idents(strict))))
)

p4 <- df_clusters %>%
  group_by(method) %>%
  mutate(cluster_id = row_number()) %>%
  ggplot(aes(x = cluster_id, y = cluster_size, fill = method)) +
  geom_bar(stat = "identity", color = "black", size = 0.5) +
  facet_wrap(~method, scales = "free_x") +
  scale_fill_manual(values = c("baseline" = "#440154", "loose" = "#21918c", "strict" = "#fde724")) +
  labs(x = "Cluster ID", y = "Number of Cells") +
  theme_minimal() +
  theme(legend.position = "bottom",
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12, face = "bold"),
        strip.text = element_text(size = 11, face = "bold"))

save_pub_plot("fig4_cluster_distribution", p4, width = 14, height = 5)

# ===== Figure 5: Feature Expression Violin Plot =====
# Select top variable features
top_vars <- VariableFeatures(baseline)[1:6]

p5_list <- list()
for (gene in top_vars) {
  if (gene %in% rownames(loose) && gene %in% rownames(strict)) {
    baseline_data <- data.frame(
      gene = GetAssayData(baseline)[gene, ],
      method = "baseline",
      cluster = Idents(baseline)
    )
    loose_data <- data.frame(
      gene = GetAssayData(loose)[gene, ],
      method = "loose",
      cluster = Idents(loose)
    )
    strict_data <- data.frame(
      gene = GetAssayData(strict)[gene, ],
      method = "strict",
      cluster = Idents(strict)
    )
    
    combined_data <- rbind(baseline_data, loose_data, strict_data)
    colnames(combined_data) <- c("expression", "method", "cluster")
    
    p <- ggplot(combined_data, aes(x = method, y = expression, fill = method)) +
      geom_violin(trim = FALSE) +
      scale_fill_manual(values = c("baseline" = "#440154", "loose" = "#21918c", "strict" = "#fde724")) +
      labs(x = "", y = "Expression", title = gene) +
      theme_minimal() +
      theme(legend.position = "none",
            axis.text = element_text(size = 9),
            plot.title = element_text(hjust = 0.5, face = "bold", size = 10))
    
    p5_list[[gene]] <- p
  }
}

p5 <- do.call(plot_grid, c(p5_list, list(ncol = 3)))
save_pub_plot("fig5_feature_expression", p5, width = 14, height = 8)

# ===== Figure 6: Method Comparison Summary =====
comparison_data <- data.frame(
  Method = c("Baseline", "Loose", "Strict"),
  "Cell Retention" = c(100, 
                       round(100 * ncol(loose) / ncol(baseline), 1),
                       round(100 * ncol(strict) / ncol(baseline), 1)),
  "Cluster Resolution" = c(summary_metrics$clusters[1],
                           summary_metrics$clusters[2],
                           summary_metrics$clusters[3]),
  "Marker Specificity" = c(summary_metrics$markers[1],
                           summary_metrics$markers[2],
                           summary_metrics$markers[3])
)

# Create a heatmap-like visualization
p6 <- comparison_data %>%
  pivot_longer(cols = -Method, names_to = "Metric", values_to = "Value") %>%
  group_by(Metric) %>%
  mutate(Value_normalized = (Value - min(Value)) / (max(Value) - min(Value))) %>%
  ggplot(aes(x = Method, y = Metric, fill = Value_normalized)) +
  geom_tile(color = "black", size = 1) +
  geom_text(aes(label = round(Value, 1)), size = 5, fontface = "bold") +
  scale_fill_viridis_c(name = "Normalized\nScore", option = "viridis") +
  labs(x = "Method", y = "Metric") +
  theme_minimal() +
  theme(axis.text = element_text(size = 12, face = "bold"),
        axis.title = element_text(size = 12, face = "bold"),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14)) +
  ggtitle("Method Comparison Summary")

save_pub_plot("fig6_method_comparison", p6, width = 8, height = 6)

# ===== Figure 7: Marker Overlap (Venn) =====
markers_baseline <- unique(FindAllMarkers(baseline, only.pos = TRUE, verbose = FALSE)$gene)
markers_loose <- unique(FindAllMarkers(loose, only.pos = TRUE, verbose = FALSE)$gene)
markers_strict <- unique(FindAllMarkers(strict, only.pos = TRUE, verbose = FALSE)$gene)

if (requireNamespace("VennDiagram", quietly = TRUE)) {
  venn_plot <- VennDiagram::venn.diagram(
    x = list(
      Baseline = markers_baseline,
      Loose = markers_loose,
      Strict = markers_strict
    ),
    filename = NULL,
    fill = c("#440154", "#21918c", "#fde724"),
    alpha = c(0.5, 0.5, 0.5),
    cex = 1.5,
    cat.cex = 1.3,
    cat.fontface = "bold",
    margin = 0.08
  )
  
  png("outputs/figures/fig7_marker_venn.png", width = 2200, height = 1800, res = 300)
  grid::grid.newpage()
  grid::grid.draw(venn_plot)
  dev.off()
  
  pdf("outputs/figures/fig7_marker_venn.pdf", width = 8, height = 6, useDingbats = FALSE)
  grid::grid.newpage()
  grid::grid.draw(venn_plot)
  dev.off()
} else {
  overlap_df <- data.frame(
    method_1 = c("baseline", "baseline", "loose"),
    method_2 = c("loose", "strict", "strict"),
    overlap = c(
      length(intersect(markers_baseline, markers_loose)),
      length(intersect(markers_baseline, markers_strict)),
      length(intersect(markers_loose, markers_strict))
    )
  )
  
  p7_fallback <- ggplot(overlap_df, aes(x = method_1, y = method_2, fill = overlap)) +
    geom_tile(color = "white", size = 1) +
    geom_text(aes(label = comma(overlap)), fontface = "bold", size = 5) +
    scale_fill_viridis_c(option = "C", name = "Shared markers") +
    labs(title = "Marker Overlap Heatmap (Venn fallback)", x = "", y = "") +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text = element_text(size = 12, face = "bold")
    )
  
  save_pub_plot("fig7_marker_venn", p7_fallback, width = 8, height = 6)
}

# ===== Figure 8: Clock-Face Method Profile =====
clock_data <- summary_metrics %>%
  mutate(
    cell_retention = cells / max(cells),
    cluster_resolution = clusters / max(clusters),
    marker_recovery = markers / max(markers),
    entropy_level = entropy / max(entropy)
  ) %>%
  select(method, cell_retention, cluster_resolution, marker_recovery, entropy_level) %>%
  pivot_longer(cols = -method, names_to = "metric", values_to = "score")

clock_data$metric <- factor(
  clock_data$metric,
  levels = c("cell_retention", "cluster_resolution", "marker_recovery", "entropy_level"),
  labels = c("Cell Retention", "Cluster Resolution", "Marker Recovery", "Entropy")
)

p8 <- ggplot(clock_data, aes(x = metric, y = score, group = method, color = method, fill = method)) +
  geom_polygon(alpha = 0.18, linewidth = 1) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.8) +
  coord_polar() +
  facet_wrap(~method, nrow = 1) +
  scale_color_manual(values = c("baseline" = "#440154", "loose" = "#21918c", "strict" = "#cc9f00")) +
  scale_fill_manual(values = c("baseline" = "#440154", "loose" = "#21918c", "strict" = "#cc9f00")) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0.25, 0.5, 0.75, 1.0), labels = percent_format(accuracy = 1)) +
  labs(title = "Clock-Face Profile: Relative Method Performance", x = "", y = "Normalized score") +
  theme_minimal() +
  theme(
    panel.grid.major = element_line(color = "#dddddd", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    axis.text.x = element_text(size = 10, face = "bold"),
    axis.text.y = element_text(size = 8),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  )

save_pub_plot("fig8_clockface_profile", p8, width = 14, height = 5)

# ===== Figure 9: Cell Flow Sankey =====
sankey_df <- data.frame(
  stage_1 = "All cells",
  stage_2 = c("Baseline", "Loose", "Strict"),
  stage_3 = c("Retained in baseline", "Retained in loose", "Retained in strict"),
  cells = c(ncol(baseline), ncol(loose), ncol(strict))
)

if (requireNamespace("ggalluvial", quietly = TRUE)) {
  p9 <- ggplot(
    sankey_df,
    aes(axis1 = stage_1, axis2 = stage_2, axis3 = stage_3, y = cells)
  ) +
    ggalluvial::geom_alluvium(aes(fill = stage_2), width = 0.2, alpha = 0.85) +
    ggalluvial::geom_stratum(width = 0.2, fill = "#f3f3f3", color = "#222222") +
    ggalluvial::geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.7, fontface = "bold") +
    scale_fill_manual(values = c("Baseline" = "#440154", "Loose" = "#21918c", "Strict" = "#cc9f00")) +
    scale_x_discrete(limits = c("Input", "Method", "Outcome"), expand = c(0.06, 0.06)) +
    labs(title = "Sankey: Cell Retention Across Methods", y = "Number of cells", x = "") +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_text(size = 10),
      axis.text.x = element_text(size = 11, face = "bold"),
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
    )
  
  save_pub_plot("fig9_sankey_cellflow", p9, width = 12, height = 6)
} else {
  p9_fallback <- sankey_df %>%
    mutate(stage_2 = factor(stage_2, levels = c("Baseline", "Loose", "Strict"))) %>%
    ggplot(aes(x = stage_2, y = cells, fill = stage_2)) +
    geom_col(width = 0.65, color = "black") +
    geom_text(aes(label = comma(cells)), vjust = -0.4, size = 4, fontface = "bold") +
    scale_fill_manual(values = c("Baseline" = "#440154", "Loose" = "#21918c", "Strict" = "#cc9f00")) +
    labs(title = "Cell Retention by Method (Sankey fallback)", x = "Method", y = "Number of cells") +
    theme_minimal() +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text = element_text(size = 11, face = "bold")
    )
  
  save_pub_plot("fig9_sankey_cellflow", p9_fallback, width = 9, height = 6)
}

# ===== Figure 10: Trade-off Bubble Plot =====
tradeoff_df <- summary_metrics %>%
  mutate(
    method = factor(method, levels = c("baseline", "loose", "strict")),
    cell_retention_pct = 100 * cells / max(cells)
  )

p10 <- ggplot(tradeoff_df, aes(x = entropy, y = markers, size = cells, color = method, label = method)) +
  geom_point(alpha = 0.85) +
  geom_path(aes(group = 1), linetype = "dashed", linewidth = 0.7, color = "#555555") +
  geom_text(nudge_y = max(tradeoff_df$markers) * 0.03, fontface = "bold", size = 4) +
  scale_color_manual(values = c("baseline" = "#440154", "loose" = "#21918c", "strict" = "#cc9f00")) +
  scale_size_area(max_size = 18) +
  scale_x_continuous(labels = number_format(accuracy = 0.01)) +
  scale_y_continuous(labels = comma) +
  labs(
    title = "Trade-off Space: Diversity vs Marker Recovery",
    subtitle = "Bubble size represents number of cells retained",
    x = "Cluster entropy",
    y = "Unique markers",
    size = "Cells retained",
    color = "Method"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    axis.title = element_text(face = "bold", size = 12),
    legend.position = "right"
  )

save_pub_plot("fig10_tradeoff_bubble", p10, width = 10, height = 6)

# ===== Generate Summary Report =====
cat("\n=== PUBLICATION FIGURES GENERATED ===\n")
cat("✓ fig1_umap_comparison.png - Side-by-side UMAP visualizations\n")
cat("✓ fig2_quality_metrics.png - Quality comparison (cells, clusters, markers, entropy)\n")
cat("✓ fig3_sensitivity_analysis.png - Threshold sensitivity curve\n")
cat("✓ fig4_cluster_distribution.png - Cluster size distributions\n")
cat("✓ fig5_feature_expression.png - Top variable features violin plots\n")
cat("✓ fig6_method_comparison.png - Comprehensive method comparison\n")
cat("✓ fig7_marker_venn.png - Marker overlap (Venn / fallback heatmap)\n")
cat("✓ fig8_clockface_profile.png - Clock-face performance profile\n")
cat("✓ fig9_sankey_cellflow.png - Sankey cell flow (or fallback barplot)\n")
cat("✓ fig10_tradeoff_bubble.png - Trade-off bubble plot\n")
cat("✓ All figures also exported as PDF for LaTeX\n")
cat("\nAll figures saved to: outputs/figures/\n")
cat("PNG: 300 DPI | PDF: vector quality (publication quality)\n\n")
