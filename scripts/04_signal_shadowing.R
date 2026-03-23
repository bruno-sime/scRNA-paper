library(Seurat)
library(ggplot2)
library(cowplot)

baseline <- readRDS("outputs/rds/baseline.rds")
loose <- readRDS("outputs/rds/loose.rds")
strict <- readRDS("outputs/rds/strict.rds")

baseline <- JoinLayers(baseline)
loose <- JoinLayers(loose)
strict <- JoinLayers(strict)

genes <- VariableFeatures(baseline)

baseline_avg <- rowMeans(GetAssayData(baseline)[genes, ])
loose_avg <- rowMeans(GetAssayData(loose)[genes, ])
strict_avg <- rowMeans(GetAssayData(strict)[genes, ])

dir.create("outputs/figures", showWarnings = FALSE)

# Comparison: Baseline vs Loose
p1 <- ggplot(data.frame(baseline = baseline_avg, loose = loose_avg), 
             aes(x=baseline, y=loose)) +
  geom_point(alpha=0.3, color="#21918c") +
  geom_abline(slope=1, intercept=0, color="red", linetype="dashed") +
  ggtitle("Signal Shadowing: Baseline vs Loose (PROPOSED)") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# Comparison: Baseline vs Strict
p2 <- ggplot(data.frame(baseline = baseline_avg, strict = strict_avg), 
             aes(x=baseline, y=strict)) +
  geom_point(alpha=0.3, color="#fde724") +
  geom_abline(slope=1, intercept=0, color="red", linetype="dashed") +
  ggtitle("Signal Shadowing: Baseline vs Strict (CONSERVATIVE)") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

# Combined plot
p <- plot_grid(p1, p2, ncol = 2)
ggsave("outputs/figures/signal_shadowing.png", p, width = 12, height = 5, dpi = 300)