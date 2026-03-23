# ===== PIPELINE VALIDATION SCRIPT =====
# Run this at the start or between steps to validate data consistency
# This script checks for common errors and inconsistencies

cat("\n========================================\n")
cat("PIPELINE VALIDATION AND CONSISTENCY CHECKS\n")
cat("========================================\n")

errors_found <- 0
warnings_found <- 0

# ===== Check 1: Dataset Loading =====
cat("\n[1] Checking preprocessed dataset...\n")
tryCatch({
  all.cells <- readRDS("outputs/rds/all_cells.rds")
  cat("    ✓ all_cells.rds loaded successfully\n")
  cat("      - Dimensions:", dim(all.cells)[1], "genes x", dim(all.cells)[2], "cells\n")
  cat("      - Timepoints:", unique(all.cells$orig.ident), "\n")
}, error = function(e) {
  cat("    ✗ ERROR loading all_cells.rds:", e$message, "\n")
  errors_found <<- errors_found + 1
})

# ===== Check 2: Marker Gene Consistency =====
cat("\n[2] Checking marker gene availability...\n")
if (exists("all.cells")) {
  # Script 02: STRICT markers
  strict_markers <- c("MFAP4", "mfap4.1", "mfap4.2", "mfap4.4", "mfap4.10")
  strict_found <- strict_markers[strict_markers %in% rownames(all.cells)]
  
  cat("    Markers for STRICT subset:\n")
  cat("      - Expected:", paste(strict_markers, collapse=", "), "\n")
  cat("      - Found:   ", paste(strict_found, collapse=", "), "\n")
  if (length(strict_found) < length(strict_markers)) {
    missing <- setdiff(strict_markers, strict_found)
    cat("      ✗ WARNING: Missing genes:", paste(missing, collapse=", "), "\n")
    warnings_found <<- warnings_found + 1
  } else {
    cat("      ✓ All markers found\n")
  }
  
  # Script 06: SENSITIVITY markers
  sensitivity_markers <- c("MFAP4", "mpeg1.1", "csf1r")
  sensitivity_found <- sensitivity_markers[sensitivity_markers %in% rownames(all.cells)]
  
  cat("    Markers for SENSITIVITY analysis:\n")
  cat("      - Expected:", paste(sensitivity_markers, collapse=", "), "\n")
  cat("      - Found:   ", paste(sensitivity_found, collapse=", "), "\n")
  if (length(sensitivity_found) < length(sensitivity_markers)) {
    missing <- setdiff(sensitivity_markers, sensitivity_found)
    cat("      ✗ WARNING: Missing genes:", paste(missing, collapse=", "), "\n")
    warnings_found <<- warnings_found + 1
  } else {
    cat("      ✓ All markers found\n")
  }
  
  # Script 02: LOOSE markers
  loose_markers <- c("MFAP4", "mfap4.1", "mfap4.2", "mfap4.4", "mfap4.10", "mpeg1.1", "mpeg1.3")
  loose_found <- loose_markers[loose_markers %in% rownames(all.cells)]
  
  cat("    Markers for LOOSE subset:\n")
  cat("      - Expected:", paste(loose_markers, collapse=", "), "\n")
  cat("      - Found:   ", paste(loose_found, collapse=", "), "\n")
  if (length(loose_found) < length(loose_markers)) {
    missing <- setdiff(loose_markers, loose_found)
    cat("      ✗ WARNING: Missing genes:", paste(missing, collapse=", "), "\n")
    warnings_found <<- warnings_found + 1
  } else {
    cat("      ✓ All markers found\n")
  }
}

# ===== Check 3: Processed Objects =====
cat("\n[3] Checking processed Seurat objects...\n")
datasets <- c("baseline", "loose", "strict")
for (dataset in datasets) {
  file_path <- paste0("outputs/rds/", dataset, ".rds")
  tryCatch({
    obj <- readRDS(file_path)
    cat("    ✓", dataset, "- Loaded\n")
    cat("      - Cells:", ncol(obj), "| Clusters:", length(unique(Idents(obj))), "\n")
  }, error = function(e) {
    cat("    ✗", dataset, "- ERROR:", e$message, "\n")
    errors_found <<- errors_found + 1
  })
}

# ===== Check 4: Output Tables =====
cat("\n[4] Checking output tables...\n")
tables_to_check <- c(
  "outputs/tables/summary_metrics.csv",
  "outputs/tables/sensitivity.csv",
  "outputs/tables/stability.csv",
  "outputs/tables/final_summary.csv"
)

for (table in tables_to_check) {
  if (file.exists(table)) {
    df <- read.csv(table)
    cat("    ✓", table, "- OK (", nrow(df), "rows)\n")
  } else {
    cat("    ✗", table, "- NOT FOUND\n")
    errors_found <<- errors_found + 1
  }
}

# Check simulation file if it exists
if (file.exists("outputs/tables/simulation_validation.csv")) {
  df <- read.csv("outputs/tables/simulation_validation.csv")
  cat("    ✓ outputs/tables/simulation_validation.csv - OK (simulation results backed up)\n")
}

# ===== Check 5: Data Integrity =====
cat("\n[5] Checking data integrity across tables...\n")
if (file.exists("outputs/tables/summary_metrics.csv")) {
  metrics <- read.csv("outputs/tables/summary_metrics.csv")
  if (nrow(metrics) == 3 && all(c("method", "cells", "clusters", "markers", "entropy") %in% colnames(metrics))) {
    cat("    ✓ summary_metrics.csv has correct structure (3 methods, all columns)\n")
  } else {
    cat("    ✗ summary_metrics.csv structure issue\n")
    warnings_found <<- warnings_found + 1
  }
}

# ===== Final Report =====
cat("\n========================================\n")
cat("VALIDATION SUMMARY\n")
cat("========================================\n")
cat("Errors found:  ", errors_found, "\n")
cat("Warnings found:", warnings_found, "\n")

if (errors_found == 0 && warnings_found == 0) {
  cat("\n✓ PIPELINE IS READY TO RUN\n")
} else if (errors_found == 0) {
  cat("\n⚠ Pipeline can run but review warnings above\n")
} else {
  cat("\n✗ PIPELINE HAS ERRORS - Fix before proceeding\n")
}

cat("\nEXECUTION ORDER (recommended):\n")
cat("  1. 01_preprocessing.R    - Load and normalize data\n")
cat("  2. 02_pipelines.R        - Create baseline, loose, strict subsets\n")
cat("  3. 03_metrics.R          - Calculate quality metrics\n")
cat("  4. 04_signal_shadowing.R - Compare signal shadowing\n")
cat("  5. 05_simulation.R       - Run validation simulation\n")
cat("  6. 06_sensitivity_analysis.R - Sensitivity to marker threshold\n")
cat("  7. 07_stability.R        - Test clustering stability\n")
cat("  8. 08_tables_and_exports.R - Export final summary\n")
cat("  9. 09_publication_figures.R - Generate publication-quality figures\n")
cat("\n========================================\n\n")
