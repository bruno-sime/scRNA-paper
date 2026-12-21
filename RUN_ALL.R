#!/usr/bin/env Rscript
# ============================================================================
# MASTER EXECUTION SCRIPT
# ============================================================================
# This script executes the entire bioinformatics pipeline in the correct order
# with error handling, progress tracking, and detailed logging
# ============================================================================

# ===== CONFIGURATION =====
command_args <- commandArgs(trailingOnly = FALSE)
file_argument <- grep("^--file=", command_args, value = TRUE)
SCRIPT_DIR <- if (length(file_argument) == 1) {
  dirname(normalizePath(sub("^--file=", "", file_argument)))
} else {
  normalizePath(getwd())
}
setwd(SCRIPT_DIR)

# Create log directory
log_dir <- file.path(dirname(SCRIPT_DIR), "logs")
dir.create(log_dir, showWarnings = FALSE)
log_file <- file.path(log_dir, paste0("pipeline_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))

# ===== LOGGING FUNCTIONS =====
start_logging <- function(log_path) {
  sink(log_path, split = TRUE)
  cat("================================================================================\n")
  cat("PIPELINE EXECUTION LOG\n")
  cat("Started:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("Working directory:", getwd(), "\n")
  cat("================================================================================\n\n")
}

end_logging <- function() {
  cat("\n================================================================================\n")
  cat("Finished:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  cat("================================================================================\n")
  sink()
}

# ===== SCRIPT REGISTRY =====
# Define all scripts with their metadata
scripts_to_run <- list(
  #list(
  #  name = "00_validate_pipeline",
  #  file = "00_validate_pipeline.R",
  #  description = "Validate pipeline setup and data consistency",
  # required = TRUE
  #),
  list(
    name = "01_preprocessing",
    file = "01_preprocessing.R",
    description = "Load and preprocess single-cell RNA-seq data",
    required = TRUE
  ),
  list(
    name = "02_pipelines",
    file = "02_pipelines.R",
    description = "Create baseline, loose, and strict analysis subsets",
    required = TRUE
  ),
  list(
    name = "03_metrics",
    file = "03_metrics.R",
    description = "Calculate quality metrics for each method",
    required = TRUE
  ),
  list(
    name = "04_contextual_detection_frequency",
    file = "04_contextual_detection_frequency.R",
    description = "Quantify contextual raw-count detection frequency",
    required = TRUE
  ),
  list(
    name = "06_sensitivity_analysis",
    file = "06_sensitivity_analysis.R",
    description = "Perform sensitivity analysis on marker threshold",
    required = TRUE
  ),
  list(
    name = "10_robust_benchmark",
    file = "10_robust_benchmark.R",
    description = "Run held-out multi-scenario benchmark on a common cell universe",
    required = TRUE
  ),
  list(
    name = "08_tables_and_exports",
    file = "08_tables_and_exports.R",
    description = "Export final summary tables",
    required = TRUE
  ),
  list(
    name = "09_publication_figures",
    file = "09_publication_figures.R",
    description = "Generate publication-quality figures",
    required = TRUE
  ),
  list(
    name = "11_export_manuscript_values",
    file = "11_export_manuscript_values.R",
    description = "Insert revised values and figures into the manuscript",
    required = TRUE
  )
)

# ===== EXECUTION FUNCTION =====
run_script <- function(script_info, script_dir) {
  script_path <- file.path(script_dir, script_info$file)
  script_name <- script_info$name
  description <- script_info$description
  is_required <- script_info$required
  
  cat("\n")
  cat("================================================================================\n")
  cat("SCRIPT:", script_name, "\n")
  cat("File:  ", script_info$file, "\n")
  cat("Desc:  ", description, "\n")
  cat("Status:", if(is_required) "REQUIRED" else "OPTIONAL", "\n")
  cat("Time:  ", format(Sys.time(), "%H:%M:%S"), "\n")
  cat("================================================================================\n")
  
  # Check if file exists
  if (!file.exists(script_path)) {
    cat("ERROR: Script file not found:", script_path, "\n")
    if (is_required) {
      stop("Required script not found: ", script_info$file)
    } else {
      cat("WARNING: Skipping optional script\n")
      return(FALSE)
    }
  }
  
  # Try to execute script
  tryCatch({
    cat("Executing...\n\n")
    source(script_path, local = FALSE)
    cat("\n")
    cat("✓ Script completed successfully\n")
    cat("Finished at:", format(Sys.time(), "%H:%M:%S"), "\n")
    return(TRUE)
  }, error = function(e) {
    cat("\n")
    cat("✗ ERROR in script execution:\n")
    cat(conditionMessage(e), "\n")
    cat("================================================================================\n")
    
    if (is_required) {
      stop("Required script failed: ", script_name, "\nError: ", conditionMessage(e))
    } else {
      cat("WARNING: Optional script failed, continuing pipeline\n")
      return(FALSE)
    }
  })
}

# ===== MAIN EXECUTION =====
main <- function() {
  # Start logging
  start_logging(log_file)
  
  cat("\nPIPELINE CONFIGURATION\n")
  cat("Number of scripts:", length(scripts_to_run), "\n")
  cat("Log file:", log_file, "\n\n")
  
  # Count required vs optional
  required_count <- sum(sapply(scripts_to_run, function(x) x$required))
  optional_count <- length(scripts_to_run) - required_count
  cat("Required scripts:", required_count, "\n")
  cat("Optional scripts:", optional_count, "\n\n")
  
  # Execute scripts
  results <- data.frame(
    script = character(),
    status = character(),
    start_time = character(),
    end_time = character(),
    stringsAsFactors = FALSE
  )
  
  start_total <- Sys.time()
  
  for (i in seq_along(scripts_to_run)) {
    script_info <- scripts_to_run[[i]]
    
    cat("\n[", i, "/", length(scripts_to_run), "] Running:", script_info$name, "\n")
    
    start_time <- Sys.time()
    success <- run_script(script_info, SCRIPT_DIR)
    end_time <- Sys.time()
    
    # Record result
    result_row <- data.frame(
      script = script_info$name,
      status = if(success) "SUCCESS" else "FAILED",
      start_time = format(start_time, "%H:%M:%S"),
      end_time = format(end_time, "%H:%M:%S"),
      stringsAsFactors = FALSE
    )
    results <- rbind(results, result_row)
  }
  
  end_total <- Sys.time()
  
  # ===== FINAL REPORT =====
  cat("\n")
  cat("================================================================================\n")
  cat("PIPELINE EXECUTION SUMMARY\n")
  cat("================================================================================\n\n")
  
  print(results)
  
  cat("\n")
  successful <- sum(results$status == "SUCCESS")
  failed <- sum(results$status == "FAILED")
  
  cat("Total scripts executed:", nrow(results), "\n")
  cat("Successful:", successful, "\n")
  cat("Failed:", failed, "\n")
  cat("Total execution time:", format(end_total - start_total), "\n\n")
  
  # Check for output files
  cat("Generated outputs:\n")
  
  rds_files <- list.files("outputs/rds", pattern = "\\.rds$")
  if (length(rds_files) > 0) {
    cat("  RDS files (", length(rds_files), "):\n", sep = "")
    for (f in rds_files) cat("    -", f, "\n")
  }
  
  csv_files <- list.files("outputs/tables", pattern = "\\.csv$")
  if (length(csv_files) > 0) {
    cat("  CSV tables (", length(csv_files), "):\n", sep = "")
    for (f in csv_files) cat("    -", f, "\n")
  }
  
  png_files <- list.files("outputs/figures", pattern = "\\.png$")
  if (length(png_files) > 0) {
    cat("  Figures (", length(png_files), "):\n", sep = "")
    for (f in png_files) cat("    -", f, "\n")
  }
  
  cat("\nLog file saved to:", log_file, "\n\n")

  capture.output(sessionInfo(), file = "outputs/sessionInfo.txt")
  
  # Success/Failure message
  if (failed == 0) {
    cat("================================================================================\n")
    cat("✓ PIPELINE COMPLETED SUCCESSFULLY!\n")
    cat("================================================================================\n")
    return(0)
  } else {
    cat("================================================================================\n")
    cat("✗ PIPELINE COMPLETED WITH", failed, "FAILURE(S)\n")
    cat("================================================================================\n")
    return(1)
  }
}

# Execute. Required-script failures propagate to a non-zero process status so
# batch systems and users cannot mistake a partial run for a successful run.
pipeline_status <- tryCatch({
  exit_code <- main()
  end_logging()
  exit_code
}, error = function(e) {
  cat("\nFATAL ERROR:\n")
  cat(conditionMessage(e), "\n")
  end_logging()
  1
})

quit(status = pipeline_status, save = "no")
