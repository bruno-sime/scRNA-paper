#!/usr/bin/env Rscript
# Compatibility entrypoint for cluster/server execution.

args <- commandArgs(trailingOnly = FALSE)
file_arg <- "--file="
script_path_arg <- args[grep(file_arg, args)]

if (length(script_path_arg) > 0) {
  this_script <- sub(file_arg, "", script_path_arg[1])
  script_dir <- dirname(normalizePath(this_script, winslash = "/", mustWork = FALSE))
} else {
  script_dir <- getwd()
}

source(file.path(script_dir, "RUN_ALL.R"), local = FALSE)
