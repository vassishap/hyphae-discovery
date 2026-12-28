# Confirm the synthetic platinum table can be read in R.
# This example Node uses toy data only.

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg) == 1) sub("^--file=", "", file_arg) else "scripts/process/check_synthetic_input.R"
node_dir <- normalizePath(file.path(dirname(script_path), "..", ".."))
parquet_path <- file.path(node_dir, "data", "input", "synthetic_plots.parquet")

if (!requireNamespace("arrow", quietly = TRUE)) {
  stop("R package arrow is required inside hyphae-runtime:v1")
}

tbl <- arrow::read_parquet(parquet_path)
stopifnot(nrow(tbl) == 24)
stopifnot(all(tbl$synthetic_example))
message("Synthetic input rows: ", nrow(tbl))
