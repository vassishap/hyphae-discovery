# Companion R analysis for the synthetic example Node.
# Uses a pinned seed. Toy data only.

set.seed(20260000)

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg) == 1) sub("^--file=", "", file_arg) else "scripts/analyze/analyze_richness.R"
node_dir <- normalizePath(file.path(dirname(script_path), "..", ".."))
parquet_path <- file.path(node_dir, "data", "input", "synthetic_plots.parquet")

if (!requireNamespace("arrow", quietly = TRUE)) {
  stop("R package arrow is required inside hyphae-runtime:v1")
}

tbl <- arrow::read_parquet(parquet_path)
ct <- suppressWarnings(stats::cor.test(tbl$soil_moisture, tbl$ectomycorrhizal_richness, method = "spearman"))
message("Synthetic Spearman rho: ", unname(ct$estimate), " p=", ct$p.value)
