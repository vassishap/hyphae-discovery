#!/usr/bin/env Rscript
# Extract CHELSA v2.1 bio1 (MAT, deg C) and bio12 (MAP, mm) at unique exact
# coordinates for Hyphae Node hyphae-2026-0003.
#
# Usage:
#   Rscript extract_chelsa.R <coords_csv> <out_csv> [<data_dir>]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript extract_chelsa.R <coords_csv> <out_csv> [<data_dir>]")
}
coords_path <- args[1]
out_path <- args[2]
data_dir <- if (length(args) >= 3 && nzchar(args[3])) {
  args[3]
} else if (nzchar(Sys.getenv("HYPHAE_DATA_DIR"))) {
  Sys.getenv("HYPHAE_DATA_DIR")
} else {
  "/data"
}

terra::terraOptions(progress = 0)

resolve_chelsa <- function(fname) {
  local <- file.path(data_dir, "chelsa-v2.1", fname)
  if (!file.exists(local)) {
    stop(sprintf("Required local CHELSA raster not found: %s", local))
  }
  local
}

coords <- utils::read.csv(coords_path, stringsAsFactors = FALSE)
stopifnot(all(c("coord_id", "latitude", "longitude") %in% names(coords)))
n <- nrow(coords)
cat(sprintf("extract_chelsa.R: %d coordinates (data_dir=%s)\n", n, data_dir))

pts <- terra::vect(
  coords[, c("longitude", "latitude")],
  geom = c("longitude", "latitude"),
  crs = "EPSG:4326"
)

check_scale <- function(r, expected_scale, expected_offset, label) {
  so <- terra::scoff(r)
  if (abs(as.numeric(so[1, "scale"]) - expected_scale) > 1e-12 ||
      abs(as.numeric(so[1, "offset"]) - expected_offset) > 1e-12) {
    stop(sprintf(
      "%s: unexpected scale/offset (scale=%s, offset=%s; expected %s, %s)",
      label, so[1, "scale"], so[1, "offset"], expected_scale, expected_offset
    ))
  }
}

t0 <- Sys.time()
bio1 <- terra::rast(resolve_chelsa("CHELSA_bio1_1981-2010_V.2.1.tif"))
check_scale(bio1, 0.1, -273.15, "CHELSA bio1")
v_bio1 <- terra::extract(bio1, pts, ID = FALSE)[[1]]
v_bio1[!is.na(v_bio1) & (abs(v_bio1 + 273.15) < 1e-9 | abs(v_bio1 - 6280.35) < 1e-6)] <- NA
cat(sprintf("  CHELSA bio1 done in %.1fs (missing=%d)\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")), sum(is.na(v_bio1))))

t1 <- Sys.time()
bio12 <- terra::rast(resolve_chelsa("CHELSA_bio12_1981-2010_V.2.1.tif"))
check_scale(bio12, 0.1, 0, "CHELSA bio12")
v_bio12 <- terra::extract(bio12, pts, ID = FALSE)[[1]]
v_bio12[!is.na(v_bio12) & abs(v_bio12 - 6553.5) < 1e-6] <- NA
cat(sprintf("  CHELSA bio12 done in %.1fs (missing=%d)\n",
            as.numeric(difftime(Sys.time(), t1, units = "secs")), sum(is.na(v_bio12))))

fmt17 <- function(x) ifelse(is.na(x), "", sprintf("%.17g", x))
out <- data.frame(
  coord_id = coords$coord_id,
  chelsa_bio1_c = fmt17(v_bio1),
  chelsa_bio12_mm = fmt17(v_bio12),
  stringsAsFactors = FALSE
)
utils::write.table(
  out, out_path, sep = ",", row.names = FALSE, col.names = TRUE,
  na = "", quote = FALSE
)
cat(sprintf("extract_chelsa.R: wrote %s\n", out_path))
