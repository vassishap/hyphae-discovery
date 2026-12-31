#!/usr/bin/env Rscript
# Extract CHELSA v2.1 bio1 (MAT) / bio12 (MAP) and SoilGrids v2.0 phh2o (0-5 cm)
# at unique sample coordinates for Hyphae Node hyphae-2026-0005.
#
# Usage:
#   Rscript extract_rasters.R <coords_csv> <out_csv> [<data_dir>] [<manifest_csv>]
#
# <coords_csv>: columns coord_id, latitude, longitude (WGS84 / EPSG:4326)
# <out_csv>:    columns coord_id, chelsa_bio1_c, chelsa_bio12_mm, soilgrids_ph_0_5cm
# <data_dir>:   optional raw-data root (default: $HYPHAE_DATA_DIR, else /data).
#               Local copies are used when present (read-only):
#                 <data_dir>/chelsa-v2.1/CHELSA_bio1_1981-2010_V.2.1.tif
#                 <data_dir>/chelsa-v2.1/CHELSA_bio12_1981-2010_V.2.1.tif
#                 <data_dir>/soilgrids-v2/phh2o_0-5cm_mean.vrt
#                 <data_dir>/soilgrids-v2/phh2o_0-5cm_mean/tileSG-*/tileSG-*_*-*.tif
#               Otherwise the same files are read remotely (CHELSA via /vsicurl/,
#               the SoilGrids VRT via download.file, missing SoilGrids tiles via
#               /vsicurl/). Local vs remote reads return identical cell values.
#
# Uses only R packages pinned in hyphae-runtime:v1 (terra 1.9-67) plus base R.
# Nothing is written to the data directory.
#
# SoilGrids strategy: the phh2o_0-5cm_mean.vrt is an XML mosaic of 7,692
# 600x600 px sub-tiles. terra::extract() on the remote VRT is extremely slow
# (GDAL opens remote sources repeatedly), so the VRT XML is parsed with base R,
# each projected (Interrupted Goode Homolosine) point is mapped to its VRT
# pixel (col, row) with terra::colFromX()/rowFromY(), matched to the VRT source
# whose DstRect contains that pixel, and only the sub-tiles that contain sample
# points are opened, each with terra::rast() on that single tile. For sources
# placed 1:1 (SrcRect size == DstRect size, all sources touched here) the value
# is the tile cell containing the point, identical to VRT sampling. Sources
# that the VRT resamples (SrcRect size != DstRect size) are reproduced by
# nearest-neighbour indexing through the SrcRect/DstRect mapping. Points not
# covered by any VRT source are NA.
#
# Scaling (verified from raster metadata):
#   CHELSA bio1 : INT2U, scale 0.1, offset -273.15 (terra applies scale/offset -> degC)
#   CHELSA bio12: INT2U, scale 0.1, offset 0       (terra applies scale -> mm/yr)
#   SoilGrids phh2o: INT2S, scale 1, offset 0, stored as pH * 10 -> divide by 10.
# Sampling: cell value at the point (terra extract method = "simple").

# GDAL /vsicurl/ tuning (must be set before terra opens any remote source).
Sys.setenv(
  GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR",
  CPL_VSIL_CURL_CACHE_SIZE = "268435456",
  VSI_CACHE = "TRUE",
  VSI_CACHE_SIZE = "268435456",
  GDAL_HTTP_MULTIPLEX = "YES",
  GDAL_HTTP_MAX_RETRY = "5",
  GDAL_HTTP_RETRY_DELAY = "2",
  GDAL_CACHEMAX = "512"
)

suppressPackageStartupMessages(library(terra))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2 || length(args) > 4) {
  stop("Usage: Rscript extract_rasters.R <coords_csv> <out_csv> [<data_dir>] [<manifest_csv>]")
}
coords_path <- args[[1]]
out_path <- args[[2]]
data_dir <- if (length(args) >= 3 && nzchar(args[[3]])) {
  args[[3]]
} else if (nzchar(Sys.getenv("HYPHAE_DATA_DIR"))) {
  Sys.getenv("HYPHAE_DATA_DIR")
} else {
  "/data"
}
manifest_path <- if (length(args) >= 4 && nzchar(args[[4]])) args[[4]] else ""

CHELSA_BASE_URL <- paste0(
  "/vsicurl/https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/",
  "1981-2010/bio/"
)
SOILGRIDS_BASE_URL <- "https://files.isric.org/soilgrids/latest/data/phh2o/"
SOILGRIDS_VRT_NAME <- "phh2o_0-5cm_mean.vrt"

terra::terraOptions(progress = 0)

resolve_chelsa <- function(fname) {
  local <- file.path(data_dir, "chelsa-v2.1", fname)
  if (file.exists(local)) {
    cat(sprintf("  using local %s\n", local))
    local
  } else {
    cat(sprintf("  using remote %s%s\n", CHELSA_BASE_URL, fname))
    paste0(CHELSA_BASE_URL, fname)
  }
}

coords <- utils::read.csv(coords_path, stringsAsFactors = FALSE)
stopifnot(all(c("coord_id", "latitude", "longitude") %in% names(coords)))
n <- nrow(coords)
cat(sprintf("extract_rasters.R: %d coordinates (data_dir=%s)\n", n, data_dir))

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
# Raw 0 and 65535 were treated as missing previously:
# scaled equivalents are -273.15 and 65535 * 0.1 - 273.15 = 6280.35.
v_bio1[!is.na(v_bio1) & (abs(v_bio1 + 273.15) < 1e-9 | abs(v_bio1 - 6280.35) < 1e-6)] <- NA
cat(sprintf("  CHELSA bio1 done in %.1fs (missing=%d)\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")), sum(is.na(v_bio1))))

t1 <- Sys.time()
bio12 <- terra::rast(resolve_chelsa("CHELSA_bio12_1981-2010_V.2.1.tif"))
check_scale(bio12, 0.1, 0, "CHELSA bio12")
v_bio12 <- terra::extract(bio12, pts, ID = FALSE)[[1]]
# Raw 65535 -> 6553.5 treated as missing.
v_bio12[!is.na(v_bio12) & abs(v_bio12 - 6553.5) < 1e-6] <- NA
cat(sprintf("  CHELSA bio12 done in %.1fs (missing=%d)\n",
            as.numeric(difftime(Sys.time(), t1, units = "secs")), sum(is.na(v_bio12))))

# ---------------------------------------------------------------- SoilGrids
t2 <- Sys.time()

local_vrt <- file.path(data_dir, "soilgrids-v2", SOILGRIDS_VRT_NAME)
if (file.exists(local_vrt)) {
  vrt_path <- local_vrt
  cat(sprintf("  using local %s\n", local_vrt))
} else {
  vrt_path <- tempfile(fileext = ".vrt")
  ok <- utils::download.file(paste0(SOILGRIDS_BASE_URL, SOILGRIDS_VRT_NAME), vrt_path,
                             mode = "wb", quiet = TRUE)
  if (!identical(ok, 0L)) stop("failed to download SoilGrids VRT")
  cat("  downloaded remote SoilGrids VRT\n")
}
xml <- paste(readLines(vrt_path, warn = FALSE), collapse = "\n")

xml_attr <- function(tag_text, attr) {
  m <- regmatches(tag_text, regexec(paste0(attr, '="([^"]*)"'), tag_text))
  vapply(m, function(z) if (length(z) == 2) z[[2]] else NA_character_, character(1))
}

hdr <- regmatches(xml, regexec('<VRTDataset[^>]*rasterXSize="([0-9]+)"[^>]*rasterYSize="([0-9]+)"', xml))[[1]]
if (length(hdr) != 3) stop("cannot parse VRTDataset size")
vrt_ncol <- as.integer(hdr[[2]])
vrt_nrow <- as.integer(hdr[[3]])
srs <- sub(".*<SRS>(.*?)</SRS>.*", "\\1", xml)
gt <- as.numeric(trimws(strsplit(sub(".*<GeoTransform>(.*?)</GeoTransform>.*", "\\1", xml), ",")[[1]]))
if (length(gt) != 6 || gt[2] <= 0 || gt[6] >= 0 || gt[3] != 0 || gt[5] != 0) {
  stop("unexpected SoilGrids VRT GeoTransform")
}
vrt_crs <- terra::crs(terra::rast(vrt_path))  # header only; sources are not read
template <- terra::rast(
  ncols = vrt_ncol, nrows = vrt_nrow,
  xmin = gt[1], xmax = gt[1] + gt[2] * vrt_ncol,
  ymax = gt[4], ymin = gt[4] + gt[6] * vrt_nrow,
  crs = vrt_crs
)

# Parse <ComplexSource> blocks.
blocks <- regmatches(xml, gregexpr("<ComplexSource>.*?</ComplexSource>", xml))[[1]]
n_sources_total <- length(gregexpr("<SourceFilename", xml)[[1]])
if (length(blocks) == 0 || n_sources_total != length(blocks)) {
  stop("unexpected SoilGrids VRT source structure")
}
src_file <- sub("^\\./", "", sub(".*<SourceFilename[^>]*>(.*?)</SourceFilename>.*", "\\1", blocks))
tag_of <- function(tag) {
  m <- regmatches(blocks, gregexpr(paste0("<", tag, "\\b[^>]*>"), blocks))
  vapply(m, function(z) if (length(z) == 1) z[[1]] else NA_character_, character(1))
}
src_tag <- tag_of("SrcRect")
dst_tag <- tag_of("DstRect")
if (anyNA(src_tag) || anyNA(dst_tag)) stop("VRT source without SrcRect/DstRect")
num_attr <- function(tags, a) as.numeric(xml_attr(tags, a))
src <- data.frame(
  file = src_file,
  sx = num_attr(src_tag, "xOff"), sy = num_attr(src_tag, "yOff"),
  sw = num_attr(src_tag, "xSize"), sh = num_attr(src_tag, "ySize"),
  dx = num_attr(dst_tag, "xOff"), dy = num_attr(dst_tag, "yOff"),
  dw = num_attr(dst_tag, "xSize"), dh = num_attr(dst_tag, "ySize"),
  stringsAsFactors = FALSE
)
stopifnot(!anyNA(src[, -1]))

pts_igh <- terra::project(pts, terra::crs(template))
xy <- terra::crds(pts_igh)
pcol <- terra::colFromX(template, xy[, 1]) - 1  # 0-based VRT pixel column
prow <- terra::rowFromY(template, xy[, 2]) - 1  # 0-based VRT pixel row

# Match each point to VRT sources whose DstRect contains its pixel.
src_of_point <- rep(NA_integer_, n)
for (i in seq_len(n)) {
  if (is.na(pcol[i]) || is.na(prow[i])) next
  hit <- which(pcol[i] >= src$dx & pcol[i] < src$dx + src$dw &
               prow[i] >= src$dy & prow[i] < src$dy + src$dh)
  if (length(hit) > 1) {
    stop(sprintf("coordinate %s falls in %d overlapping VRT sources", coords$coord_id[i], length(hit)))
  }
  if (length(hit) == 1) src_of_point[i] <- hit
}

v_ph_raw <- rep(NA_real_, n)
used <- sort(unique(stats::na.omit(src_of_point)))
n_local_verified <- 0L
if (nzchar(manifest_path)) {
  if (!file.exists(manifest_path)) {
    stop(sprintf("SoilGrids tile manifest missing: %s", manifest_path))
  }
  man <- utils::read.csv(manifest_path, stringsAsFactors = FALSE)
  if (!all(c("tile_rel_path", "source_type", "sha256") %in% names(man))) {
    stop("SoilGrids tile manifest missing required columns (tile_rel_path, source_type, sha256)")
  }
  used_rels <- src$file[used]
  missing_in_man <- setdiff(used_rels, man$tile_rel_path)
  if (length(missing_in_man) > 0) {
    stop(sprintf("SoilGrids tiles missing from manifest (%d), e.g. %s", length(missing_in_man), missing_in_man[[1]]))
  }
  man_idx <- match(used_rels, man$tile_rel_path)
  local_mask <- file.exists(file.path(data_dir, "soilgrids-v2", used_rels))
  local_rels <- used_rels[local_mask]
  if (length(local_rels) > 0) {
    local_full <- file.path(data_dir, "soilgrids-v2", local_rels)
    expected_shas <- man$sha256[man_idx[local_mask]]
    if (any(!nzchar(expected_shas) | is.na(expected_shas))) {
      stop("SoilGrids tile manifest missing sha256 for one or more local tiles")
    }
    sha_out <- system2("sha256sum", local_full, stdout = TRUE)
    if (length(sha_out) != length(local_full)) {
      stop("sha256sum output length mismatch during SoilGrids local tile verification")
    }
    actual_shas <- sub("^([0-9a-fA-F]{64})[[:space:]].*$", "\\1", sha_out)
    bad <- which(tolower(actual_shas) != tolower(expected_shas))
    if (length(bad) > 0) {
      b1 <- bad[[1]]
      stop(sprintf(
        "SoilGrids local tile SHA-256 mismatch for %s: live=%s, manifest=%s",
        local_rels[[b1]], actual_shas[[b1]], expected_shas[[b1]]
      ))
    }
    n_local_verified <- length(local_rels)
  }
}
n_local <- 0L
n_remote <- 0L
for (s in used) {
  idx <- which(src_of_point == s)
  rel <- src$file[s]
  local_tile <- file.path(data_dir, "soilgrids-v2", rel)
  if (file.exists(local_tile)) {
    tile_path <- local_tile
    n_local <- n_local + 1L
  } else {
    tile_path <- paste0("/vsicurl/", SOILGRIDS_BASE_URL, rel)
    n_remote <- n_remote + 1L
  }
  tile <- terra::rast(tile_path)
  if (src$sw[s] == src$dw[s] && src$sh[s] == src$dh[s]) {
    # 1:1 placement: the tile's own georeferencing locates the cell.
    vals <- terra::extract(tile, pts_igh[idx, ], ID = FALSE)[[1]]
  } else {
    # VRT resamples this source: nearest-neighbour through Src/Dst mapping.
    raw <- terra::values(tile, mat = FALSE)
    tcol <- src$sx[s] + floor((pcol[idx] - src$dx[s]) * src$sw[s] / src$dw[s])
    trow <- src$sy[s] + floor((prow[idx] - src$dy[s]) * src$sh[s] / src$dh[s])
    cell <- trow * terra::ncol(tile) + tcol + 1
    vals <- raw[cell]
  }
  v_ph_raw[idx] <- vals
}
# Raw nodata is -32768; nodata and non-positive values treated as missing; stored pH * 10.
v_ph_raw[!is.na(v_ph_raw) & v_ph_raw <= 0] <- NA
v_ph <- v_ph_raw / 10
cat(sprintf(
  "  SoilGrids phh2o done in %.1fs (missing=%d; points in VRT sources=%d, tiles opened=%d [local=%d, remote=%d, local_sha256_verified=%d])\n",
  as.numeric(difftime(Sys.time(), t2, units = "secs")), sum(is.na(v_ph)),
  sum(!is.na(src_of_point)), length(used), n_local, n_remote, n_local_verified
))

fmt17 <- function(x) ifelse(is.na(x), "", sprintf("%.17g", x))
out <- data.frame(
  coord_id = coords$coord_id,
  chelsa_bio1_c = fmt17(v_bio1),
  chelsa_bio12_mm = fmt17(v_bio12),
  soilgrids_ph_0_5cm = fmt17(v_ph),
  stringsAsFactors = FALSE
)
# 17 significant digits preserves float64 round-trip exactly.
utils::write.table(
  out, out_path, sep = ",", row.names = FALSE, col.names = TRUE,
  na = "", quote = FALSE
)
cat(sprintf("extract_rasters.R: wrote %s\n", out_path))
