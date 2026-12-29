#!/usr/bin/env Rscript
# Main figure for Node hyphae-2026-0001 (Hyphae Discovery Journal).
# Run from the repository root inside hyphae-runtime:v1:
#   Rscript journal/hyphae-2026-0001/make_figure.R
# Base R graphics + arrow + jsonlite only. All numbers are read from the Node's outputs.

suppressPackageStartupMessages({ library(arrow); library(jsonlite) })

NODE <- "hyphae-2026-0001"
SRC_CONTRASTS <- file.path("nodes", NODE, "data", "output", "study_paired_contrasts.parquet")
SRC_STATS     <- file.path("nodes", NODE, "data", "output", "stats.json")
if (!file.exists(SRC_CONTRASTS) || !file.exists(SRC_STATS)) stop("Run from the repository root.")
OUT <- file.path("journal", NODE)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

st <- jsonlite::read_json(SRC_STATS, simplifyVector = FALSE)
set.seed(st$random_seed)
prim <- Filter(function(x) identical(x$name, st$primary_test), st$tests)[[1]]
stopifnot(identical(prim$effect_size_metric, "hodges_lehmann_pseudomedian_diff_proportion"))

d <- as.data.frame(arrow::read_parquet(SRC_CONTRASTS))
need <- c("paper_ID", "n_total", "forest_median_pp_primary", "cropland_median_pp_primary", "diff_pp_primary")
stopifnot(all(need %in% names(d)), !anyDuplicated(d$paper_ID))
d <- d[, need]
stopifnot(!anyNA(d), prim$n == nrow(d))
# internal consistency: stored difference equals cropland minus forest median
stopifnot(max(abs(d$diff_pp_primary - (d$cropland_median_pp_primary - d$forest_median_pp_primary))) < 1e-9)
d <- d[order(d$diff_pp_primary, d$paper_ID), ]
rownames(d) <- NULL

f  <- 100 * d$forest_median_pp_primary
c_ <- 100 * d$cropland_median_pp_primary
x  <- 100 * d$diff_pp_primary
hl <- 100 * prim$effect_size; lo <- 100 * prim$ci_low; hi <- 100 * prim$ci_high
ci_lv <- 100 * prim$ci_level
n_st <- nrow(d); n_samples <- sum(d$n_total)
n_pos <- sum(d$diff_pp_primary > 0); n_neg <- sum(d$diff_pp_primary < 0); n_zero <- sum(d$diff_pp_primary == 0)

sgn <- function(v, dg = 1) vapply(v, function(z) {
  s <- formatC(abs(z), format = "f", digits = dg)
  if (as.numeric(s) == 0) return(s)
  paste0(if (z < 0) "\u2212" else "+", s) }, character(1), USE.NAMES = FALSE)
tick <- function(v) ifelse(v < 0, paste0("\u2212", abs(v)), ifelse(v > 0, paste0("+", v), "0"))
cnt <- function(v) formatC(v, format = "d", big.mark = ",")

FOREST <- "#0072B2"; CROP <- "#D55E00"; INK <- "#1A1A1A"; MID <- "#555555"
BAND <- "#F3F3F1"; RULE <- "#CFCFCF"; FONT <- "NimbusSan"
W <- 12; H <- 6.75; PT <- 12

draw <- function() {
  par(family = FONT, bg = "white", fg = INK, mar = c(0, 0, 0, 0), xpd = NA, ps = PT)
  plot.new(); plot.window(xlim = c(0, W), ylim = c(0, H), xaxs = "i", yaxs = "i")
  Txt <- function(xx, yy, lab, size = 14, adj = c(0, 0.5), font = 1, col = INK)
    text(xx, yy, lab, adj = adj, cex = size / PT, font = font, col = col)
  Mk <- function(xx, yy, pch, col, size = 1.5, bg = col, lwd = 1.6)
    points(xx, yy, pch = pch, col = col, bg = bg, cex = size, lwd = lwd)

  # ---- title -------------------------------------------------------------------
  Txt(0.30, 6.42, "Cropland soils have a higher plant-pathogen share than forest soils within the same studies",
      size = 19, font = 2)
  Txt(0.30, 6.06, sprintf("%d of %d paired GlobalFungi 6 studies (%s soil samples) have a higher cropland median",
      n_pos, n_st, cnt(n_samples)), size = 15, col = MID)

  # ---- rows ---------------------------------------------------------------------
  top <- 5.05; bot <- 1.45
  dy <- (top - bot) / (n_st - 1)
  yy <- top - (n_st - seq_len(n_st)) * dy   # largest difference at top (d sorted ascending)
  for (k in seq_len(n_st)) if (k %% 2 == 0) {
    rect(0.22, yy[k] - dy / 2, 11.80, yy[k] + dy / 2, col = BAND, border = NA)
  }

  # label column
  lab_r <- 2.62
  Txt(lab_r, yy, d$paper_ID, size = 12, adj = c(1, 0.5))

  # ---- a: paired medians ---------------------------------------------------------
  a0 <- 2.90; a1 <- 6.55
  amax <- max(f, c_); atop <- ceiling(amax / 10) * 10
  AX <- function(v) a0 + v / (atop + 1) * (a1 - a0)
  Txt(0.30, 5.66, "a", size = 19, font = 2)
  Txt(0.62, 5.66, "Study medians by land use", size = 16, font = 2)
  # legend
  Mk(4.55, 5.66, 21, FOREST, 1.5); Txt(4.70, 5.66, "Forest", size = 13.5)
  Mk(5.45, 5.66, 24, CROP, 1.6);   Txt(5.62, 5.66, "Cropland", size = 13.5)
  at <- seq(0, atop, by = 10)
  segments(AX(at), bot - dy / 2, AX(at), top + dy / 2, col = "#E3E3E3", lwd = 0.8)
  segments(AX(f), yy, AX(c_), yy, col = "#8C8C8C", lwd = 1.8)
  Mk(AX(f), yy, 21, FOREST, 1.5)
  Mk(AX(c_), yy, 24, CROP, 1.6)
  segments(a0, bot - dy / 2 - 0.02, a1, bot - dy / 2 - 0.02, col = INK, lwd = 1)
  segments(AX(at), bot - dy / 2 - 0.02, AX(at), bot - dy / 2 - 0.10, col = INK, lwd = 1)
  Txt(AX(at), bot - dy / 2 - 0.26, at, size = 12.5, adj = c(0.5, 0.5))
  Txt((a0 + a1) / 2, 0.62, "Plant-pathogen share of genus-assigned ITS reads (%)",
      size = 13.5, adj = c(0.5, 0.5))

  # ---- b: differences -------------------------------------------------------------
  b0 <- 7.05; b1 <- 10.55
  bmin <- min(0, min(x)); bmax <- max(x)
  bl <- floor(bmin / 10) * 10 - 2; bh <- ceiling(bmax / 10) * 10 + 1
  BX <- function(v) b0 + (v - bl) / (bh - bl) * (b1 - b0)
  Txt(6.85, 5.66, "b", size = 19, font = 2)
  Txt(7.17, 5.66, "Difference, cropland \u2212 forest", size = 16, font = 2)
  bt <- seq(ceiling(bl / 10) * 10, floor(bh / 10) * 10, by = 10)
  segments(BX(bt[bt != 0]), bot - dy / 2, BX(bt[bt != 0]), top + dy / 2, col = "#E3E3E3", lwd = 0.8)
  segments(BX(0), bot - dy / 2 - 0.0, BX(0), top + dy / 2 + 0.05, col = MID, lwd = 1.2, lty = 2)
  segments(BX(0), yy, BX(x), yy, col = "#9A9A9A", lwd = 1.8)
  pos <- x > 0
  Mk(BX(x[pos]), yy[pos], 24, CROP, 1.6)
  Mk(BX(x[!pos & x != 0]), yy[!pos & x != 0], 25, FOREST, 1.6)
  if (any(x == 0)) Mk(BX(x[x == 0]), yy[x == 0], 22, MID, 1.2, bg = "white")
  Txt(11.78, 5.40, "pp", size = 13.5, adj = c(1, 0.5), font = 2)
  Txt(11.78, yy, sgn(x), size = 12, adj = c(1, 0.5), col = MID)

  # pooled row
  yp <- 0.98
  segments(6.85, 1.22, 11.80, 1.22, col = INK, lwd = 1)
  Txt(lab_r, yp, sprintf("Pooled, %d studies", n_st), size = 13.5, adj = c(1, 0.5), font = 2)
  segments(BX(0), yp - 0.17, BX(0), yp + 0.17, col = MID, lwd = 1.2, lty = 2)
  segments(BX(lo), yp, BX(hi), yp, col = INK, lwd = 3)
  segments(c(BX(lo), BX(hi)), yp - 0.10, c(BX(lo), BX(hi)), yp + 0.10, col = INK, lwd = 2.2)
  Mk(BX(hl), yp, 23, INK, 1.9)
  Txt(11.78, yp, sgn(hl), size = 13.5, adj = c(1, 0.5), font = 2)
  Txt(BX(hi) + 0.5, yp, sprintf("%g%% CI %s to %s", ci_lv, sgn(lo), sgn(hi)), size = 12.5, col = MID)
  segments(b0, bot - dy / 2 - 0.02, b1, bot - dy / 2 - 0.02, col = INK, lwd = 1)
  segments(BX(bt), bot - dy / 2 - 0.02, BX(bt), bot - dy / 2 - 0.10, col = INK, lwd = 1)
  Txt(BX(bt), bot - dy / 2 - 0.26, tick(bt), size = 12.5, adj = c(0.5, 0.5))
  Txt((b0 + b1) / 2, 0.62, "Difference (percentage points, pp)", size = 13.5, adj = c(0.5, 0.5))

  # footer
  Txt(0.30, 0.22, sprintf("Pooled = Hodges\u2013Lehmann estimate of the typical study difference: %s pp, %g%% bootstrap CI %s to %s pp. Study rows show no individual CI.",
      sgn(hl), ci_lv, sgn(lo), sgn(hi)), size = 12.5, col = MID)
}

for (k in c("png", "svg", "pdf")) {
  fp <- file.path(OUT, paste0("figure.", k))
  if (k == "png") png(fp, width = W, height = H, units = "in", res = 300, type = "cairo", family = FONT, pointsize = PT)
  if (k == "svg") svg(fp, width = W, height = H, family = FONT, pointsize = PT)
  if (k == "pdf") cairo_pdf(fp, width = W, height = H, family = FONT, pointsize = PT)
  draw(); invisible(dev.off())
}

cap <- sprintf(paste0("Within %d paired GlobalFungi 6 studies (%s soil samples), cropland soils have a higher study-median primary ",
  "plant-pathogen share of genus-assigned fungal ITS reads than forest soils in %d of %d studies, with a pooled Hodges\u2013Lehmann ",
  "difference of %s percentage points (%g%% bootstrap CI %s to %s)."),
  n_st, cnt(n_samples), n_pos, n_st, sgn(hl), ci_lv, sgn(lo), sgn(hi))
alt <- sprintf(paste0("Row chart of %d studies ordered by difference: panel a pairs each study's forest (blue circle) and cropland ",
  "(orange triangle) median plant-pathogen share, and panel b shows each study's cropland-minus-forest difference in percentage points, ",
  "with %d studies higher in cropland (orange upward triangles) and %d higher in forest (blue downward triangles); the pooled estimate below is ",
  "%s percentage points with a %g%% CI from %s to %s that excludes zero."),
  n_st, n_pos, n_neg, sgn(hl), ci_lv, sgn(lo), sgn(hi))
writeLines(c(paste0("**Caption.** ", cap), "", paste0("**Alt text.** ", alt)), file.path(OUT, "caption.md"), useBytes = TRUE)
cat(sprintf("HL %s CI [%s, %s] n=%d samples=%d pos=%d neg=%d zero=%d\n", sgn(hl, 3), sgn(lo, 3), sgn(hi, 3), n_st, n_samples, n_pos, n_neg, n_zero))
