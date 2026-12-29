#!/usr/bin/env Rscript
# Main figure for Node hyphae-2026-0002 (Hyphae Discovery Journal).
# Run from the repository root inside hyphae-runtime:v1:
#   Rscript journal/hyphae-2026-0002/make_figure.R
# Base R graphics + arrow + jsonlite only. All numbers are read from the Node's outputs.

suppressPackageStartupMessages({ library(arrow); library(jsonlite) })

NODE <- "hyphae-2026-0002"
SRC_CONTRASTS <- file.path("nodes", NODE, "data", "output", "study_paired_contrasts.parquet")
SRC_STATS     <- file.path("nodes", NODE, "data", "output", "stats.json")
if (!file.exists(SRC_CONTRASTS) || !file.exists(SRC_STATS)) stop("Run from the repository root.")
OUT <- file.path("journal", NODE)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

st <- jsonlite::read_json(SRC_STATS, simplifyVector = FALSE)
set.seed(st$random_seed)
prim <- Filter(function(x) identical(x$name, st$primary_test), st$tests)[[1]]
stopifnot(identical(prim$effect_size_metric, "hodges_lehmann_pseudomedian_diff_proportion"))

all_d <- as.data.frame(arrow::read_parquet(SRC_CONTRASTS))
need <- c("paper_ID", "n_samples", "qualifies_primary_min5", "median_ecm_share_its1",
          "median_ecm_share_its2", "median_diff_ecm_primary_share")
stopifnot(all(need %in% names(all_d)), !anyDuplicated(all_d$paper_ID))
d <- all_d[as.logical(all_d$qualifies_primary_min5), need]
stopifnot(!anyNA(d), prim$n == nrow(d))
d <- d[order(d$median_diff_ecm_primary_share, d$paper_ID), ]
rownames(d) <- NULL
n_excluded <- nrow(all_d) - nrow(d)

i1 <- 100 * d$median_ecm_share_its1
i2 <- 100 * d$median_ecm_share_its2
x  <- 100 * d$median_diff_ecm_primary_share
hl <- 100 * prim$effect_size; lo <- 100 * prim$ci_low; hi <- 100 * prim$ci_high
ci_lv <- 100 * prim$ci_level
n_st <- nrow(d); n_samples <- sum(d$n_samples)
n_pos <- sum(x > 0); n_neg <- sum(x < 0); n_zero <- sum(x == 0)
spans_zero <- lo <= 0 && hi >= 0
if (!spans_zero) stop("Primary CI no longer spans zero; review the 'inconclusive' framing.")

sgn <- function(v, dg = 1) vapply(v, function(z) {
  s <- formatC(abs(z), format = "f", digits = dg)
  if (as.numeric(s) == 0) return(s)
  paste0(if (z < 0) "\u2212" else "+", s) }, character(1), USE.NAMES = FALSE)
small <- function(v) vapply(v, function(z) {
  if (z == 0) return("0")
  dg <- if (abs(z) >= 0.1) 1 else if (abs(z) >= 0.01) 2 else if (abs(z) >= 0.001) 3 else 4
  paste0(if (z < 0) "\u2212" else "+", formatC(abs(z), format = "f", digits = dg)) }, character(1), USE.NAMES = FALSE)
tick <- function(v) ifelse(v < 0, paste0("\u2212", abs(v)), ifelse(v > 0, paste0("+", v), "0"))
cnt <- function(v) formatC(v, format = "d", big.mark = ",")

ITS1C <- "#0072B2"; ITS2C <- "#D55E00"; INK <- "#1A1A1A"; MID <- "#555555"
BAND <- "#F3F3F1"; FONT <- "NimbusSan"
W <- 12; H <- 6.75; PT <- 12

draw <- function() {
  par(family = FONT, bg = "white", fg = INK, mar = c(0, 0, 0, 0), xpd = NA, ps = PT)
  plot.new(); plot.window(xlim = c(0, W), ylim = c(0, H), xaxs = "i", yaxs = "i")
  Txt <- function(xx, yy, lab, size = 14, adj = c(0, 0.5), font = 1, col = INK)
    text(xx, yy, lab, adj = adj, cex = size / PT, font = font, col = col)
  Mk <- function(xx, yy, pch, col, size = 1.5, bg = col, lwd = 1.6)
    points(xx, yy, pch = pch, col = col, bg = bg, cex = size, lwd = lwd)

  Txt(0.30, 6.46, "Inconclusive: ITS1 and ITS2 ectomycorrhizal shares in the same forest-soil samples",
      size = 19, font = 2)
  Txt(0.30, 6.11, sprintf("Pooled ITS2 \u2212 ITS1 difference %s pp (%g%% CI %s to %s), which includes zero; %d studies, %s samples",
      sgn(hl, 3), ci_lv, sgn(lo, 3), sgn(hi, 3), n_st, cnt(n_samples)), size = 15.5, col = MID)

  # Shared geometry for both panels
  lab_r <- 2.65
  a0 <- 2.90; a1 <- 6.55
  b0 <- 7.00; b1 <- 10.12
  val_x <- b1 + 0.18
  right <- 11.72
  axis_y <- 1.06
  plot_top <- 5.31
  sep_y <- 2.20
  study_pad <- 0.025
  dy <- (plot_top - sep_y - 2 * study_pad) / n_st
  yy <- plot_top - study_pad - (n_st - seq_len(n_st) + 0.5) * dy
  yp <- 1.75

  for (k in seq_len(n_st)) if (k %% 2 == 0)
    rect(0.22, yy[k] - dy / 2, right, yy[k] + dy / 2, col = BAND, border = NA)

  # Right-aligned study IDs, scaled down only if needed to preserve the left margin.
  id_size <- 12
  id_width <- max(sapply(d$paper_ID, function(z) strwidth(z, units = "inches", cex = id_size / PT)))
  if (id_width > lab_r - 0.32) id_size <- id_size * (lab_r - 0.32) / id_width
  Txt(lab_r, yy, d$paper_ID, size = id_size, adj = c(1, 0.5))

  Xaxis <- function(x0, x1, mapper, ticks, labels, title, title_x = (x0 + x1) / 2) {
    segments(x0, axis_y, x1, axis_y, col = INK, lwd = 1.1)
    segments(mapper(ticks), axis_y, mapper(ticks), axis_y - 0.06, col = INK, lwd = 1.1)
    Txt(mapper(ticks), axis_y - 0.12, labels, size = 12.5, adj = c(0.5, 1))
    Txt(title_x, 0.52, title, size = 13.5, adj = c(0.5, 0.5))
  }

  Txt(a0, 5.80, "a", size = 19, font = 2)
  Txt(a0 + 0.30, 5.80, "Study medians by ITS subregion", size = 16, font = 2)
  Mk(a0 + 0.08, 5.47, 22, ITS1C, 1.5)
  Txt(a0 + 0.23, 5.47, "ITS1", size = 13.5)
  Mk(a0 + 1.35, 5.47, 24, ITS2C, 1.6)
  Txt(a0 + 1.52, 5.47, "ITS2", size = 13.5)

  Txt(b0, 5.80, "b", size = 19, font = 2)
  Txt(b0 + 0.30, 5.80, "Difference, ITS2 − ITS1", size = 16, font = 2)

  # ---- a -----------------------------------------------------------------------
  atop <- ceiling(max(i1, i2) / 20) * 20
  AX <- function(v) a0 + v / (atop + 2) * (a1 - a0)
  at <- seq(0, atop, by = 20)
  segments(AX(at), sep_y, AX(at), plot_top, col = "#E3E3E3", lwd = 0.8)
  segments(AX(i1), yy, AX(i2), yy, col = "#8C8C8C", lwd = 1.8)
  Mk(AX(i1), yy, 22, ITS1C, 1.4)
  Mk(AX(i2), yy, 24, ITS2C, 1.45)
  a_title <- "Ectomycorrhizal share of genus-assigned reads (%)"
  a_title_w <- strwidth(a_title, units = "inches", cex = 13.5 / PT)
  Xaxis(a0, a1, AX, at, as.character(at), a_title,
        title_x = min((a0 + a1) / 2, a1 + 0.12 - a_title_w / 2))

  # ---- b -----------------------------------------------------------------------
  # One tick every ten percentage points.
  bt_low <- if (min(x, lo) <= -5) floor(min(x, lo) / 10) * 10 else 0
  bt_high <- floor(max(x, hi) / 10) * 10
  if (max(x, hi) - bt_high >= 5) bt_high <- bt_high + 10
  bt <- seq(bt_low, bt_high, by = 10)
  bl <- min(bt_low, min(x, lo)) - 1.5
  bh <- max(bt_high, max(x, hi)) + 1
  BX <- function(v) b0 + (v - bl) / (bh - bl) * (b1 - b0)
  segments(BX(bt[bt != 0]), sep_y, BX(bt[bt != 0]), plot_top, col = "#E3E3E3", lwd = 0.8)
  segments(BX(0), axis_y, BX(0), plot_top, col = MID, lwd = 1.2, lty = 2)
  segments(BX(0), yy, BX(x), yy, col = "#9A9A9A", lwd = 1.8)
  Mk(BX(x[x > 0]), yy[x > 0], 24, ITS2C, 1.45)
  Mk(BX(x[x < 0]), yy[x < 0], 25, ITS1C, 1.45)
  if (any(x == 0)) Mk(BX(x[x == 0]), yy[x == 0], 22, MID, 1.2, bg = "white", lwd = 1.8)

  # A single value column starts a fixed distance to the right of panel b.
  ci_text <- sprintf("[%s, %s]", sgn(lo, 3), sgn(hi, 3))
  Txt(val_x, 5.47, "pp", size = 12.5, adj = c(0, 0.5), font = 2)
  Txt(val_x, yy, small(x), size = 11.5, adj = c(0, 0.5), col = MID)

  # ---- pooled row, inside the plot area and above both x-axes -----------------
  segments(0.22, sep_y, right, sep_y, col = "#8A8A8A", lwd = 0.8)
  Txt(lab_r, yp, sprintf("Pooled (n = %d studies)", n_st), size = 12, adj = c(1, 0.5), font = 2)
  Txt(val_x, yp + 0.24, sgn(hl, 3), size = 12, font = 2)
  Txt(val_x, yp, ci_text, size = 12, font = 2)
  Txt(val_x, yp - 0.24, sprintf("%g%% CI", ci_lv), size = 12, col = MID)
  segments(BX(lo), yp, BX(hi), yp, col = INK, lwd = 3)
  segments(c(BX(lo), BX(hi)), yp - 0.075, c(BX(lo), BX(hi)), yp + 0.075, col = INK, lwd = 2)
  Mk(BX(hl), yp, 23, INK, 1.8)

  # Dedicated space below the study rows: the inset covers no data or gridlines.
  ix0 <- a0; ix1 <- a1
  rect(ix0, axis_y + 0.07, ix1, sep_y - 0.07, col = "white", border = "#BBBBBB", lwd = 1)
  Txt(ix0 + 0.12, sep_y - 0.22, "Pooled estimate (zoomed x-axis)", size = 12.5, font = 2)
  zx0 <- ix0 + 0.24; zx1 <- ix1 - 0.24
  zl <- min(-0.5, floor(lo * 2) / 2)
  zh <- max(2, ceiling(hi * 2) / 2)
  ZX <- function(v) zx0 + (v - zl) / (zh - zl) * (zx1 - zx0)
  za <- yp - 0.20
  segments(ZX(0), za, ZX(0), sep_y - 0.36, col = MID, lwd = 1.2, lty = 2)
  segments(ZX(lo), yp, ZX(hi), yp, col = INK, lwd = 3)
  segments(c(ZX(lo), ZX(hi)), yp - 0.075, c(ZX(lo), ZX(hi)), yp + 0.075, col = INK, lwd = 2)
  Mk(ZX(hl), yp, 23, INK, 1.8)
  segments(zx0, za, zx1, za, col = INK, lwd = 1)
  zt <- c(zl, seq(0, zh, by = 0.5))
  segments(ZX(zt), za, ZX(zt), za - 0.045, col = INK, lwd = 1)
  Txt(ZX(zt), za - 0.08, tick(zt), size = 11.5, adj = c(0.5, 1))
  # Connector from the inset to the same pooled estimate in panel b.
  arrows(ix1, yp, BX(lo) - 0.13, yp, length = 0.07, angle = 25, code = 2,
         col = MID, lwd = 1.2)

  Xaxis(b0, b1, BX, bt, tick(bt), "Difference (percentage points, pp)")

  Txt(0.30, 0.21, sprintf("Pooled: Hodges–Lehmann. %d higher in ITS2 (▲), %d higher in ITS1 (▼), %d exactly zero (□). %d further studies (<5 samples) excluded. No equivalence test run.",
      n_pos, n_neg, n_zero, n_excluded), size = 11.5, col = MID)
}

for (k in c("png", "svg", "pdf")) {
  fp <- file.path(OUT, paste0("figure.", k))
  if (k == "png") png(fp, width = W, height = H, units = "in", res = 300, type = "cairo", family = FONT, pointsize = PT)
  if (k == "svg") svg(fp, width = W, height = H, family = FONT, pointsize = PT)
  if (k == "pdf") cairo_pdf(fp, width = W, height = H, family = FONT, pointsize = PT)
  draw(); invisible(dev.off())
}

cap <- sprintf(paste0("Inconclusive: across %d GlobalFungi 6 forest-soil studies (%s samples), the pooled difference in ectomycorrhizal share of ",
  "genus-assigned reads between the ITS2 and ITS1 subregions of the same full-ITS amplicon was %s percentage points (Hodges\u2013Lehmann estimate; ",
  "%g%% bootstrap CI %s to %s), and no equivalence test was run."),
  n_st, cnt(n_samples), sgn(hl, 3), ci_lv, sgn(lo, 3), sgn(hi, 3))
alt <- sprintf(paste0("Row chart of %d studies ordered by difference: panel a pairs each study's ITS1 (blue square) and ITS2 (orange triangle) median ",
  "ectomycorrhizal share, and panel b shows each study's ITS2-minus-ITS1 difference in percentage points, with %d studies higher in ITS2, %d higher in ITS1 ",
  "and %d at zero; the pooled estimate below is %s percentage points with a %g%% CI from %s to %s that includes zero, so the result is inconclusive."),
  n_st, n_pos, n_neg, n_zero, sgn(hl, 3), ci_lv, sgn(lo, 3), sgn(hi, 3))
writeLines(c(paste0("**Caption.** ", cap), "", paste0("**Alt text.** ", alt)), file.path(OUT, "caption.md"), useBytes = TRUE)
cat(sprintf("HL %s CI [%s, %s] n=%d samples=%d pos=%d neg=%d zero=%d excl=%d\n", sgn(hl, 4), sgn(lo, 4), sgn(hi, 4), n_st, n_samples, n_pos, n_neg, n_zero, n_excluded))
