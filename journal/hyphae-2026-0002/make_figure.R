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

  Txt(0.30, 6.42, "Inconclusive: ITS1 and ITS2 ectomycorrhizal shares in the same forest-soil samples",
      size = 19, font = 2)
  Txt(0.30, 6.06, sprintf("Pooled ITS2 \u2212 ITS1 difference %s pp (%g%% CI %s to %s), which includes zero; %d studies, %s samples",
      sgn(hl, 3), ci_lv, sgn(lo, 3), sgn(hi, 3), n_st, cnt(n_samples)), size = 15.5, col = MID)

  top <- 5.05; bot <- 1.45
  dy <- (top - bot) / (n_st - 1)
  yy <- top - (n_st - seq_len(n_st)) * dy
  for (k in seq_len(n_st)) if (k %% 2 == 0)
    rect(0.22, yy[k] - dy / 2, 11.70, yy[k] + dy / 2, col = BAND, border = NA)

  lab_r <- 2.40
  Txt(lab_r, yy, d$paper_ID, size = 12.5, adj = c(1, 0.5))

  # ---- a: paired subregion medians ----------------------------------------------
  a0 <- 2.70; a1 <- 6.40
  atop <- ceiling(max(i1, i2) / 20) * 20
  AX <- function(v) a0 + v / (atop + 2) * (a1 - a0)
  Txt(0.30, 5.66, "a", size = 19, font = 2)
  Txt(0.62, 5.66, "Study medians by ITS subregion", size = 16, font = 2)
  Mk(5.05, 5.66, 22, ITS1C, 1.5); Txt(5.20, 5.66, "ITS1", size = 13.5)
  Mk(5.80, 5.66, 24, ITS2C, 1.6); Txt(5.97, 5.66, "ITS2", size = 13.5)
  at <- seq(0, atop, by = 20)
  segments(AX(at), bot - dy / 2, AX(at), top + dy / 2, col = "#E3E3E3", lwd = 0.8)
  segments(AX(i1), yy, AX(i2), yy, col = "#8C8C8C", lwd = 1.8)
  Mk(AX(i1), yy, 22, ITS1C, 1.45)
  Mk(AX(i2), yy, 24, ITS2C, 1.55)
  segments(a0, bot - dy / 2 - 0.02, a1, bot - dy / 2 - 0.02, col = INK, lwd = 1)
  segments(AX(at), bot - dy / 2 - 0.02, AX(at), bot - dy / 2 - 0.10, col = INK, lwd = 1)
  Txt(AX(at), bot - dy / 2 - 0.26, at, size = 12.5, adj = c(0.5, 0.5))
  Txt((a0 + a1) / 2, 0.62, "Ectomycorrhizal share of genus-assigned reads (%)",
      size = 13.5, adj = c(0.5, 0.5))

  # ---- b: differences -------------------------------------------------------------
  b0 <- 7.05; b1 <- 10.75
  bl <- floor(min(0, min(x)) / 10) * 10 - 2
  bh <- ceiling(max(x) / 10) * 10 + 1
  BX <- function(v) b0 + (v - bl) / (bh - bl) * (b1 - b0)
  Txt(6.85, 5.66, "b", size = 19, font = 2)
  Txt(7.17, 5.66, "Difference, ITS2 \u2212 ITS1", size = 16, font = 2)
  bt <- seq(ceiling(bl / 10) * 10, floor(bh / 10) * 10, by = 10)
  segments(BX(bt[bt != 0]), bot - dy / 2, BX(bt[bt != 0]), top + dy / 2, col = "#E3E3E3", lwd = 0.8)
  segments(BX(0), bot - dy / 2, BX(0), top + dy / 2 + 0.05, col = MID, lwd = 1.2, lty = 2)
  segments(BX(0), yy, BX(x), yy, col = "#9A9A9A", lwd = 1.8)
  Mk(BX(x[x > 0]), yy[x > 0], 24, ITS2C, 1.6)
  Mk(BX(x[x < 0]), yy[x < 0], 25, ITS1C, 1.6)
  Mk(BX(x[x == 0]), yy[x == 0], 22, MID, 1.3, bg = "white", lwd = 1.8)

  yp <- 0.98
  segments(6.85, 1.22, 11.70, 1.22, col = INK, lwd = 1)
  Txt(lab_r, yp, sprintf("Pooled, %d studies", n_st), size = 13.5, adj = c(1, 0.5), font = 2)
  segments(BX(0), yp - 0.17, BX(0), yp + 0.17, col = MID, lwd = 1.2, lty = 2)
  segments(BX(lo), yp, BX(hi), yp, col = INK, lwd = 3)
  segments(c(BX(lo), BX(hi)), yp - 0.10, c(BX(lo), BX(hi)), yp + 0.10, col = INK, lwd = 2.2)
  Mk(BX(hl), yp, 23, INK, 1.9)
  Txt(BX(hi) + 0.5, yp, sprintf("%g%% CI %s to %s", ci_lv, sgn(lo, 3), sgn(hi, 3)), size = 12.5, col = MID)
  Txt(11.78, yp, sgn(hl, 3), size = 13.5, adj = c(1, 0.5), font = 2)

  # zoomed view of the pooled estimate, whose CI is narrower than one marker on the full scale
  zx0 <- 9.05; zx1 <- 11.45
  zl <- -0.5; zh <- 2.0
  ZX <- function(v) zx0 + (v - zl) / (zh - zl) * (zx1 - zx0)
  zy_top <- 3.95; zy_bot <- 2.95
  rect(zx0 - 0.25, zy_bot, zx1 + 0.25, zy_top + 0.42, col = "white", border = "#BBBBBB", lwd = 1)
  Txt(zx0 - 0.15, zy_top + 0.22, "Pooled estimate, zoomed", size = 12.5, font = 2)
  segments(ZX(0), zy_bot + 0.42, ZX(0), zy_top - 0.02, col = MID, lwd = 1.2, lty = 2)
  zc <- (zy_top + zy_bot) / 2 + 0.12
  segments(ZX(lo), zc, ZX(hi), zc, col = INK, lwd = 3)
  segments(c(ZX(lo), ZX(hi)), zc - 0.09, c(ZX(lo), ZX(hi)), zc + 0.09, col = INK, lwd = 2.2)
  Mk(ZX(hl), zc, 23, INK, 1.8)
  segments(zx0, zy_bot + 0.42, zx1, zy_bot + 0.42, col = INK, lwd = 1)
  zt <- c(-0.5, 0, 0.5, 1, 1.5, 2)
  segments(ZX(zt), zy_bot + 0.42, ZX(zt), zy_bot + 0.35, col = INK, lwd = 1)
  Txt(ZX(zt), zy_bot + 0.20, tick(zt), size = 11.5, adj = c(0.5, 0.5))
  segments(BX(hl), yp + 0.16, BX(hl), zy_bot, col = "#999999", lwd = 0.9, lty = 3)
  segments(b0, bot - dy / 2 - 0.02, b1, bot - dy / 2 - 0.02, col = INK, lwd = 1)
  segments(BX(bt), bot - dy / 2 - 0.02, BX(bt), bot - dy / 2 - 0.10, col = INK, lwd = 1)
  Txt(BX(bt), bot - dy / 2 - 0.26, tick(bt), size = 12.5, adj = c(0.5, 0.5))
  Txt((b0 + b1) / 2, 0.62, "Difference (percentage points, pp)", size = 13.5, adj = c(0.5, 0.5))

  Txt(0.30, 0.24, sprintf("Pooled: Hodges–Lehmann. %d higher in ITS2 (▲), %d higher in ITS1 (▼), %d exactly zero (□). %d further studies (<5 samples) excluded. No equivalence test run.",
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
