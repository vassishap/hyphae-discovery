#!/usr/bin/env Rscript
# Main figure for Node hyphae-2026-0001 (Hyphae Discovery Journal).
#
# Run from the repository root inside ghcr.io/vassishap/hyphae-discovery/hyphae-runtime:v1:
#   Rscript journal/hyphae-2026-0001/make_figure.R
#
# Reads only this Node's own output tables and writes figure.png (300 dpi) and
# figure.svg next to this script. Uses base R graphics plus arrow (read parquet)
# and jsonlite (read stats.json), all present in hyphae-runtime:v1.
# Note: hyphae-runtime:v1 has no matplotlib, so the script is written in R.

suppressPackageStartupMessages({
  library(arrow)
  library(jsonlite)
})

NODE <- "hyphae-2026-0001"
SRC_CONTRASTS <- file.path("nodes", NODE, "data", "output", "study_paired_contrasts.parquet")
SRC_STATS     <- file.path("nodes", NODE, "data", "output", "stats.json")
stopifnot("run this script from the repository root" =
            file.exists(SRC_CONTRASTS) && file.exists(SRC_STATS))

OUT_DIR <- file.path("journal", NODE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

set.seed(20260001)  # nothing random is drawn; fixed for determinism

# ---- data: every plotted number is read from the Node's files ----------------
d <- as.data.frame(arrow::read_parquet(SRC_CONTRASTS))
need <- c("paper_ID", "n_total", "forest_median_pp_primary",
          "cropland_median_pp_primary", "diff_pp_primary")
stopifnot(all(need %in% names(d)))
d <- d[order(d$diff_pp_primary, d$paper_ID), need]
rownames(d) <- NULL

st <- jsonlite::read_json(SRC_STATS, simplifyVector = FALSE)
prim <- Filter(function(x) identical(x$name, st$primary_test), st$tests)[[1]]
hl    <- prim$effect_size
lo    <- prim$ci_low
hi    <- prim$ci_high
n_st  <- prim$n
ci_lv <- prim$ci_level
stopifnot(identical(prim$effect_size_metric, "hodges_lehmann_pseudomedian_diff_proportion"),
          n_st == nrow(d))

n_samples <- sum(d$n_total)
n_pos <- sum(d$diff_pp_primary > 0)
n_neg <- sum(d$diff_pp_primary < 0)

pp <- function(x, digits = 1) {
  s <- formatC(abs(100 * x), format = "f", digits = digits)
  ifelse(x < 0, paste0("\u2212", s), paste0("+", s))
}
sgn <- function(v) ifelse(v < 0, paste0("\u2212", abs(v)), ifelse(v > 0, paste0("+", v), "0"))

# ---- style (Okabe-Ito palette) ----------------------------------------------
FOREST   <- "#0072B2"
CROPLAND <- "#D55E00"
INK      <- "#1A1A1A"
GREY     <- "#A6A6A6"
FONT     <- "NimbusSan"
W_IN <- 8
H_IN <- 4.5

draw <- function() {
  par(family = FONT, bg = "white", fg = INK, col.axis = INK, col.lab = INK,
      las = 1, xpd = NA, lend = "butt")

  k <- nrow(d)
  ypos <- seq_len(k)            # smallest difference at the bottom
  ylim <- c(-2.9, k + 0.7)
  ypool <- -1.75

  # columns: study labels | panel A | panel B
  layout(matrix(c(1, 2, 3), nrow = 1), widths = c(0.30, 0.40, 0.36))
  # room for the title block at the top
  par(oma = c(0, 0, 3.3, 0))

  # ---------- study labels -----------------------------------------------------
  par(mar = c(4.3, 0.3, 2.2, 0))
  plot.new()
  plot.window(xlim = c(0, 1), ylim = ylim, xaxs = "i", yaxs = "i")
  text(1, ypos, d$paper_ID, adj = c(1, 0.5), cex = 0.66, col = INK)
  text(1, ypool, sprintf("Pooled estimate\n(%d studies)", n_st), adj = c(1, 0.5),
       cex = 0.7, font = 2, col = INK)

  # ---------- Panel A: paired study medians ------------------------------------
  par(mar = c(4.3, 0.9, 2.2, 0.6))
  xmax <- max(d$forest_median_pp_primary, d$cropland_median_pp_primary) * 100
  xtop <- ceiling(xmax / 10) * 10
  plot(NA, xlim = c(0, xtop + 2), ylim = ylim, yaxt = "n", xaxt = "n",
       xlab = "", ylab = "", bty = "n", xaxs = "i", yaxs = "i")
  xt <- seq(0, xtop, by = 10)
  abline(v = xt, col = "#E8E8E8", lwd = 0.8)
  segments(d$forest_median_pp_primary * 100, ypos,
           d$cropland_median_pp_primary * 100, ypos, col = GREY, lwd = 1.8)
  points(d$forest_median_pp_primary * 100, ypos, pch = 21, bg = FOREST,
         col = FOREST, cex = 1.15)
  points(d$cropland_median_pp_primary * 100, ypos, pch = 24, bg = CROPLAND,
         col = CROPLAND, cex = 1.2)
  axis(1, at = xt, labels = xt, tick = FALSE, line = -0.5, cex.axis = 0.85)
  mtext("Plant-pathogen share of genus-assigned\nITS reads (%)", side = 1,
        line = 2.9, cex = 0.82)
  mtext("A", side = 3, line = 0.7, at = 0, adj = 0, font = 2, cex = 1.05)
  mtext("Study median in each land use", side = 3, line = 0.75, at = 3.2,
        adj = 0, cex = 0.88)
  # separator above the pooled row (no pooled value is plotted in panel A)
  segments(-1, -0.45, xtop + 2, -0.45, col = "#DDDDDD", lwd = 0.8)
  legend(xtop + 2, -0.9, xjust = 1, yjust = 0.5, bty = "n", horiz = TRUE,
         legend = c("Forest", "Cropland"), pch = c(21, 24),
         pt.bg = c(FOREST, CROPLAND), col = c(FOREST, CROPLAND),
         cex = 0.85, pt.cex = 1.15, x.intersp = 0.7)

  # ---------- Panel B: within-study differences + pooled estimate --------------
  par(mar = c(4.3, 0.9, 2.2, 0.4))
  dmin <- min(d$diff_pp_primary, lo) * 100
  dmax <- max(d$diff_pp_primary, hi) * 100
  xlim <- c(floor(dmin / 10) * 10 - 1, ceiling(dmax / 10) * 10 + 1)
  plot(NA, xlim = xlim, ylim = ylim, yaxt = "n", xaxt = "n", xlab = "", ylab = "",
       bty = "n", xaxs = "i", yaxs = "i")
  xt2 <- seq(ceiling(xlim[1] / 10) * 10, floor(xlim[2] / 10) * 10, by = 10)
  abline(v = xt2, col = "#E8E8E8", lwd = 0.8)
  abline(v = 0, col = "#555555", lwd = 1.1, lty = 2)
  segments(0, ypos, d$diff_pp_primary * 100, ypos, col = "#C8C8C8", lwd = 1.6)
  pos <- d$diff_pp_primary > 0
  # direction is also encoded by side of zero and by marker shape
  points(d$diff_pp_primary[pos] * 100, ypos[pos], pch = 24, bg = CROPLAND,
         col = CROPLAND, cex = 1.2)
  points(d$diff_pp_primary[!pos] * 100, ypos[!pos], pch = 25, bg = FOREST,
         col = FOREST, cex = 1.2)
  axis(1, at = xt2, labels = sgn(xt2), tick = FALSE, line = -0.5, cex.axis = 0.85)
  mtext("Difference, cropland minus forest\n(percentage points)", side = 1,
        line = 2.9, cex = 0.82)
  mtext("B", side = 3, line = 0.7, at = xlim[1], adj = 0, font = 2, cex = 1.05)
  mtext("Within-study difference", side = 3, line = 0.75, at = xlim[1] + 4.0,
        adj = 0, cex = 0.88)

  segments(xlim[1], -0.45, xlim[2], -0.45, col = "#DDDDDD", lwd = 0.8)
  segments(lo * 100, ypool, hi * 100, ypool, col = INK, lwd = 2.6)
  segments(c(lo, hi) * 100, ypool - 0.28, c(lo, hi) * 100, ypool + 0.28,
           col = INK, lwd = 2.6)
  points(hl * 100, ypool, pch = 23, bg = INK, col = INK, cex = 1.8)
  text(hi * 100 + 1.0, ypool,
       sprintf("%s pp\n%g%% CI [%s, %s]", pp(hl), 100 * ci_lv, pp(lo), pp(hi)),
       adj = c(0, 0.5), cex = 0.74, col = INK)

  # ---------- title block ------------------------------------------------------
  mtext("Cropland soils have a higher plant-pathogen share than forest soils within the same studies",
        side = 3, outer = TRUE, line = 1.7, adj = 0.012, font = 2, cex = 1.02)
  mtext(sprintf("%d of %d paired GlobalFungi 6 studies (%s samples) with a higher cropland median; pooled %s pp (%g%% CI %s to %s)",
                n_pos, n_st, formatC(n_samples, format = "d", big.mark = ","), pp(hl), 100 * ci_lv, pp(lo), pp(hi)),
        side = 3, outer = TRUE, line = 0.35, adj = 0.012, cex = 0.8, col = "#333333")
}

png(file.path(OUT_DIR, "figure.png"), width = W_IN, height = H_IN, units = "in",
    res = 300, type = "cairo", family = FONT)
draw(); invisible(dev.off())

svg(file.path(OUT_DIR, "figure.svg"), width = W_IN, height = H_IN, family = FONT)
draw(); invisible(dev.off())

cat(sprintf(paste0("primary %s: HL %s pp, %g%% CI [%s, %s], n = %d studies, ",
                   "%d samples; cropland higher in %d, forest higher in %d\n"),
            prim$name, pp(hl, 2), 100 * ci_lv, pp(lo, 2), pp(hi, 2), n_st,
            n_samples, n_pos, n_neg))
