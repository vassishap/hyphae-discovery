#!/usr/bin/env Rscript
# Main figure for Node hyphae-2026-0002 (Hyphae Discovery Journal).
#
# Run from the repository root inside ghcr.io/vassishap/hyphae-discovery/hyphae-runtime:v1:
#   Rscript journal/hyphae-2026-0002/make_figure.R
#
# Reads only this Node's output tables. Writes figure.png (300 dpi), figure.svg
# and caption.md. Uses base R graphics, arrow and jsonlite.

suppressPackageStartupMessages({
  library(arrow)
  library(jsonlite)
})
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

NODE <- "hyphae-2026-0002"
SRC_CONTRASTS <- file.path("nodes", NODE, "data", "output", "study_paired_contrasts.parquet")
SRC_STATS <- file.path("nodes", NODE, "data", "output", "stats.json")
if (!file.exists(SRC_CONTRASTS) || !file.exists(SRC_STATS)) {
  stop("Run this script from the repository root.")
}
OUT_DIR <- file.path("journal", NODE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---- data ---------------------------------------------------------------------
st <- jsonlite::read_json(SRC_STATS, simplifyVector = FALSE)
set.seed(st$random_seed)  # fixed seed; the figure uses no random placement
prim <- Filter(function(x) identical(x$name, st$primary_test), st$tests)[[1]]

all_d <- as.data.frame(arrow::read_parquet(SRC_CONTRASTS))
need <- c("paper_ID", "n_samples", "qualifies_primary_min5", "median_diff_ecm_primary_share")
stopifnot(all(need %in% names(all_d)))
d <- all_d[as.logical(all_d$qualifies_primary_min5), need]
d <- d[order(d$median_diff_ecm_primary_share, d$paper_ID), ]
rownames(d) <- NULL

stopifnot(identical(prim$effect_size_metric, "hodges_lehmann_pseudomedian_diff_proportion"),
          prim$n == nrow(d), !anyNA(d))

hl <- 100 * prim$effect_size
lo <- 100 * prim$ci_low
hi <- 100 * prim$ci_high
ci_lv <- 100 * prim$ci_level
n_st <- prim$n
n_samples <- sum(d$n_samples)
n_excluded <- nrow(all_d) - nrow(d)
x <- 100 * d$median_diff_ecm_primary_share
n_pos <- sum(x > 0)
n_neg <- sum(x < 0)
n_zero <- sum(x == 0)
spans_zero <- lo <= 0 && hi >= 0
if (!spans_zero) stop("The primary confidence interval no longer spans zero; review the figure message.")

fmt <- function(v, digits = 3) {
  vapply(v, function(z) {
    s <- formatC(abs(z), format = "f", digits = digits)
    if (as.numeric(s) == 0) return(s)
    paste0(if (z < 0) "−" else "+", s)
  }, character(1), USE.NAMES = FALSE)
}
ticklab <- function(v) ifelse(v < 0, paste0("−", abs(v)),
                              ifelse(v > 0, paste0("+", v), "0"))
count <- function(v) formatC(v, format = "d", big.mark = ",")

# ---- style: Okabe-Ito, with redundant shapes and positions --------------------
BLUE <- "#0072B2"
VERM <- "#D55E00"
INK <- "#1A1A1A"
MID <- "#4D4D4D"
LINE <- "#D9D9D9"
FONT <- "NimbusSan"

W <- 12
H <- 6.75
# Text size is expressed in points for easier layout control.
PT <- 12

study_fmt <- function(v) {
  if (v == 0) return("0")
  digits <- if (abs(v) >= 0.1) 1 else if (abs(v) >= 0.01) 2 else if (abs(v) >= 0.001) 3 else 4
  sign <- if (v < 0) "−" else "+"
  paste0(sign, formatC(abs(v), digits = digits, format = "f"))
}

draw <- function() {
  par(family = FONT, bg = "white", fg = INK, mar = c(0, 0, 0, 0),
      oma = c(0, 0, 0, 0), xpd = NA, ps = PT)
  plot.new()
  plot.window(xlim = c(0, W), ylim = c(0, H), xaxs = "i", yaxs = "i")

  Txt <- function(xx, yy, label, size = 14, adj = c(0, 0.5), font = 1, col = INK) {
    text(xx, yy, label, adj = adj, cex = size / PT, font = font, col = col)
  }
  Mark <- function(xx, yy, pch, col, size = 1.8, bg = col, lwd = 1.5) {
    points(xx, yy, pch = pch, col = col, bg = bg, cex = size, lwd = lwd)
  }

  Txt(0.35, 6.38, "Inconclusive: ITS1 and ITS2 in forest soil", size = 28, font = 2)
  Txt(0.35, 5.88,
      "Ectomycorrhizal share of genus-assigned reads: ITS2 minus ITS1, within the same full-ITS amplicon",
      size = 15.5, col = MID)

  # ---------- A: pooled primary estimate ---------------------------------------
  rect(0.2, 4.17, 11.8, 5.58, col = "#F5F5F3", border = NA)
  Txt(0.35, 5.32, "A", size = 18, font = 2)
  Txt(0.68, 5.32, "Pooled primary estimate", size = 17, font = 2)
  Txt(0.35, 4.86, paste0(fmt(hl), " pp"), size = 27, font = 2)
  Txt(0.35, 4.39, sprintf("%g%% CI: %s to %s pp", ci_lv, fmt(lo), fmt(hi)),
      size = 15, font = 2)

  ax0 <- 4.05
  ax1 <- 8.65
  alim <- c(min(-0.5, floor(lo * 2) / 2), max(2, ceiling(hi * 2) / 2))
  AX <- function(v) ax0 + (v - alim[1]) / diff(alim) * (ax1 - ax0)
  ay <- 5.00
  abas <- 4.64
  at <- seq(ceiling(alim[1] * 2) / 2, alim[2], by = 0.5)
  segments(AX(0), abas, AX(0), 5.20, col = INK, lwd = 1.4, lty = 2)
  segments(AX(lo), ay, AX(hi), ay, col = INK, lwd = 3)
  segments(c(AX(lo), AX(hi)), ay - 0.10, c(AX(lo), AX(hi)), ay + 0.10,
           col = INK, lwd = 2.4)
  Mark(AX(hl), ay, 23, INK, size = 1.9)
  segments(ax0, abas, ax1, abas, col = MID, lwd = 1)
  Txt(AX(at), abas - 0.20, ticklab(at), size = 12.5, adj = c(0.5, 0.5))
  Txt((ax0 + ax1) / 2, 5.40, "ITS2 minus ITS1 (pp), zoomed scale",
      size = 12.5, adj = c(0.5, 0.5), col = MID)

  Txt(9.00, 5.25, sprintf("n = %d studies", n_st), size = 15, font = 2)
  Txt(9.00, 4.96, sprintf("%s soil samples", count(n_samples)), size = 14)
  Txt(9.00, 4.63, sprintf("The %g%% CI includes zero.", ci_lv), size = 14, font = 2)
  Txt(9.00, 4.35, "No equivalence test run.", size = 13.5, col = MID)

  # ---------- B: individual studies --------------------------------------------
  Txt(0.35, 3.88, "B", size = 18, font = 2)
  Txt(0.68, 3.88, sprintf("Individual studies (n = %d)", n_st), size = 17, font = 2)

  ly <- 3.88
  Mark(4.75, ly, 25, BLUE, size = 1.35)
  Txt(4.91, ly, sprintf("Higher in ITS1: %d", n_neg), size = 13.5)
  Mark(7.25, ly, 22, MID, size = 1.15, bg = "white", lwd = 1.8)
  Txt(7.41, ly, sprintf("Zero: %d", n_zero), size = 13.5)
  Mark(8.75, ly, 24, VERM, size = 1.35)
  Txt(8.91, ly, sprintf("Higher in ITS2: %d", n_pos), size = 13.5)

  idx <- rev(seq_len(nrow(d)))  # largest difference first
  ncol2 <- 2
  per <- ceiling(nrow(d) / ncol2)
  top <- 3.52
  bottom <- 1.01
  dy <- (top - bottom) / max(1, per - 1)
  step <- 10
  blim <- c(min(-2, min(x) - 0.5), max(step, max(x) + 1))
  bt <- seq(0, ceiling(max(x) / step) * step, by = step)

  for (cc in seq_len(ncol2)) {
    left <- if (cc == 1) 0.35 else 6.15
    right <- if (cc == 1) 5.75 else 11.65
    p0 <- left + 2.30
    p1 <- right - 0.72
    BX <- local({
      a <- p0; b <- p1
      function(v) a + (v - blim[1]) / diff(blim) * (b - a)
    })
    bbas <- bottom - 0.17
    segments(BX(bt), bbas, BX(bt), top + 0.13, col = "#E6E6E6", lwd = 1)
    segments(BX(0), bbas, BX(0), top + 0.13, col = MID, lwd = 1.3, lty = 2)
    segments(p0, bbas, p1, bbas, col = MID, lwd = 1)
    Txt(BX(bt), bbas - 0.17, ticklab(bt), size = 12.5, adj = c(0.5, 0.5))
    Txt((p0 + p1) / 2, bbas - 0.41, "ITS2 minus ITS1 (pp), full linear scale", size = 13,
        adj = c(0.5, 0.5))

    rows <- ((cc - 1) * per + 1):min(cc * per, nrow(d))
    for (j in seq_along(rows)) {
      i <- idx[rows[j]]
      yy <- top - (j - 1) * dy
      Txt(p0 - 0.16, yy, d$paper_ID[i], size = 13, adj = c(1, 0.5))
      segments(BX(0), yy, BX(x[i]), yy, col = "#B0B0B0", lwd = 1.8)
      if (x[i] > 0) {
        Mark(BX(x[i]), yy, 24, VERM, size = 1.35)
      } else if (x[i] < 0) {
        Mark(BX(x[i]), yy, 25, BLUE, size = 1.35)
      } else {
        Mark(BX(x[i]), yy, 22, MID, size = 1.1, bg = "white", lwd = 1.6)
      }
      Txt(right, yy, study_fmt(x[i]), size = 12.5, adj = c(1, 0.5), col = MID)
    }
  }

  Txt(0.35, 0.12,
      sprintf("Panel B: median within-sample difference per study. %d other studies not included in the primary analysis are omitted. pp = percentage points.",
              n_excluded),
      size = 12, col = MID)
}

png(file.path(OUT_DIR, "figure.png"), width = W, height = H, units = "in",
    res = 300, type = "cairo", family = FONT, pointsize = PT)
draw()
invisible(dev.off())

svg(file.path(OUT_DIR, "figure.svg"), width = W, height = H, family = FONT,
    pointsize = PT)
draw()
invisible(dev.off())

caption <- sprintf(paste0(
  "Inconclusive: across %d GlobalFungi 6 forest-soil studies (%s samples), ",
  "the pooled difference in ectomycorrhizal share of genus-assigned reads between ",
  "the ITS2 and ITS1 subregions of the same full-ITS amplicon was %s percentage points ",
  "(Hodges\u2013Lehmann estimate; %g%% bootstrap CI %s to %s), and no equivalence test was run."
), n_st, count(n_samples), fmt(hl), ci_lv, fmt(lo), fmt(hi))

alt <- sprintf(paste0(
  "Two-panel chart: panel A shows the pooled ITS2-minus-ITS1 difference as a black diamond at %s percentage points ",
  "with a %g%% confidence interval from %s to %s that includes zero, and panel B shows the median difference for each of %d studies in two columns ",
  "on the same full linear scale, with %d higher in ITS1 (blue downward triangles), %d at zero (open squares) and %d higher in ITS2 ",
  "(orange upward triangles), including a largest difference of %s percentage points in %s."
), fmt(hl), ci_lv, fmt(lo), fmt(hi), n_st, n_neg, n_zero, n_pos,
fmt(max(x), 1), d$paper_ID[which.max(x)])

writeLines(c(paste0("**Caption.** ", caption), "", paste0("**Alt text.** ", alt)),
           file.path(OUT_DIR, "caption.md"), useBytes = TRUE)

cat(sprintf("HL %s pp; %g%% CI [%s, %s]; n = %d studies, %d samples; excluded %d studies; pos %d, neg %d, zero %d\n",
            fmt(hl, 4), ci_lv, fmt(lo, 4), fmt(hi, 4), n_st, n_samples,
            n_excluded, n_pos, n_neg, n_zero))
