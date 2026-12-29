#!/usr/bin/env Rscript
# Main figure for Node hyphae-2026-0003 (Hyphae Discovery Journal).
# Run from the repository root inside hyphae-runtime:v1:
#   Rscript journal/hyphae-2026-0003/make_figure.R
# Base R graphics + jsonlite. All numbers are read from the Node's outputs.

suppressPackageStartupMessages({ library(jsonlite) })

NODE <- "hyphae-2026-0003"
SRC_STUDIES <- file.path("nodes", NODE, "data", "output", "primary_study_correlations.csv")
SRC_STATS   <- file.path("nodes", NODE, "data", "output", "stats.json")
if (!all(file.exists(c(SRC_STUDIES, SRC_STATS)))) stop("Run from the repository root.")
OUT <- file.path("journal", NODE)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

st <- jsonlite::read_json(SRC_STATS, simplifyVector = FALSE)
set.seed(st$random_seed)
stopifnot(identical(st$primary_test, "primary_wilcoxon_coord_agg_fisher_z"))
prim <- Filter(function(x) identical(x$name, st$primary_test), st$tests)[[1]]
stopifnot(identical(prim$effect_size_metric, "hodges_lehmann_fisher_z"))

d <- read.csv(SRC_STUDIES, stringsAsFactors = FALSE, check.names = FALSE)
need <- c("paper_ID", "n_units_in_corr", "spearman_rho", "fisher_z", "n_samples")
stopifnot(all(need %in% names(d)), !anyDuplicated(d$paper_ID))
d <- d[, need]
stopifnot(!anyNA(d), prim$n == nrow(d), all(d$n_units_in_corr > 0))
stopifnot(max(abs(atanh(d$spearman_rho) - d$fisher_z)) < 1e-8)
d <- d[order(-d$fisher_z, d$paper_ID), ]
rownames(d) <- NULL

x <- d$fisher_z
hl <- prim$effect_size; lo <- prim$ci_low; hi <- prim$ci_high
ci_lv <- 100 * prim$ci_level
n_st <- nrow(d); n_samples <- sum(d$n_samples)
n_pos <- sum(x > 0); n_neg <- sum(x < 0); n_zero <- sum(x == 0)
if (!(lo <= 0 && hi >= 0)) stop("Primary CI no longer spans zero; review the 'inconclusive' framing.")

sgn <- function(v, dg = 3) vapply(v, function(z) {
  s <- formatC(abs(z), format = "f", digits = dg)
  if (as.numeric(s) == 0) return(s)
  paste0(if (z < 0) "\u2212" else "+", s) }, character(1), USE.NAMES = FALSE)
tick <- function(v) ifelse(v < 0, paste0("\u2212", abs(v)), ifelse(v > 0, paste0("+", v), "0"))
cnt <- function(v) formatC(as.integer(v), format = "d", big.mark = ",")

BLUE <- "#0072B2"; ORANGE <- "#D55E00"; INK <- "#1A1A1A"; MID <- "#555555"
BAND <- "#F3F3F1"; FONT <- "NimbusSans"
W <- 12; H <- 6.75; PT <- 12

draw <- function() {
  par(family = FONT, bg = "white", fg = INK, mar = c(0, 0, 0, 0), xpd = NA, ps = PT)
  plot.new(); plot.window(xlim = c(0, W), ylim = c(0, H), xaxs = "i", yaxs = "i")
  Txt <- function(xx, yy, lab, size = 14, adj = c(0, 0.5), font = 1, col = INK)
    text(xx, yy, lab, adj = adj, cex = size / PT, font = font, col = col)
  Mk <- function(xx, yy, pch, col, size = 1.5, bg = col, lwd = 1.2)
    points(xx, yy, pch = pch, col = col, bg = bg, cex = size, lwd = lwd)

  Txt(0.30, 6.46, "Inconclusive: soil pH and the ECM-to-saprotroph balance within forest-soil studies",
      size = 19, font = 2)
  Txt(0.30, 6.10, sprintf("Pooled Fisher z %s (%g%% CI %s to %s) includes zero; %d GlobalFungi 6 studies, %s samples",
      sgn(hl), ci_lv, sgn(lo), sgn(hi), n_st, cnt(n_samples)), size = 15, col = MID)

  axis_y <- 1.06
  sep_y <- 1.72
  plot_top <- 5.26
  yp <- (axis_y + sep_y) / 2
  half <- ceiling(n_st / 2)
  groups <- list(seq_len(half), seq(half + 1, n_st))
  p0 <- c(0.88, 6.65)
  p1 <- c(5.95, 11.66)

  lo_ax <- min(-1.2, min(x, lo) - 0.1)
  hi_ax <- max(1.1, max(x, hi) + 0.1)
  ticks <- seq(ceiling(lo_ax / 0.5) * 0.5, floor(hi_ax / 0.5) * 0.5, by = 0.5)
  dy <- (plot_top - sep_y - 0.16) / half

  # Marker size groups by the number of coordinates used in each correlation.
  size_group <- ifelse(d$n_units_in_corr < 20, 1L,
                ifelse(d$n_units_in_corr < 100, 2L, 3L))
  sizes <- c(0.68, 0.90, 1.12)
  size_lab <- c("Fewer than 20", "20 to 99", "100 or more")

  for (j in 1:2) {
    idx <- groups[[j]]
    X <- local({ jj <- j; function(v) p0[jj] + (v - lo_ax) / (hi_ax - lo_ax) * (p1[jj] - p0[jj]) })
    yy <- plot_top - 0.08 - (seq_along(idx) - 0.5) * dy

    for (k in seq_along(idx)) if (ceiling(k / 5) %% 2 == 0)
      rect(p0[j] - 0.60, yy[k] - dy / 2, p1[j] + 0.04, yy[k] + dy / 2, col = BAND, border = NA)

    Txt(p0[j], 5.80, c("a", "b")[j], size = 19, font = 2)
    Txt(p0[j] + 0.30, 5.80, sprintf("Studies ranked %d\u2013%d by correlation", min(idx), max(idx)),
        size = 16, font = 2)

    segments(X(ticks[ticks != 0]), sep_y, X(ticks[ticks != 0]), plot_top, col = "#E0E0E0", lwd = 0.8)
    segments(X(0), sep_y, X(0), plot_top, col = MID, lwd = 1.2, lty = 2)
    segments(X(0), yy, X(x[idx]), yy, col = "#A0A0A0", lwd = 1.2)

    xx <- x[idx]
    sz <- sizes[size_group[idx]]
    if (any(xx < 0)) Mk(X(xx[xx < 0]), yy[xx < 0], 25, BLUE, sz[xx < 0], lwd = 0.8)
    if (any(xx > 0)) Mk(X(xx[xx > 0]), yy[xx > 0], 24, ORANGE, sz[xx > 0], lwd = 0.8)
    if (any(xx == 0)) Mk(X(xx[xx == 0]), yy[xx == 0], 22, MID, sz[xx == 0], bg = "white")

    labs <- idx[idx == min(idx) | idx %% 10 == 0 | idx == max(idx)]
    Txt(p0[j] - 0.14, yy[match(labs, idx)], as.character(labs), size = 11.5,
        adj = c(1, 0.5), col = MID)

    segments(p0[j], axis_y, p1[j], axis_y, col = INK, lwd = 1.1)
    segments(X(ticks), axis_y, X(ticks), axis_y - 0.06, col = INK, lwd = 1.1)
    Txt(X(ticks), axis_y - 0.12, tick(ticks), size = 12.5, adj = c(0.5, 1))
    Txt((p0[j] + p1[j]) / 2, 0.52, "Correlation with soil pH (Fisher z)",
        size = 13.5, adj = c(0.5, 0.5))
  }

  # Direction key above panel a; coordinate-count key above panel b.
  Mk(p0[1] + 0.08, 5.47, 24, ORANGE, 1.3)
  Txt(p0[1] + 0.23, 5.47, sprintf("Positive (%d studies)", n_pos), size = 12.5)
  Mk(p0[1] + 2.65, 5.47, 25, BLUE, 1.3)
  Txt(p0[1] + 2.80, 5.47, sprintf("Negative (%d studies)", n_neg), size = 12.5)

  Txt(p0[2], 5.47, "Coordinates:", size = 12, col = MID)
  lx <- c(p0[2] + 1.20, p0[2] + 2.75, p0[2] + 3.75)
  for (k in 1:3) {
    Mk(lx[k], 5.47, 21, MID, sizes[k])
    Txt(lx[k] + 0.15, 5.47, size_lab[k], size = 12)
  }

  # Pooled estimate: separate row above the axes.
  segments(0.28, sep_y, 11.70, sep_y, col = "#8A8A8A", lwd = 0.8)
  AX <- function(v) p0[1] + (v - lo_ax) / (hi_ax - lo_ax) * (p1[1] - p0[1])
  segments(AX(0), axis_y, AX(0), sep_y, col = MID, lwd = 1.2, lty = 2)
  Txt(0.30, yp, sprintf("Pooled (n = %d studies)", n_st), size = 13, font = 2)
  segments(AX(lo), yp, AX(hi), yp, col = INK, lwd = 3)
  segments(c(AX(lo), AX(hi)), yp - 0.09, c(AX(lo), AX(hi)), yp + 0.09, col = INK, lwd = 2)
  Mk(AX(hl), yp, 23, INK, 1.8)

  Txt(AX(hi) + 0.25, yp + 0.11, sprintf("%s [%s, %s]", sgn(hl), sgn(lo), sgn(hi)),
      size = 12.5, font = 2)
  Txt(AX(hi) + 0.25, yp - 0.13, sprintf("%g%% bootstrap CI in brackets", ci_lv),
      size = 11.5, col = MID)

  Txt(p0[2], yp + 0.11, "Positive: higher pH with a higher ECM:saprotroph ratio", size = 12, col = MID)
  Txt(p0[2], yp - 0.13, "Negative: higher pH with a lower ECM:saprotroph ratio", size = 12, col = MID)

  Txt(0.30, 0.21, "Each row is one study, ranked from highest to lowest correlation. ECM = ectomycorrhizal fungi. Fisher z transforms Spearman's rho. No equivalence test run.",
      size = 11.5, col = MID)
}

for (k in c("png", "svg")) {
  fp <- file.path(OUT, paste0("figure.", k))
  if (k == "png") png(fp, width = W, height = H, units = "in", res = 300, type = "cairo", family = FONT, pointsize = PT)
  if (k == "svg") svg(fp, width = W, height = H, family = FONT, pointsize = PT)
  draw(); invisible(dev.off())
}

cap <- sprintf(paste0("Inconclusive: across %d GlobalFungi 6 forest-soil studies (%s samples), the pooled within-study correlation between soil pH ",
  "and the ectomycorrhizal-to-saprotroph read log-ratio was %s on the Fisher-z scale (Hodges\u2013Lehmann estimate; %g%% bootstrap CI %s to %s), ",
  "and no equivalence test was run."),
  n_st, cnt(n_samples), sgn(hl), ci_lv, sgn(lo), sgn(hi))
alt <- sprintf(paste0("Sorted row chart of %d studies, ranked %d to %d in panel a and %d to %d in panel b: each triangle is one study's Fisher-z-transformed ",
  "Spearman correlation between soil pH and the ectomycorrhizal-to-saprotroph read log-ratio, with orange upward triangles for %d positive correlations ",
  "and blue downward triangles for %d negative correlations, and larger triangles for studies with more coordinates; the separate pooled row shows %s ",
  "with a %g%% CI from %s to %s, which includes zero, so the result is inconclusive."),
  n_st, 1L, ceiling(n_st / 2), ceiling(n_st / 2) + 1L, n_st, n_pos, n_neg, sgn(hl), ci_lv, sgn(lo), sgn(hi))
writeLines(c(paste0("**Caption.** ", cap), "", paste0("**Alt text.** ", alt)), file.path(OUT, "caption.md"), useBytes = TRUE)
cat(sprintf("HL %.8f CI [%.8f, %.8f] p=%.8f n=%d samples=%d pos=%d neg=%d zero=%d\n",
            hl, lo, hi, prim$p_value, n_st, n_samples, n_pos, n_neg, n_zero))
