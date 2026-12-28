# Pinned R 4.4 packages for hyphae-runtime:v1.
# Versions are taken from the Posit Package Manager CRAN snapshot 2026-12-27
# and were current CRAN releases compatible with R (>= 4.2 / 4.4) on that date.

cran_snapshot <- "https://packagemanager.posit.co/cran/2026-12-27"
options(repos = c(CRAN = cran_snapshot))

pinned <- c(
  arrow = "26.0.1.1",
  dplyr = "1.2.1",
  tidyr = "1.3.2",
  vegan = "2.7-8",
  lme4 = "2.1-0",
  mgcv = "1.9-5",
  sf = "1.1-4",
  terra = "1.9-67",
  jsonlite = "2.1.0"
)

install.packages("remotes")
if (!requireNamespace("remotes", quietly = TRUE)) {
  stop("Failed to install remotes")
}

for (pkg in names(pinned)) {
  remotes::install_version(
    pkg,
    version = pinned[[pkg]],
    repos = cran_snapshot,
    upgrade = "never",
    quiet = FALSE
  )
}

missing <- names(pinned)[!vapply(names(pinned), requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  stop(paste("Failed to install:", paste(missing, collapse = ", ")))
}

# R prints hyphenated CRAN versions with dots, e.g. 2.7-8 -> 2.7.8
normalize_version <- function(x) gsub("-", ".", as.character(x), fixed = TRUE)
installed <- vapply(names(pinned), function(pkg) as.character(utils::packageVersion(pkg)), character(1))
mismatch <- names(pinned)[normalize_version(installed) != normalize_version(unname(pinned))]
if (length(mismatch) > 0) {
  detail <- paste(
    sprintf("%s expected %s got %s", mismatch, pinned[mismatch], installed[mismatch]),
    collapse = "; "
  )
  stop(paste("Pinned R package version mismatch:", detail))
}

message("Installed pinned R packages:")
print(installed)
