#!/usr/bin/env python3
"""Generate verified runtime citations from installed package metadata.

Python entries come from importlib.metadata. R entries come from utils::citation()
and utils::packageVersion(). No bibliographic fields are invented.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

PYTHON_PACKAGES = [
    "pandas",
    "polars",
    "pyarrow",
    "numpy",
    "scipy",
    "statsmodels",
    "scikit-learn",
    "jsonschema",
    "duckdb",
]

R_PACKAGES = [
    "arrow",
    "dplyr",
    "tidyr",
    "vegan",
    "lme4",
    "mgcv",
    "sf",
    "terra",
    "jsonlite",
]


def python_entry(dist_name: str) -> dict:
    dist = metadata.distribution(dist_name)
    meta = dist.metadata
    homepage = meta.get("Home-page") or ""
    project_urls = {}
    for item in meta.get_all("Project-URL") or []:
        if "," in item:
            label, url = item.split(",", 1)
            project_urls[label.strip()] = url.strip()
    return {
        "language": "python",
        "name": dist_name,
        "version": dist.version,
        "citation_source": "importlib.metadata",
        "summary": meta.get("Summary") or "",
        "author": meta.get("Author") or meta.get("Author-email") or "",
        "license": meta.get("License") or "",
        "homepage": homepage,
        "project_urls": project_urls,
    }


def r_citations() -> list[dict]:
    r_script = r"""
packages <- commandArgs(trailingOnly = TRUE)
out <- lapply(packages, function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(paste("R package not installed:", pkg))
  }
  cit <- utils::citation(pkg)
  bib <- tryCatch(
    paste(utils::toBibtex(cit), collapse = "\n"),
    error = function(e) ""
  )
  list(
    language = "r",
    name = pkg,
    version = as.character(utils::packageVersion(pkg)),
    citation_source = "utils::citation",
    citation_text = paste(format(cit, style = "text"), collapse = "\n\n"),
    citation_bibtex = bib
  )
})
cat(jsonlite::toJSON(out, auto_unbox = TRUE, pretty = FALSE))
"""
    proc = subprocess.run(
        ["Rscript", "--vanilla", "-e", r_script, *R_PACKAGES],
        check=False,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            "Failed to collect R citations:\n"
            + (proc.stderr or proc.stdout or "unknown R error")
        )
    payload = json.loads(proc.stdout)
    if isinstance(payload, dict):
        payload = [payload]
    return payload


def r_version() -> str:
    proc = subprocess.run(
        ["Rscript", "--vanilla", "-e", "cat(as.character(getRversion()))"],
        check=True,
        capture_output=True,
        text=True,
    )
    return proc.stdout.strip()


def build_citations() -> dict:
    python_packages = [python_entry(name) for name in PYTHON_PACKAGES]
    r_packages = r_citations()
    return {
        "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "runtime": "hyphae-runtime:v1",
        "python_version": sys.version.split()[0],
        "r_version": r_version(),
        "python_packages": python_packages,
        "r_packages": r_packages,
        "notes": (
            "Python citations are package metadata from the installed distribution. "
            "R citations are the exact utils::citation() text and BibTeX for the installed version."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        default="/opt/hyphae/citations.json",
        help="Output JSON path (default: /opt/hyphae/citations.json)",
    )
    args = parser.parse_args()
    citations = build_citations()
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(citations, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(f"Wrote {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
