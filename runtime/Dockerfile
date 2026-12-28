# hyphae-runtime:v1 — pinned Python 3.12 + R 4.4.2 ecology/stats stack
# Base image digest is the multi-arch index for rocker/r-ver:4.4.2
# (Ubuntu 24.04 / noble; ships R 4.4.2).
FROM rocker/r-ver:4.4.2@sha256:df26749182af64d5263bf64149d51a427b476ed28c4e046997143be3f97fdd7c

LABEL org.opencontainers.image.title="hyphae-runtime" \
      org.opencontainers.image.version="v1" \
      org.opencontainers.image.source="https://github.com/vassishap/hyphae-discovery" \
      org.opencontainers.image.description="Pinned Python 3.12 + R 4.4 ecology and stats runtime for Hyphae Discovery Nodes"

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    PATH="/opt/hyphae/venv/bin:${PATH}" \
    HYPHAE_CITATIONS="/opt/hyphae/citations.json"

RUN apt-get update && apt-get install -y --no-install-recommends \
        python3.12 \
        python3.12-dev \
        python3.12-venv \
        python3-pip \
        build-essential \
        cmake \
        pkg-config \
        libgdal-dev \
        libgeos-dev \
        libproj-dev \
        libudunits2-dev \
        libssl-dev \
        libcurl4-openssl-dev \
        libxml2-dev \
        libsqlite3-dev \
        libfontconfig1-dev \
        libfreetype6-dev \
        libpng-dev \
        libtiff-dev \
        libjpeg-dev \
        libharfbuzz-dev \
        libfribidi-dev \
        libabsl-dev \
        zlib1g-dev \
    && rm -rf /var/lib/apt/lists/* \
    && python3.12 --version \
    && Rscript --vanilla -e "stopifnot(getRversion() >= '4.4.0', getRversion() < '4.5.0')"

COPY requirements.txt /tmp/hyphae/requirements.txt
RUN python3.12 -m venv /opt/hyphae/venv \
    && /opt/hyphae/venv/bin/pip install --no-cache-dir --upgrade pip \
    && /opt/hyphae/venv/bin/pip install --no-cache-dir -r /tmp/hyphae/requirements.txt

COPY install_packages.R generate_citations.py /opt/hyphae/
RUN Rscript --vanilla /opt/hyphae/install_packages.R \
    && python /opt/hyphae/generate_citations.py --output /opt/hyphae/citations.json \
    && test -s /opt/hyphae/citations.json

WORKDIR /workspace
CMD ["python", "-c", "import json, pathlib; print(pathlib.Path('/opt/hyphae/citations.json').read_text())"]
