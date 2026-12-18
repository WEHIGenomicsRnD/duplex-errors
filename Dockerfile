# The duplex-errors scanner, with Python, numpy, scipy and pandas for bin/duplex_errors_summary.py and
# bin/duplex_recurrence.py of the duplex-seq pipeline (its DUPLEX_ERRORS and DUPLEX_RECURRENCE modules use this
# image; Nextflow puts bin/ on the PATH). Published to
# ghcr.io/wehigenomicsrnd/duplex-errors by .github/workflows/build-docker.yml when a release is published.
#   docker build -t duplex-errors .
FROM rust:1.93-bookworm AS build

# rust-htslib builds htslib and its bindings (bindgen needs libclang)
RUN apt-get update \
    && apt-get install -y --no-install-recommends clang libclang-dev cmake zlib1g-dev libbz2-dev liblzma-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY Cargo.toml Cargo.lock ./
COPY src ./src
RUN cargo build --release --locked

FROM python:3.12-slim-bookworm

LABEL org.opencontainers.image.source="https://github.com/WEHIGenomicsRnD/duplex-errors"

# procps: Nextflow reads the task's resource usage with ps
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps zlib1g libbz2-1.0 liblzma5 \
    && rm -rf /var/lib/apt/lists/* \
    && pip install --no-cache-dir numpy==2.3.5 scipy==1.16.3 pandas==2.3.3

COPY --from=build /src/target/release/duplex-errors /usr/local/bin/duplex-errors

# fail the build if the scanner or the Python modules can't be loaded
RUN duplex-errors --version && python -c "import numpy, scipy, pandas"
