# Multi-stage build producing a minimal Linux container with `annotsv-rs`
# and an `AnnotSV` symlink for use in Nextflow, Snakemake, Docker, or Singularity.
# Supports multi-arch builds (x86_64 + AWS Graviton / Apple Silicon):
#   docker buildx build --platform linux/amd64,linux/arm64 -t annotsv-rs:3.5.10 .
FROM rust:1.85-slim-bookworm AS builder

WORKDIR /src
COPY Cargo.toml Cargo.lock ./
COPY src ./src
RUN cargo build --release --locked

FROM debian:bookworm-slim

LABEL org.opencontainers.image.title="annotsv-rs" \
      org.opencontainers.image.description="Multi-threaded native Rust engine for AnnotSV 3.5.10 structural variant annotation" \
      org.opencontainers.image.source="https://github.com/nathanguokl/annotsv-rs" \
      org.opencontainers.image.licenses="GPL-3.0-or-later"

# procps provides `ps` for Nextflow process tracing
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/* \
    && useradd --create-home --shell /bin/bash --uid 10001 annotsv

COPY --from=builder /src/target/release/annotsv-rs /usr/local/bin/annotsv-rs
RUN ln -s /usr/local/bin/annotsv-rs /usr/local/bin/AnnotSV

ENV ANNOTSV=/opt/annotsv
USER annotsv
# Use CMD (not ENTRYPOINT) so Nextflow/Snakemake can run `/bin/bash .command.run`
# and users can invoke either `AnnotSV ...` or `annotsv-rs ...` directly.
CMD ["annotsv-rs", "--help"]
