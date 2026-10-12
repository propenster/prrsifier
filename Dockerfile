FROM --platform=linux/amd64 rust:slim-bookworm AS rust-build

WORKDIR /build
COPY classifier/Cargo.toml classifier/Cargo.lock ./
COPY classifier/src ./src
RUN cargo build --release

FROM --platform=linux/amd64 continuumio/miniconda3:latest

RUN apt-get update && apt-get install -y \
    build-essential git curl \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

COPY environment.yml .
RUN conda env create -f environment.yml -n prrsifier_env

ENV PATH=/opt/conda/envs/prrsifier_env/bin:$PATH

# Rust binary
COPY --from=rust-build /build/target/release/prrsifier /usr/local/bin/prrsifier

# Reference FASTAs + metadata (BLAST DBs are regenerated below)
COPY data/prrsv1/reference_clean.fasta  /opt/prrsifier/data/prrsv1/
COPY data/prrsv1/reference_metadata.tsv /opt/prrsifier/data/prrsv1/
COPY data/prrsv2/reference_clean.fasta  /opt/prrsifier/data/prrsv2/
COPY data/prrsv2/reference_metadata.tsv /opt/prrsifier/data/prrsv2/

RUN makeblastdb -in /opt/prrsifier/data/prrsv1/reference_clean.fasta \
                -dbtype nucl \
                -out /opt/prrsifier/data/prrsv1/reference_db && \
    makeblastdb -in /opt/prrsifier/data/prrsv2/reference_clean.fasta \
                -dbtype nucl \
                -out /opt/prrsifier/data/prrsv2/reference_db

ENV PRRSIFIER_DATA=/opt/prrsifier/data

ENTRYPOINT ["prrsifier"]
CMD ["--help"]