FROM --platform=linux/amd64 rust:slim-bookworm AS rust-build

WORKDIR /build
COPY classifier/Cargo.toml classifier/Cargo.lock ./
COPY classifier/src ./src
RUN cargo build --release

FROM --platform=linux/amd64 condaforge/miniforge3:latest

WORKDIR /app

# Install only the runtime bioinformatics binaries needed by prrsifier (no Python runtime required)
RUN mamba create -y -n prrsifier_env -c conda-forge -c bioconda \
        blast=2.16.0 \
        mafft=7.526 \
        fasttree=2.2.0 && \
    mamba clean -afy

ENV PATH=/opt/conda/envs/prrsifier_env/bin:$PATH

# Compiled Rust binary
COPY --from=rust-build /build/target/release/prrsifier /usr/local/bin/prrsifier

# Curated reference panels (BLAST DBs indexed at build time)
COPY data/prrsv1/reference_clean.fasta  /opt/prrsifier/data/prrsv1/
COPY data/prrsv1/reference_metadata.tsv /opt/prrsifier/data/prrsv1/
COPY data/prrsv2/reference_clean.fasta  /opt/prrsifier/data/prrsv2/
COPY data/prrsv2/reference_metadata.tsv /opt/prrsifier/data/prrsv2/

RUN makeblastdb -in /opt/prrsifier/data/prrsv1/reference_clean.fasta \
                -dbtype nucl \
                -out /opt/prrsifier/data/prrsv1/reference_db && \
    makeblastdb -in /opt/prrsifier/data/prrsv2/reference_clean.fasta \
                -dbtype nucl \
                -out /opt/prrsifier/data/prrsv2/reference_db && \
    prrsifier --version

ENV PRRSIFIER_DATA=/opt/prrsifier/data

ENTRYPOINT ["prrsifier"]
CMD ["--help"]
