# syntax=docker/dockerfile:1
#
# vprio: rare-disease variant prioritisation (Exomiser ranking, fastVEP ACMG classification, gene lists).
#
# The image holds code and tools only. Reference data is built into a mounted /data by `vprio-data`,
# and case files are mounted at run time, so nothing patient-derived is ever part of the image.
#
#   docker build -t vprio .
#   docker run --rm -v /path/to/vprio-data:/data vprio vprio-data all
#   docker run --rm -v /path/to/vprio-data:/data:ro -v "$PWD":/case vprio \
#       vprio run --vcf /case/sample.vcf.gz --hpo HP:0001250 --out /case/results

ARG FASTVEP_VERSION=v0.6.2
ARG EXOMISER_VERSION=15.1.0
# sha256 that GitHub publishes for exomiser-cli-15.1.0-distribution.zip
ARG EXOMISER_SHA256=47faa54d4791686c9dc3f896762834630e9eaf607ad3cf3399074353c3dda248

# Ubuntu 24.04 with Java 21: Exomiser 15 needs Java 21, and fastVEP's Linux build needs glibc 2.34+.
FROM eclipse-temurin:21-jre-noble AS fetch
ARG TARGETARCH
ARG FASTVEP_VERSION
ARG EXOMISER_VERSION
ARG EXOMISER_SHA256
RUN apt-get update && apt-get install -y --no-install-recommends curl ca-certificates unzip \
    && rm -rf /var/lib/apt/lists/*
# On a network that inspects TLS, pass its root CA as a build secret. Only this download stage
# trusts it, and it never reaches the final image:
#   docker build --secret id=extra_ca,src=root-ca.pem .
RUN --mount=type=secret,id=extra_ca \
    if [ -s /run/secrets/extra_ca ]; then \
      cp /run/secrets/extra_ca /usr/local/share/ca-certificates/extra-ca.crt && update-ca-certificates; \
    fi
WORKDIR /fetch

# fastVEP release binary, checked against the release's own checksum file.
RUN set -eux; \
    case "$TARGETARCH" in \
      amd64) t=x86_64-unknown-linux-gnu ;; \
      arm64) t=aarch64-unknown-linux-gnu ;; \
      *) echo "fastVEP publishes no build for $TARGETARCH" >&2; exit 1 ;; \
    esac; \
    base="https://github.com/Huang-lab/fastVEP/releases/download/${FASTVEP_VERSION}"; \
    f="fastVEP-${FASTVEP_VERSION}-$t.tar.gz"; \
    curl -fsSLO "$base/$f"; \
    curl -fsSLO "$base/$f.sha256"; \
    sha256sum -c "$f.sha256"; \
    tar -xzf "$f"; \
    install -D -m 0755 "fastVEP-${FASTVEP_VERSION}-$t/fastvep" /out/bin/fastvep

# fastVEP's source at the same tag, for the scripts that build and probe its ACMG databases.
RUN set -eux; \
    curl -fsSL "https://codeload.github.com/Huang-lab/fastVEP/tar.gz/refs/tags/${FASTVEP_VERSION}" -o src.tgz; \
    mkdir src; \
    tar -xzf src.tgz -C src --strip-components=1; \
    mkdir -p /out/fastvep/analysis/acmg_benchmark; \
    cp -r src/scripts /out/fastvep/scripts; \
    cp -r src/analysis/acmg_benchmark/scripts /out/fastvep/analysis/acmg_benchmark/scripts; \
    cp src/LICENSE.md /out/fastvep/LICENSE.md; \
    for f in scripts/check_acmg_stack.py scripts/extract_gnomad_scores.py \
             analysis/acmg_benchmark/scripts/sa_sources/build_gnomad_release_per_chrom.sh \
             analysis/acmg_benchmark/scripts/sa_sources/clingen_gdv_to_oga.py \
             analysis/acmg_benchmark/scripts/sa_sources/repeatmasker_to_bed.py; do \
      test -f "/out/fastvep/$f"; \
    done

# Exomiser command line, checked against the digest of the GitHub release asset.
RUN set -eux; \
    f="exomiser-cli-${EXOMISER_VERSION}-distribution.zip"; \
    curl -fsSLO "https://github.com/exomiser/Exomiser/releases/download/${EXOMISER_VERSION}/$f"; \
    echo "${EXOMISER_SHA256}  $f" | sha256sum -c -; \
    unzip -q "$f"; \
    mv "exomiser-cli-${EXOMISER_VERSION}" /out/exomiser; \
    test -f "/out/exomiser/exomiser-cli-${EXOMISER_VERSION}.jar"

FROM eclipse-temurin:21-jre-noble
ARG FASTVEP_VERSION
ARG EXOMISER_VERSION
LABEL org.opencontainers.image.title="vprio" \
      org.opencontainers.image.description="Rare-disease variant prioritisation: Exomiser phenotype ranking, fastVEP ACMG classification, gene lists. Code and tools only; no data." \
      org.opencontainers.image.version="0.1.1" \
      vprio.fastvep.version="${FASTVEP_VERSION}" \
      vprio.exomiser.version="${EXOMISER_VERSION}" \
      vprio.exomiser.data_version="2512"

RUN apt-get update && apt-get install -y --no-install-recommends \
      python3 bcftools tabix samtools curl unzip ca-certificates \
    && rm -rf /var/lib/apt/lists/*

COPY --from=fetch /out/bin/fastvep /usr/local/bin/fastvep
COPY --from=fetch /out/fastvep /opt/fastvep
COPY --from=fetch /out/exomiser /opt/exomiser
COPY vprio /opt/vprio/vprio
COPY tests /opt/vprio/tests
COPY pyproject.toml README.md config.example.toml /opt/vprio/
COPY docker/config.toml /opt/vprio/config.toml
COPY docker/vprio docker/vprio-data docker/vprio-entrypoint /usr/local/bin/

ENV PYTHONPATH=/opt/vprio \
    PYTHONDONTWRITEBYTECODE=1 \
    VPRIO_CONFIG=/opt/vprio/config.toml \
    VPRIO_DATA=/data \
    FASTVEP_HOME=/opt/fastvep \
    HOME=/tmp

# The build fails unless every tool starts and vprio's tests pass on this platform (no pipes here,
# so no exit status is hidden).
RUN set -e; \
    chmod 0755 /usr/local/bin/vprio /usr/local/bin/vprio-data /usr/local/bin/vprio-entrypoint; \
    vprio --version; \
    fastvep --version; \
    bcftools --version > /dev/null; \
    samtools --version > /dev/null; \
    java -version; \
    test -f /opt/exomiser/exomiser-cli-${EXOMISER_VERSION}.jar; \
    python3 -m unittest discover -s /opt/vprio/tests -t /opt/vprio

WORKDIR /work
# VPRIO_EXTRA_CA=/path/to/root-ca.pem (mounted) adds a root CA at run time, for networks that inspect TLS.
ENTRYPOINT ["vprio-entrypoint"]
CMD ["vprio", "--help"]
