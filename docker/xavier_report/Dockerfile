# nciccbr/ccbr_xavier_report
# A general-purpose image for rendering pipeline reports: Quarto, R with the
# usual reporting packages (plotly, DT, bslib, maftools, ComplexHeatmap, ...),
# Python 3 and samtools. It contains no pipeline-specific code; pipelines
# mount their own report templates and scripts.
#
# The base is plain Ubuntu, not a CCBR tool image, to keep the image small:
# everything a report needs comes from the conda environment.

FROM nciccbr/ccbr_ubuntu_base_20.04:v7

ARG BUILD_DATE="000000"
ENV BUILD_DATE=${BUILD_DATE}
ARG BUILD_TAG="000000"
ENV BUILD_TAG=${BUILD_TAG}
ARG REPONAME="000000"
ENV REPONAME=${REPONAME}
ARG DOCKERFILE="Dockerfile"
ENV DOCKERFILE=${DOCKERFILE}

ENV DEBIAN_FRONTEND=noninteractive
# UTF-8 for R and Python; a fixed clock zone so report timestamps do not depend on the host.
ENV LANG=C.UTF-8 LC_ALL=C.UTF-8 TZ=UTC

# Only what the build itself needs: HTTPS certificates and a downloader.
RUN apt-get update && \
    apt-get install -y --no-install-recommends ca-certificates wget && \
    apt-get clean && rm -rf /var/lib/apt/lists/* && \
    mkdir -p /opt2 /data2

# micromamba: a single binary that replaces a full conda/mamba installation.
ARG MICROMAMBA_VERSION=2.10.0-0
RUN wget --quiet "https://github.com/mamba-org/micromamba-releases/releases/download/${MICROMAMBA_VERSION}/micromamba-linux-64" -O /usr/local/bin/micromamba && \
    chmod a+rx /usr/local/bin/micromamba

# R, Python, samtools and report packages. Channels and versions are set in environment.yml.
ENV MAMBA_ROOT_PREFIX=/opt2/conda
ENV CONDA_ENV=report
COPY environment.yml /data2/
RUN micromamba create -y -n ${CONDA_ENV} -f /data2/environment.yml && \
    micromamba clean -a -y && \
    chmod -R a+rX /opt2/conda

ENV PATH="/opt2/conda/envs/${CONDA_ENV}/bin:$PATH"

# Quarto from the release tarball. The conda package needs an activated
# environment, which Docker RUN and container exec do not provide.
# https://github.com/conda-forge/quarto-feedstock/issues/30
ARG QUARTO_VERSION=1.6.42
RUN wget --quiet "https://github.com/quarto-dev/quarto-cli/releases/download/v${QUARTO_VERSION}/quarto-${QUARTO_VERSION}-linux-amd64.tar.gz" -O /tmp/quarto.tar.gz && \
    tar -xzf /tmp/quarto.tar.gz -C /opt2 && \
    rm -f /tmp/quarto.tar.gz && \
    ln -s /opt2/quarto-${QUARTO_VERSION} /opt2/quarto && \
    chmod -R a+rX /opt2/quarto-${QUARTO_VERSION}

ENV PATH="/opt2/quarto/bin:$PATH"

# Fail the build if a report dependency is missing.
RUN Rscript -e 'for (p in c("maftools", "ComplexHeatmap", "shiny", "bslib", "plotly", "DT", "dplyr", "tidyr", "ggplot2", "data.table", "jsonlite", "R.utils", "knitr", "rmarkdown")) library(p, character.only = TRUE)' && \
    quarto check knitr && \
    samtools --version | head -1 && \
    python3 --version

COPY ${DOCKERFILE} /opt2/Dockerfile_${REPONAME}.${BUILD_TAG}
RUN chmod a+r /opt2/Dockerfile_${REPONAME}.${BUILD_TAG}

WORKDIR /data2
