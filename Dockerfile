# Build:  docker build -t ghcr.io/akula-prasad/hiv-drm-lod:0.1.0 .
# Push:   docker push ghcr.io/akula-prasad/hiv-drm-lod:0.1.0
FROM mambaorg/micromamba:1.5.8

LABEL org.opencontainers.image.title="hiv-drm-lod" \
      org.opencontainers.image.description="HIV-1 drug resistance calling with a benchmarked limit of detection" \
      org.opencontainers.image.source="https://github.com/AKULA-PRASAD/hiv-drm-lod" \
      org.opencontainers.image.licenses="MIT"

USER root
RUN apt-get update && apt-get install -y --no-install-recommends procps ca-certificates \
    && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

# Every tool pinned. Verify these versions resolve on your platform before building.
COPY --chown=$MAMBA_USER:$MAMBA_USER env.yml /tmp/env.yml
RUN micromamba install -y -n base -f /tmp/env.yml && micromamba clean --all --yes

ENV PATH=/opt/conda/bin:$PATH
# sierralocal ships the HIVdb ASI2 XML; pin the algorithm version in the image so
# a rebuild cannot silently change resistance calls.
RUN python -m pip install --no-cache-dir "sierralocal==0.4.4"

# ENV PATH does not survive a login shell, which rebuilds PATH from /etc/profile.
# Nextflow uses a non-login shell so it works either way, but `docker run -it ... bash -l`
# would otherwise find none of the tools.
RUN echo 'export PATH=/opt/conda/bin:$PATH' > /etc/profile.d/conda.sh
