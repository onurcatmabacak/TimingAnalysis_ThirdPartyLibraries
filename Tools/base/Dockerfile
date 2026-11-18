# syntax=docker/dockerfile:1
# Pinned by digest (amd64) so a rebuild cannot silently change the base.
FROM python:3.12-slim-bookworm@sha256:935c3c5b12357a7e10caa9c1e6ca5692344d97cf229832ef584be2cec9fc03df

LABEL org.opencontainers.image.title="qpo-base"
LABEL org.opencontainers.image.description="Pinned Python stack shared by all QPO timing tool images"
LABEL org.opencontainers.image.licenses="BSD-3-Clause"

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONDONTWRITEBYTECODE=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    MPLBACKEND=Agg \
    MPLCONFIGDIR=/tmp/mpl \
    XDG_CACHE_HOME=/tmp/.cache \
    QPO_IN_CONTAINER=1

RUN apt-get update \
 && apt-get install -y --no-install-recommends build-essential git curl \
 && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir \
    numpy==1.26.4 \
    scipy==1.17.1 \
    astropy==7.2.3 \
    matplotlib==3.9.2

COPY Tools /work/Tools
COPY pipeline /work/pipeline
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work

WORKDIR /work
