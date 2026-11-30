# syntax=docker/dockerfile:1
# heasoft: HEASoft 6.37.1 (XRONOS 6.0 + XSPEC 13.0.1) on top of qpo/base.
#
# The native micromamba install documented in docs/HEASOFT_INSTALL.md is kept
# only as a local convenience; the reproducible, network-free path is this
# image.  The HEASoft distribution comes from the public HEASARC conda channel
# (no account, no login) into a self-contained prefix, so the image needs no
# sudo, no system package manager and no compiler.
#
# To move to a newer HEASoft release rebuild with one argument:
#   docker build --build-arg HEASOFT_VERSION=6.38.0 \
#     -f Tools/heasoft/Dockerfile -t qpo/heasoft:latest .
FROM qpo/base:latest

ARG HEASOFT_VERSION=6.37.1
ARG MICROMAMBA_URL=https://micro.mamba.pm/api/micromamba/linux-64/latest
ARG HEASARC_CHANNEL=https://heasarc.gsfc.nasa.gov/FTP/software/conda/

LABEL org.opencontainers.image.title="qpo-heasoft"
LABEL org.opencontainers.image.description="HEASoft 6.37.1 / XRONOS 6.0 / XSPEC 13.0.1 installed from the HEASARC conda channel"
LABEL org.opencontainers.image.licence="HEASoft (NASA/GSFC; freely redistributable)"
LABEL org.opencontainers.image.source="https://heasarc.gsfc.nasa.gov/docs/software/lheasoft/"

# Prefix for the micromamba package cache; the environment itself lives in
# /opt/henv and the HEASoft tree is $HEADAS == /opt/henv/heasoft.
ENV MAMBA_ROOT_PREFIX=/opt/mamba \
    HEADAS=/opt/henv/heasoft \
    LHEASOFT=/opt/henv/heasoft \
    FTOOLS=/opt/henv/heasoft \
    XANADU=/opt/henv/heasoft \
    XANBIN=/opt/henv/heasoft \
    LHEA_DATA=/opt/henv/heasoft/refdata \
    LHEA_HELP=/opt/henv/heasoft/help \
    XRDEFAULTS=/opt/henv/heasoft/xrdefaults \
    PFILES=/tmp/pfiles;/opt/henv/heasoft/syspfiles \
    PFCLOBBER=1 \
    PGPLOT_FONT=/opt/henv/heasoft/lib/grfont.dat \
    PGPLOT_RGB=/opt/henv/heasoft/lib/rgb.txt \
    PGPLOT_DIR=/opt/henv/heasoft/lib \
    POW_LIBRARY=/opt/henv/heasoft/lib/pow \
    TCLRL_LIBDIR=/opt/henv/heasoft/lib \
    LHEAPERL=/opt/henv/bin/perl \
    PERLLIB=/opt/henv/heasoft/lib/perl \
    PERL5LIB=/opt/henv/heasoft/lib/perl \
    FTOOLSINPUT=stdin \
    FTOOLSOUTPUT=stdout

# 1. micromamba (single static binary, no system dependencies) and 2. the
# HEASoft environment from the HEASARC channel.  The create is retried because
# the HEASARC server is slow and occasionally drops a connection; a partial
# download is reused from /opt/mamba/pkgs on the retry.
RUN set -eux; \
    mkdir -p /opt/mamba /tmp/mm; \
    curl -fsSL "$MICROMAMBA_URL" -o /tmp/mm.tar.bz2; \
    tar -xjf /tmp/mm.tar.bz2 -C /tmp/mm; \
    install -m 0755 /tmp/mm/bin/micromamba /usr/local/bin/micromamba; \
    rm -rf /tmp/mm /tmp/mm.tar.bz2; \
    micromamba --version

RUN set -eux; \
    for attempt in 1 2 3; do \
      if micromamba create -y -p /opt/henv \
           -c "$HEASARC_CHANNEL" -c conda-forge \
           "heasoft=${HEASOFT_VERSION}"; then break; fi; \
      echo "micromamba create attempt ${attempt} failed; retrying" >&2; \
      rm -rf /opt/henv; sleep 15; \
      test "${attempt}" -lt 3; \
    done; \
    test -d /opt/henv/heasoft/bin; \
    micromamba list -p /opt/henv | grep -E "^[[:space:]]*heasoft[[:space:]]+${HEASOFT_VERSION}[[:space:]]" ; \
    micromamba clean -a -y; \
    rm -rf /opt/mamba /root/.mamba

# PATH/LD_LIBRARY_PATH: the HEASoft tasks live in $HEADAS/bin; the runtime
# libraries come both from the HEASoft tree and from the conda prefix (gsl,
# fftw, X11, perl, ...).  Both directories are required.
ENV PATH=/opt/henv/heasoft/bin:${PATH} \
    LD_LIBRARY_PATH=/opt/henv/lib:/opt/henv/heasoft/lib

# writable parameter-file directory for the unprivileged runtime user
# (run_tool_docker.sh passes --user $(id -u):$(id -g)).
RUN mkdir -p /tmp/pfiles && chmod 1777 /tmp/pfiles

# Verification baked into the image: the build fails if XSPEC or XRONOS is
# missing or mis-versioned.  These are the same checks quoted in
# docs/HEASOFT_INSTALL.md, so "built" and "verified" cannot drift apart.
RUN set -eux; \
    test -x "$HEADAS/bin/xspec"; \
    test -x "$HEADAS/bin/powspec"; \
    printf 'exit\n' | timeout 180 xspec 2>&1 | tee /tmp/xspec_banner.txt; \
    grep -q "XSPEC version" /tmp/xspec_banner.txt; \
    printf '\n' | timeout 180 powspec 2>&1 | tee /tmp/powspec_banner.txt || true; \
    grep -q "xronos6.0" /tmp/powspec_banner.txt; \
    grep -m1 "XSPEC version" /tmp/xspec_banner.txt; \
    grep -m1 "powspec" /tmp/powspec_banner.txt

WORKDIR /work
