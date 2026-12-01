# syntax=docker/dockerfile:1
# xronos_pds: the XRONOS 6.0 `powspec` PDS on the canonical light curve,
# fitted with the shared maximum-likelihood Lorentzian model.
#
# The HEASoft/XRONOS runtime is the OFFICIAL NASA/GSFC/HEASARC image
# `heasoft:v6.37.1` (~12.5 GB), built on demand from the pinned HEASARC Docker
# build kit by `Tools/heasoft/build_official.sh`; see `Tools/heasoft/README.md`
# and docs/HEASOFT_INSTALL.md.  It is NOT built by the default CI image job.
#
# The official image already installs the Ubuntu scientific Python stack
# (python3-numpy / python3-scipy / python3-astropy / python3-matplotlib) from
# its own Dockerfile.  The build verifies the imports the adapter needs and
# falls back to `pip install --break-system-packages` (PEP 668: Ubuntu marks
# the system Python externally managed) only if a future official image drops
# one of them -- so the child never silently loses a dependency.
#
# The repository is bind-mounted at /work by pipeline/runners/run_tool_docker.sh,
# so the image carries the pinned HEASoft runtime, not a copy of the code.
FROM heasoft:v6.37.1

LABEL org.opencontainers.image.title="qpo-xronos-pds"
LABEL org.opencontainers.image.description="XRONOS 6.0 powspec PDS (official HEASoft 6.37.1 image) with the shared Lorentzian fit"
LABEL org.opencontainers.image.licence="HEASoft/XRONOS (NASA/GSFC)"
LABEL org.opencontainers.image.source="https://heasarc.gsfc.nasa.gov/docs/xanadu/xronos/"

USER root

# Fail early if the XRONOS task or XSPEC disappeared from the official image.
RUN set -eux; \
    command -v python; python --version; python -m pip --version || true; \
    command -v powspec; command -v xspec; test -x "$HEADAS/bin/powspec"

# Scientific Python stack used by the adapter (numpy/astropy directly, scipy +
# matplotlib through Tools/common.py and pipeline/statistics.py).
RUN set -eux; \
    if ! python -c 'import numpy, scipy, astropy, matplotlib' >/dev/null 2>&1; then \
      echo "scientific Python stack incomplete in heasoft:v6.37.1; installing with pip"; \
      python -m pip install --no-cache-dir --break-system-packages numpy scipy astropy matplotlib; \
    fi; \
    python -c 'import sys, numpy, scipy, astropy, matplotlib; \
               print("python", sys.version.split()[0], "numpy", numpy.__version__, \
                     "scipy", scipy.__version__, "astropy", astropy.__version__, \
                     "matplotlib", matplotlib.__version__)'

# powspec writes parameter files into the first directory of $PFILES.  The
# official image points PFILES at /home/heasoft/pfiles, but the runner injects an
# unprivileged uid (--user $(id -u):$(id -g)) whose home is /tmp, so keep the
# official system parameter files and add a world-writable working directory.
ENV PFILES=/tmp/pfiles;/opt/heasoft/syspfiles
RUN set -eux; \
    test -d /opt/heasoft/syspfiles; \
    mkdir -p /tmp/pfiles; \
    chmod 1777 /tmp/pfiles

# The repository is mounted at /work; the adapter imports Tools.* and
# pipeline.* from there (python -m adds the cwd, PYTHONPATH makes it explicit).
ENV PYTHONPATH=/work
WORKDIR /work
USER heasoft

ENTRYPOINT ["python", "-m", "Tools.xronos_pds.run"]
