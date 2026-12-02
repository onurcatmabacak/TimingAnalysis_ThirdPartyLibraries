# syntax=docker/dockerfile:1
# xspec_fit: a real PyXspec spectral fit on the OFFICIAL HEASoft image.
#
# The runtime is the official NASA/GSFC/HEASARC image `heasoft:v6.37.1`
# (HEASoft 6.37.1, XSPEC 13.0.1, PyXspec 2.2.0).  It is built ON DEMAND by
# `Tools/heasoft/build_official.sh` and is never built by push CI: the official
# image is 7.81 GB measured (12.5 GB by the HEASARC figure) and takes 45-120 min.
# See docs/HEAVY_TOOLS.md and docs/HEASOFT_INSTALL.md.
#
# The official image already sets HEADAS=/opt/heasoft, puts
# /opt/heasoft/lib/python on PYTHONPATH and /opt/heasoft/lib on
# LD_LIBRARY_PATH, so `import xspec` works without sourcing headas-init.sh.
# The build below proves it and prepends the bind-mounted repository (/work) so
# `python3 -m Tools.xspec_fit.run` resolves the adapter from the checkout.
#
# The repository is bind-mounted at /work by pipeline/runners/run_tool_docker.sh:
# the image carries XSPEC, not a copy of the code.
FROM heasoft:v6.37.1

LABEL org.opencontainers.image.title="qpo-xspec_fit"
LABEL org.opencontainers.image.description="XSPEC 13.0.1 PyXspec spectral fitting (official HEASoft 6.37.1 image)"
LABEL org.opencontainers.image.licence="HEASoft/XSPEC (NASA/GSFC)"
LABEL org.opencontainers.image.source="https://heasarc.gsfc.nasa.gov/docs/xspec/"

# Fail the build if the official image ever drops PyXspec, before the tool is
# ever asked to fit a spectrum.
RUN python3 -c "import xspec; print('PyXspec', xspec.Xset.version, 'HEADAS', __import__('os').environ.get('HEADAS'))"

ENV PYTHONPATH=/work${PYTHONPATH:+:$PYTHONPATH}
WORKDIR /work

ENTRYPOINT ["python3", "-m", "Tools.xspec_fit.run"]
