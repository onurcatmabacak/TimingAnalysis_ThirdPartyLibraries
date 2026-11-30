# syntax=docker/dockerfile:1
# xronos_pds: the XRONOS 6.0 `powspec` PDS on the canonical light curve,
# fitted with the shared maximum-likelihood Lorentzian model.
#
# The HEASoft/XRONOS installation comes from the qpo/heasoft layer; this child
# only selects the adapter entry point.  The repository is bind-mounted at
# /work by pipeline/runners/run_tool_docker.sh, so the image carries the
# pinned HEASoft runtime, not a copy of the code.
FROM qpo/heasoft:latest

LABEL org.opencontainers.image.title="qpo-xronos-pds"
LABEL org.opencontainers.image.description="XRONOS 6.0 powspec PDS (HEASoft 6.37.1) with the shared Lorentzian fit"
LABEL org.opencontainers.image.licence="HEASoft/XRONOS (NASA/GSFC)"
LABEL org.opencontainers.image.source="https://heasarc.gsfc.nasa.gov/docs/xanadu/xronos/"

ENTRYPOINT ["python", "-m", "Tools.xronos_pds.run"]
