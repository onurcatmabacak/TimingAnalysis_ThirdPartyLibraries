# syntax=docker/dockerfile:1
FROM qpo/base:latest
LABEL org.opencontainers.image.title="qpo-spectral_fit"
LABEL org.opencontainers.image.description="RMF/ARF-aware forward-folded phase-resolved X-ray spectroscopy (no HEASoft)"
LABEL org.opencontainers.image.licenses="BSD-3-Clause"
COPY Tools/spectral_fit /work/Tools/spectral_fit
ENTRYPOINT ["python", "-m", "Tools.spectral_fit.run"]
