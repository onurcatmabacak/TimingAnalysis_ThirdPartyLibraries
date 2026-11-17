# syntax=docker/dockerfile:1
# astropy_lsp: Lomb-Scargle periodogram (fast/chi2) with analytic Baluev FAP and bootstrap calibration
FROM qpo/base:latest

WORKDIR /work
COPY Tools /work/Tools
COPY pipeline /work/pipeline
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.astropy_lsp.run"]
