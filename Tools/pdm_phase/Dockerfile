# syntax=docker/dockerfile:1
# pdm_phase: Phase Dispersion Minimization for non-sinusoidal, sparse signals
FROM qpo/base:latest

WORKDIR /work
COPY Tools /work/Tools
COPY pipeline /work/pipeline
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.pdm_phase.run"]
