# syntax=docker/dockerfile:1
# pdm_phase: Phase Dispersion Minimization for non-sinusoidal, sparse signals
FROM qpo/base:latest

WORKDIR /work
COPY Tools /work/Tools
COPY pipeline/__init__.py pipeline/statistics.py pipeline/missions.py \
     pipeline/tool_registry.py pipeline/tool_capabilities.py pipeline/simulate.py \
     pipeline/io_layout.py /work/pipeline/
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.pdm_phase.run"]
