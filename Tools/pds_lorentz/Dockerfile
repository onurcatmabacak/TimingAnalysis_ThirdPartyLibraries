# syntax=docker/dockerfile:1
# pds_lorentz: Binned/averaged Leahy PDS plus multi-Lorentzian maximum-likelihood fit and red-noise null comparison
FROM qpo/base:latest

WORKDIR /work
COPY Tools /work/Tools
COPY pipeline/__init__.py pipeline/statistics.py pipeline/missions.py \
     pipeline/tool_registry.py pipeline/tool_capabilities.py pipeline/simulate.py \
     pipeline/io_layout.py /work/pipeline/
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.pds_lorentz.run"]
