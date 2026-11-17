# syntax=docker/dockerfile:1
# pyastronomy_glsp: Generalized Lomb-Scargle (Zechmeister & Kuerster 2009) as an independent periodogram implementation
FROM qpo/base:latest

RUN pip install --no-cache-dir PyAstronomy==0.25.0

WORKDIR /work
COPY Tools /work/Tools
COPY pipeline/__init__.py pipeline/statistics.py pipeline/missions.py \
     pipeline/tool_registry.py pipeline/tool_capabilities.py pipeline/simulate.py \
     pipeline/io_layout.py /work/pipeline/
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.pyastronomy_glsp.run"]
