# syntax=docker/dockerfile:1
# wavelet_morlet: Morlet continuous wavelet transform with red-noise Monte Carlo significance
FROM qpo/base:latest

RUN pip install --no-cache-dir PyWavelets==1.10.0

WORKDIR /work
COPY Tools /work/Tools
COPY pipeline/__init__.py pipeline/statistics.py pipeline/missions.py \
     pipeline/tool_registry.py pipeline/tool_capabilities.py pipeline/simulate.py \
     pipeline/io_layout.py /work/pipeline/
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.wavelet_morlet.run"]
