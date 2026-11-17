# syntax=docker/dockerfile:1
# wwz_libwwz: Weighted Wavelet Z-transform (Foster 1996) for time-dependent QPOs
FROM qpo/base:latest

RUN pip install --no-cache-dir libwwz==1.3.4

WORKDIR /work
COPY Tools /work/Tools
COPY pipeline/__init__.py pipeline/statistics.py pipeline/missions.py \
     pipeline/tool_registry.py pipeline/tool_capabilities.py pipeline/simulate.py \
     pipeline/io_layout.py /work/pipeline/
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.wwz_libwwz.run"]
