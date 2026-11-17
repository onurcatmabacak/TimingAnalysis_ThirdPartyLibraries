# syntax=docker/dockerfile:1
# emd_hht: Empirical Mode Decomposition + Hilbert-Huang transform for non-stationary QPOs
FROM qpo/base:latest

RUN pip install --no-cache-dir EMD-signal==1.10.0

WORKDIR /work
COPY Tools /work/Tools
COPY pipeline /work/pipeline
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.emd_hht.run"]
