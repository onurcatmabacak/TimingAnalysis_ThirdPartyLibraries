# syntax=docker/dockerfile:1
# gp_celerite: Gaussian-process red-noise null (DRW) versus a quasi-periodic kernel; the modern standard for uneven AGN/optical data
FROM qpo/base:latest

RUN pip install --no-cache-dir celerite2==0.3.3

WORKDIR /work
COPY Tools /work/Tools
COPY pipeline /work/pipeline
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.gp_celerite.run"]
