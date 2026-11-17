# syntax=docker/dockerfile:1
# hendrics_pds: HENDRICS 8.5.1 HENfspec on the canonical light curve
FROM qpo/base:latest
RUN pip install --no-cache-dir hendrics==8.5.1
WORKDIR /work
COPY Tools /work/Tools
COPY pipeline /work/pipeline
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.hendrics_pds.run"]
