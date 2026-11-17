# syntax=docker/dockerfile:1
# vmd4qpo: upstream GPL-3.0 code cloned at a pinned commit; not vendored.
FROM qpo/base:latest
RUN apt-get update && apt-get install -y --no-install-recommends git \
 && rm -rf /var/lib/apt/lists/*
RUN git clone https://github.com/ChynJin/vmd4qpo.git /opt/vmd4qpo \
 && cd /opt/vmd4qpo && git checkout b38e16f379ff0a9f79c66a246d604f3162a23934
WORKDIR /work
COPY Tools /work/Tools
COPY pipeline/__init__.py pipeline/statistics.py pipeline/missions.py \
     pipeline/tool_registry.py pipeline/tool_capabilities.py pipeline/simulate.py \
     pipeline/io_layout.py /work/pipeline/
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work:/opt/vmd4qpo
ENTRYPOINT ["python", "-m", "Tools.vmd4qpo.run"]
