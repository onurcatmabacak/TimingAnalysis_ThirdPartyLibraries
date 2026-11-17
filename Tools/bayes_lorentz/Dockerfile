# syntax=docker/dockerfile:1
# bayes_lorentz: Nested-sampling evidence for a Lorentzian QPO on top of a bending power law
FROM qpo/base:latest

RUN pip install --no-cache-dir dynesty==3.2.0

WORKDIR /work
COPY Tools /work/Tools
COPY pipeline/__init__.py pipeline/statistics.py pipeline/missions.py \
     pipeline/tool_registry.py pipeline/tool_capabilities.py pipeline/simulate.py \
     pipeline/io_layout.py /work/pipeline/
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.bayes_lorentz.run"]
