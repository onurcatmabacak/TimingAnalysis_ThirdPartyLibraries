# syntax=docker/dockerfile:1
# pylcsim: Simulate X-ray light curves from PSD models (power law + Lorentzian QPOs) for injection/recovery
FROM qpo/base:latest

WORKDIR /work
COPY Tools /work/Tools
COPY pipeline /work/pipeline
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.pylcsim.run"]
