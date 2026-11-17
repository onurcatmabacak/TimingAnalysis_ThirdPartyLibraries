# syntax=docker/dockerfile:1
# stingray_pds: Stingray AveragedPowerspectrum (MIT, Huppenkothen+2019) with Lorentzian fitting; native multiprocessing for Bartlett segments
FROM qpo/base:latest

RUN pip install --no-cache-dir stingray==2.3.2

WORKDIR /work
COPY Tools /work/Tools
COPY pipeline /work/pipeline
COPY configs /work/configs
COPY schemas /work/schemas
ENV PYTHONPATH=/work
ENTRYPOINT ["python", "-m", "Tools.stingray_pds.run"]
