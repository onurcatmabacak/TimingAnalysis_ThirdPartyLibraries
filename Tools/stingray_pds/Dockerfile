# syntax=docker/dockerfile:1
# stingray_pds: Stingray AveragedPowerspectrum (MIT, Huppenkothen+2019) with Lorentzian fitting; native multiprocessing for Bartlett segments
FROM qpo/base:latest

RUN pip install --no-cache-dir stingray==2.3.2

ENTRYPOINT ["python", "-m", "Tools.stingray_pds.run"]
