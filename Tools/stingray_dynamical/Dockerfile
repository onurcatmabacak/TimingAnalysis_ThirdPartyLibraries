# syntax=docker/dockerfile:1
# stingray_dynamical: Stingray DynamicalPowerspectrum: tracks a transient QPO in time and frequency
FROM qpo/base:latest

RUN pip install --no-cache-dir stingray==2.3.2

ENTRYPOINT ["python", "-m", "Tools.stingray_dynamical.run"]
