# syntax=docker/dockerfile:1
# pyastronomy_glsp: Generalized Lomb-Scargle (Zechmeister & Kuerster 2009) as an independent periodogram implementation
FROM qpo/base:latest

RUN pip install --no-cache-dir PyAstronomy==0.25.0

ENTRYPOINT ["python", "-m", "Tools.pyastronomy_glsp.run"]
