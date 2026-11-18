# syntax=docker/dockerfile:1
FROM qpo/base:latest

LABEL org.opencontainers.image.title="qpo-badmet"
LABEL org.opencontainers.image.description="BADMET v1.0.0: AGN black-hole mass from variability indicators"
LABEL org.opencontainers.image.licenses="MIT (upstream BADMET); BSD-3-Clause (adapter)"

# Upstream BADMET is pinned to the v1.0.0 tag commit.  Its optional
# requirements.txt pulls JupyterLab, which is not needed in the container.
ARG BADMET_COMMIT=acb7c32edea1abd6f16e3cbf86f1502d6d415455
RUN pip install --no-cache-dir autograd==1.8.0 emcee==3.1.6 \
 && git clone --quiet https://github.com/xiaris/BADMET.git /opt/BADMET \
 && cd /opt/BADMET && git checkout --quiet "$BADMET_COMMIT" && rm -rf .git

ENV PYTHONPATH=/opt/BADMET:/work
COPY Tools/badmet /work/Tools/badmet

ENTRYPOINT ["python", "-m", "Tools.badmet.run"]
