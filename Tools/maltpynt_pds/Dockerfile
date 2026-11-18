# syntax=docker/dockerfile:1
# MaLTPyNT 2.0.1 needs Python <=3.11 and an older setuptools for astropy_helpers.
FROM python:3.11-slim
RUN apt-get update && apt-get install -y --no-install-recommends gcc g++ libgomp1 \
 && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir --retries 10 --timeout 120 \
    'setuptools==57.5.0' wheel 'numpy<2' scipy astropy matplotlib
RUN pip install --no-cache-dir --no-build-isolation --retries 10 --timeout 120 \
    'maltpynt==2.0.1'
COPY Tools/maltpynt_pds/sitecustomize.py /usr/local/lib/python3.11/site-packages/sitecustomize.py
COPY Tools/maltpynt_pds/run.py /opt/maltpynt_run.py
ENTRYPOINT ["python", "/opt/maltpynt_run.py"]
