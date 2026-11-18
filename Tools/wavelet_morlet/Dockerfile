# syntax=docker/dockerfile:1
# wavelet_morlet: Morlet continuous wavelet transform with red-noise Monte Carlo significance
FROM qpo/base:latest

RUN pip install --no-cache-dir PyWavelets==1.10.0

ENTRYPOINT ["python", "-m", "Tools.wavelet_morlet.run"]
