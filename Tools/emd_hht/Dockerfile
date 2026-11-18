# syntax=docker/dockerfile:1
# emd_hht: Empirical Mode Decomposition + Hilbert-Huang transform for non-stationary QPOs
FROM qpo/base:latest

RUN pip install --no-cache-dir EMD-signal==1.10.0

ENTRYPOINT ["python", "-m", "Tools.emd_hht.run"]
