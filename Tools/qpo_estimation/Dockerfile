# syntax=docker/dockerfile:1
# QPOEstimation: upstream package, pinned commit (setup.py declares MIT).
FROM qpo/base:latest
RUN apt-get update && apt-get install -y --no-install-recommends git \
 && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir --retries 10 --timeout 120 bilby celerite george stingray 'dynesty==2.1.5'
RUN git clone https://github.com/MoritzThomasHuebner/QPOEstimation.git /opt/QPOEstimation \
 && cd /opt/QPOEstimation && git checkout ba3a75fdff2a50e66fc5a007447457bb31317a59 || true
ENV PYTHONPATH=/work:/opt/QPOEstimation
ENTRYPOINT ["python", "-m", "Tools.qpo_estimation.run"]
