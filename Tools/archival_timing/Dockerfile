# syntax=docker/dockerfile:1
FROM qpo/base:latest
LABEL org.opencontainers.image.title="qpo-archival_timing"
LABEL org.opencontainers.image.description="Archival RXTE/XMM/NICER event-list kHz QPO explorer"
LABEL org.opencontainers.image.licenses="BSD-3-Clause"
RUN pip install --no-cache-dir stingray==2.3.2
COPY Tools/archival_timing /work/Tools/archival_timing
COPY Tools/events.py /work/Tools/events.py
ENTRYPOINT ["python", "-m", "Tools.archival_timing.run"]
