# syntax=docker/dockerfile:1
# wwz_libwwz: Weighted Wavelet Z-transform (Foster 1996) for time-dependent QPOs
FROM qpo/base:latest

RUN pip install --no-cache-dir libwwz==1.3.4

ENTRYPOINT ["python", "-m", "Tools.wwz_libwwz.run"]
