# syntax=docker/dockerfile:1
# bayes_lorentz: Nested-sampling evidence for a Lorentzian QPO on top of a bending power law
FROM qpo/base:latest

RUN pip install --no-cache-dir dynesty==3.2.0

ENTRYPOINT ["python", "-m", "Tools.bayes_lorentz.run"]
