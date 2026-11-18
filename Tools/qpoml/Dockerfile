# syntax=docker/dockerfile:1
# QPOML: upstream research code, pinned commit.  No licence file upstream.
FROM qpo/base:latest
RUN apt-get update && apt-get install -y --no-install-recommends git tk \
 && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir numpy==1.26.4 pandas matplotlib astropy scikit-learn scipy shap xgboost statsmodels seaborn
RUN git clone https://github.com/thissop/QPOML.git /opt/QPOML \
 && cd /opt/QPOML && git checkout 9331c5ce727e26780b48dbd8b5a878b6bb05b42a \
 && sed -i 's/temp_model.train/temp_model.fit/' qpoml/utilities.py \
 && sed -i 's/cv.split(X)/cv.split(X, y)/' qpoml/utilities.py \
 && sed -i 's/self.predictions/self.prediction/' qpoml/main.py
ENV PYTHONPATH=/work:/opt/QPOML
ENTRYPOINT ["python", "-m", "Tools.qpoml.run"]
