#!/bin/sh

if [ -z "$MLFLOW_TRACKING_URI" ] || [ -z "$MODEL_NAME" ]; then
  echo "No model to serve: MLFLOW_TRACKING_URI and MODEL_NAME are set by Datagrok when a model is applied"
  exec tail -f /dev/null
fi
echo "RUNNING mlflow model serving for ${MODEL_NAME}:${MODEL_VERSION} using host ${MLFLOW_TRACKING_URI}"
exec mlflow models serve -m models:/${MODEL_NAME}/${MODEL_VERSION} --host 0.0.0.0 -p 5001
