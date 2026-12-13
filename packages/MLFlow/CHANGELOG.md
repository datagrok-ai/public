# MLflow changelog

## v.next

* [public#4848](https://github.com/datagrok-ai/public/issues/4848): Fixed the container hardcoding the tracking server to 192.168.1.101 and restarting every 20 minutes outside that network; without a model it now waits instead of crash-looping

## 1.2.0 (2026-11-27)

* Forge: fixed the warning "MLflow model was not updated" after another tab of the same user had already removed the model's row
* Forge: the published MLflow models you may use appear in the Forge catalog as your own rows; their containers stop after 60 idle minutes
* Docker: Rebuilt the mlflow container on Wolfi to clear the Debian CVEs; pyenv Pythons bootstrap model environments from current pip/setuptools wheels
* Docker: rebased the mlflow container on Debian 13 with pinned mlflow 3.14.0 (was unpinned ghcr.io :latest on EOL Debian 11) and raised pip/setuptools/wheel/cryptography security floors (VEX)
* Docker: upgraded the mlflow container to mlflow 3.17.2 (RCE fix), cryptography 50 and Python 3.11 (needed by pillow 13 and filelock 4.2)

## 1.1.1 (2025-04-24)

Standardized plugin name to title case in README and changelog

## 1.0.1 (2025-02-12)

Adds boto dependency to the MLFlow container

## 1.0.0 (2024-11-08)

Package release for NPM.

## 0.0.1 (2024-06-20)

Initial release of MLFlow package
