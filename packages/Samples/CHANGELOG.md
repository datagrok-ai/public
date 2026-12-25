# Samples changelog

## v.next

* core#3212: Fixed the chem-demo Reactions notebook pointing at a table with no data, which broke opening the Chemical plugins Demo project
* Docker: Moved the image onto Wolfi with the conda env copied from a micromamba builder (zero reported CVEs), raised pandas to 2.2 and pinned pyarrow below 26 so the worker imports with NumPy 1.x
* [public#4746](https://github.com/datagrok-ai/public/issues/4746): Moved ScalogramPython to Python 3, made its removeDc input take effect, removed DatawigTest and Ulmo: their packages no longer install on Python 3
* [public#4716](https://github.com/datagrok-ai/public/issues/4716): Removed the Solar System OpenData sample: its API now requires a bearer token
* [public#4744](https://github.com/datagrok-ai/public/issues/4744): Removed the Sentiment Classification sample: its `sentiment` R package is no longer maintained
* [public#4745](https://github.com/datagrok-ai/public/issues/4745): Predictive Model SVM fails on R 4: the outcome column is not converted to a factor
* [public#4787](https://github.com/datagrok-ai/public/issues/4787): PyKNN shows "Variable not found" balloons and a wrong Metric default in Train Model
* [public#4788](https://github.com/datagrok-ai/public/issues/4788): PyKNN Apply fails on rows with missing values
* core#2797: Fixed the Predictive Model SVM sample dropping features whose names contain the target column name
* [public#5057](https://github.com/datagrok-ai/public/issues/5057): Forge: PyKNN training fails with "nameskeys: Value not defined"
* core#2982: PyKNN fits a regressor on a numeric target with continuous values instead of failing with "Unknown label type: continuous"

## 1.6.0 (2026-11-27)

* [public#4636](https://github.com/datagrok-ai/public/issues/4636): Fixed the MySQL and MariaDB sample queries having no inputs and failing with an SQL syntax error
* Notebooks: Migrated sample notebooks to datagrok-api 0.1.0
* Notebooks: Fixed the dashboard shared by the Datagrok API notebook opening only for its author
* Scripts: Migrated nodejs sample scripts to the js-api (`grok`/`DG` globals) following the nodejs script runtime change
* Docker: Raised conda env to Python 3.10 and added security floors (setuptools/wheel/urllib3/pyarrow/jaraco.context/brotli), plus removed stale ensurepip/pkgs-cache copies (VEX)
* Docker: Cleared reported CVEs — added `apt upgrade` for base-image OS packages and upgraded pip/setuptools/wheel in the conda env
* GROK-14287: Dashboards: Fixed errors when opening the "Chemical Space Using tSNE" project
* GROK-14286: Demo Notebooks: Open both the wells table and the notebook view by default
* GROK-8022: Image Classification: Fix weights download 404 by switching to Keras' bundled EfficientNet-B0

## 1.5.0 (2026-05-05)

* Version bump without code changes

## 1.4.2 (2025-09-22)

* GROK-18923: Northwind: order details by @quantity, @productname, @Country: error
* Samples: Notebooks: Use public python API
* Samples: Deprecated more swager files

## 1.2.0 (2024-10-24)

* Queries auto tests
* Pyodide samples

## 1.1.0 (2024-09-09)

* Dependencies bump

## 1.0.4 (2024-07-18)

* Fixes demo swagger connections, projects, scripts

## 1.0.3 (2024-06-05)

This release focuses on improving feature stability and usability.

* Dependency: datagrok-api >= 1.13.0*
* Fixes demo projects
