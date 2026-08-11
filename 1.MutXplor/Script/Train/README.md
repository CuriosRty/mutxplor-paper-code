# Model-development record

This directory contains the data-preparation scripts and Jupyter notebook retained from MutXplor model development. It is a research record rather than a one-command training package.

Use the repository's preprocessing environment for the BAM and feature-preparation scripts. Use `environment-training.yml` for the PyCaret notebook. The notebook reads these environment variables:

- `MUTXPLOR_TRAINING_DATA`: input training CSV;
- `MUTXPLOR_VALIDATION_DIR`: directory containing validation/test CSV files;
- `MUTXPLOR_TRAINING_OUTPUT_DIR`: directory for models and evaluation outputs.

The checked-in notebook has no execution output or local absolute paths. Its cells preserve the original exploratory order, including separate baseline-model tuning, threshold optimization, and dated model-save/load commands. Before executing the entire notebook, the author should confirm which model object is intended for threshold optimization, whether the repeated `reg_alpha=0.005` grid value is intentional, and which saved model is the formal release artifact. Those choices affect training logic and were therefore not changed during repository sanitization.

The inference workflow uses the separately bundled and smoke-tested `../MutXplor_model_v1.0.pkl`; rerunning this notebook is not required to apply that model.
