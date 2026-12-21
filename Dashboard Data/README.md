# Dashboard Data

Contains the 12 precomputed CSV exports used by the Streamlit dashboard. The dashboard loads these files instead of rerunning the R and Python analyses.

## Subfolders

- [ensemble_ml](ensemble_ml/README.md): Classification metrics and individual predictions across the evaluation splits.
- [pca_ml](pca_ml/README.md): Explained variance and participant scores from PCA.
- [transcriptomics](transcriptomics/README.md): Gene expression and differential analysis results for both repeated-sample approaches.

Preserve the CSV filenames, column headers and folder paths when updating the analysis outputs.