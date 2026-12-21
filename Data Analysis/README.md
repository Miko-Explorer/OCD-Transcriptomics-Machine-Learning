# Data Analysis

Contains the scripts and notebook used to generate the analytical results displayed in the dashboard.

## Files

- `OCD_Transcriptomics.R`: Performs gene count validation, repeated-sample handling, expression filtering, TMM normalization and limma-voom differential expression analysis. Exports results for the collapsed and separate approaches.
- `OCD_ML_PCA_Ensemble.ipynb`: Prepares participant-level gene expression data, fits PCA within training splits, compares five individual classifiers with a soft Voting Classifier, and evaluates 12 held-out pairs. Exports PCA scores, variance, evaluation metrics and predictions.

These files generate the CSV outputs stored in Dashboard Data. They are not required to launch the Streamlit dashboard.