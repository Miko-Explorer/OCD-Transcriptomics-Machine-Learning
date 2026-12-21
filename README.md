# OCD Transcriptomics & Machine Learning

This project explores gene expression patterns in OCD and neurological controls using transcriptomics, PCA and machine learning. The Streamlit dashboard reads 12 CSV exports and computes display summaries. Keep the raw dataset, R script and notebook outside the app folder.

## Setup

Open the project root in VS Code and ensure `.streamlit/config.toml` is present. The dashboard was tested with Python 3.12. Run these commands in PowerShell.

```powershell
python -m pip install -r "Project Directory/requirements.txt"
python -m streamlit run "Project Directory/app.py"
```

Open the local URL shown in the terminal. Press Ctrl+C to stop Streamlit.

## Folder structure

Keep Project Directory, Dashboard Data and .streamlit in the project root.

| Folder | Required files |
|---|---|
| .streamlit | config.toml |
| Project Directory | app.py, backend.py, requirements.txt, README.md |
| Dashboard Data/transcriptomics/collapsed | groups.csv, gene_results.csv, rules.csv, heatmap.csv |
| Dashboard Data/transcriptomics/separate | groups.csv, gene_results.csv, rules.csv, heatmap.csv |
| Dashboard Data/pca_ml | variance.csv, scores.csv |
| Dashboard Data/ensemble_ml | pair_metrics.csv, predictions.csv |

## Dashboard features

- **Gene Expression.** The default page compares mean CPM by diagnosis. Collapsed weights seven participants equally. Separate averages ten samples. Rank by OCD or CTRL CPM. The gene search filters charts, tables and downloads. The top-gene limit affects only the chart.
- **Differential Analysis.** Shows full study totals, volcano and MA plots, and gene overlap. Search and direction filters affect plots, overlap and tables. Dashed lines mark fold-change cutoffs. The volcano uses raw p-values. Significance follows the exported FDR rule. Blank ranks indicate nonsignificant genes.
- **PCA.** Displays explained variance and scores from the original five-person training set and two-person test set. The replicate switch affects only transcriptomics.
- **Model Comparison.** Defaults to mean balanced accuracy. Summary cards always use 12 pairs. Undefined metrics are excluded from their means. Tables show valid pair counts. Downloads preserve fractions, signed values and blanks.
- **Model Diagnostics.** Defaults to the original held-out pair. Select a model and pair to view predictions, a confusion matrix and ROC curve. Matrix rows show actual classes and columns show predictions. OCD = 1 and CTRL = 0. ROC groups tied probabilities and uses the exported AUC.

The 12 overlapping test pairs reuse seven participants. Each pair contains two test participants. Treat model results as exploratory.

## Troubleshooting

- **Light theme.** Check `.streamlit/config.toml` and restart from the project root. Select the project theme in Streamlit Settings if needed.
- **Missing or invalid files.** Restore the R or Python CSV exports with their original headers and filenames. Refresh the dashboard.
- **Unavailable heatmaps.** Both heatmap exports contain headers only. Verified gene mappings are required to display heatmaps and coverage. Zero significant genes is a valid result.
- **Empty tables.** Clear the search and select All genes and Both directions. Use the sidebar arrow and scroll inside wide tables on smaller screens.
- **Import errors.** Install and run within the same Python environment. Only Streamlit, pandas and Plotly are required.