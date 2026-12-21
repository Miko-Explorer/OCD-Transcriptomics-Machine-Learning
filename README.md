# OCD Transcriptomics & Machine Learning

Use the 12 CSV exports from Prompts 1 and 2. The dashboard reads existing results and computes display summaries only. Leave the raw dataset, R script and notebook outside the app folder.

## Start in Windows PowerShell

Open your LE4 Hackathon folder in VS Code. Place the theme file at `LE4 Hackathon/.streamlit/config.toml` (create the .streamlit folder beside Project Directory if necessary). 
In the terminal, start from the LE4 Hackathon root. Python 3.12 was used for testing.

```powershell
python -m pip install -r "Project Directory/requirements.txt"
python -m streamlit run "Project Directory/app.py"
```

Open the local URL printed by Streamlit. Press Ctrl+C in the terminal to stop the server.

## Folder layout

Keep Project Directory and Dashboard Data side by side inside LE4 Hackathon.

| Folder under LE4 Hackathon | Required files |
|---|---|
| .streamlit | config.toml (native dark theme) |
| Project Directory | app.py, backend.py, requirements.txt, README.md |
| Dashboard Data/transcriptomics/collapsed | groups.csv, gene_results.csv, rules.csv, heatmap.csv |
| Dashboard Data/transcriptomics/separate | groups.csv, gene_results.csv, rules.csv, heatmap.csv |
| Dashboard Data/pca_ml | variance.csv, scores.csv |
| Dashboard Data/ensemble_ml | pair_metrics.csv, predictions.csv |

## Explore the results

- Gene Expression opens first. Collapsed gives each of seven participants equal weight. Separate averages ten samples. Pick OCD or CTRL to rank genes by mean CPM. 
- The top-gene limit applies only to the chart. Gene search filters the chart, table and download.
- Differential Analysis keeps the full study totals at the top. Search and direction filters apply to the plots, overlap comparison and table. 
- The dashed lines mark fold-change cutoffs. The volcano plot uses raw p-values, while significance uses the exported FDR rule. Blank ranks indicate nonsignificant genes.
- PCA uses the original five-person training set and two-person test set. The replicate switch affects only the first two pages.
- Model Comparison defaults to mean balanced accuracy. The top cards always summarize 12 pairs. Each metric excludes its own undefined values. 
- The table shows valid pair counts for incomplete metrics. Downloads preserve fractions, signed scores and blank values.
- Model Diagnostics opens on the original pair flagged in the exports. Select one model and one pair. 
- The matrix uses actual classes as rows and predictions as columns. Class 1 means OCD. Class 0 means neurological control.
- The ROC curve groups tied probabilities. Its AUC comes from pair_metrics.csv.

The 12 pairs reuse seven participants. Treat comparisons as exploratory. Each test pair includes only two people.

## Troubleshooting

- Theme appears light or text has low contrast. Check the .streamlit/config.toml location, stop and restart Streamlit from the LE4 Hackathon root. 
- If your browser retained a previous theme choice, open Streamlit Settings and select the project theme.
- Missing or invalid file. Restore the named export from Prompt 1 for transcriptomics or Prompt 2 for PCA and models. 
- Keep the original headers and filenames without upload suffixes such as (1). Refresh the page after replacing files.
- Mapping results unavailable. Both supplied heatmap files have headers only. 
- Populated Prompt 1 exports with verified mappings enable the heatmaps and coverage downloads. Zero significant genes is a separate, valid analysis result.
- Empty table. Clear the sidebar search and choose All genes and Both directions. On narrow screens, open the sidebar with the upper-left arrow. Scroll inside wide tables to see more columns.
- Import error. Run both commands in the same Python environment. 
- A fresh Python 3.12 environment avoids conflicts with the notebook packages. The dashboard uses Streamlit, pandas and Plotly. No scikit-learn installation is needed.