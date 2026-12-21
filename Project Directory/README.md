# Project Directory

Contains the Streamlit application and its supporting data-processing and visualization functions.

## Files

- `app.py`: Main application entry point. Builds the dashboard pages, sidebar controls, interactive charts, tables and CSV downloads.
- `backend.py`: Loads and validates the exported CSV files, applies filters, calculates display summaries and generates Plotly visualizations.

Run the application from the project root:

```powershell
python -m pip install -r requirements.txt
python -m streamlit run "Project Directory/app.py"
```

The root-level `requirements.txt` supplies the Python dependencies. The root-level `.streamlit/config.toml` supplies the theme.