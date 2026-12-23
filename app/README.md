# Sorbent · Streamlit

This interface calls the [Sorbent engine](../src/sorbent/chem/pipeline.py) from the current checkout directly. No FastAPI server or credentials are required.

## Run

Use Python 3.12. From the repository root, in a virtual environment, run

```sh
python -m pip install -r requirements.txt
python -m streamlit run streamlit_app.py
```

On Streamlit Community Cloud, select `yboulaamane/sorbent`, branch `streamlit`, entry point `streamlit_app.py`, and Python 3.12 in Advanced settings. The root requirements file includes the local project. No additional repository or secrets are needed.

## Workflow

1. The example runs on opening. In **Overview**, select a point to see its structure. Change the axes or distribution property to explore the retained set. The plotted coordinates are descriptors. Clusters are computed separately from Morgan fingerprints.
2. **New library** accepts .smi or .txt with one SMILES and an optional ID per line, pasted lines in that same format, or comma-separated UTF-8 data with a header. Select the CSV columns. IDs must be unique. Blank IDs get generated names. Maximum 1,000 records, 2 MB, 512 characters per SMILES and 100 per ID.
3. **Triage settings** recalculates the entire original submission in input order. Standardization is always enabled. The defaults check Veber, PAINS and BRENK, collapse duplicate structures, and cluster by Butina with a 0.35 distance cutoff.
4. **Compounds** filters by ID, SMILES, InChIKey, alert status and cluster representatives. Click a row for the score breakdown and rule violations. The matching CSV uses the current search.
5. **Quality checks** lists input problems, duplicate sources, alerts and rule failures. The full audit CSV retains all inputs, including failures.
6. **Export** selects the top N retained structures or representatives for CSV or 2D SDF. The JSON report preserves the exact submitted strings, settings, engine versions and full audit. Spreadsheet-sensitive CSV cells are prefixed with an apostrophe.

The score is a weighted geometric mean of property centrality, alert penalty and complexity penalty. Rule checks are reported separately. A high score gives priority under these preferences. It does not establish activity, affinity, safety or clinical value. Inspect flags in context.

## Data handling

The app processes inputs on the Streamlit host, stores results in session state, and uses no shared user-data cache. A public deployment is for public examples. Use a private, controlled environment for proprietary libraries. The host may retain logs, including toolkit diagnostics. Use the original Sorbent service for large runs. Cluster assignments and deduplication are local to each submission.

## Tests

```sh
python -m unittest discover -s app/tests -v
```

The standard-library tests cover input validation, limits, filtering, audit output and CSV export. Engine and Streamlit AppTest checks skip if their dependencies are absent. A full validation should have no skipped tests. Check the browser layout, chart selection, file dialog and downloads in a running instance before public release.
