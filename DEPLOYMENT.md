# Deployment Notes

This repository is prepared for public GitHub hosting and a Vercel static prototype page.

## What is included

- Streamlit application source: `vaers_streamlit_app.py`
- VAERS build scripts: `merge_vaers_three_tables.py`, `build_vaers_duckdb.py`
- Documentation: `README.md`, `PRODUCT.md`, `TECHNICAL.md`
- Vercel static landing page: `public/index.html`
- Python dependencies: `requirements.txt`

## What is intentionally excluded

- `vaers.duckdb`: local DuckDB build output, approximately several GB.
- `AllVAERSDataCSVS/` and `AllVAERSDataCSVS.zip`: raw VAERS data.
- `merged_vaers_tables/`: generated intermediate CSVs.
- `meddra_cache.xlsx` and `meddra_pt_map.csv`: MedDRA-derived local mapping files that may be license-restricted.

## Vercel limitation

Vercel is suitable here for the public static prototype page. The full Streamlit app requires a Python runtime, a long-running web process, and access to a large DuckDB file, so it should be deployed on a platform designed for Streamlit/Python apps, such as Streamlit Community Cloud, Hugging Face Spaces, Render, Fly.io, or a VM.

## Local Streamlit run

```powershell
conda activate vaers
streamlit run vaers_streamlit_app.py
```

