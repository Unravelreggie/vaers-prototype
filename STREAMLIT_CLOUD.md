# Streamlit Community Cloud Prototype Sample

This project can be deployed as a public Streamlit prototype with the small sample database `sample_vaers.duckdb`.

## Included sample

`sample_vaers.duckdb` is generated from the full local `vaers.duckdb` with `build_sample_duckdb.py`.

Default scope:

- Approximately 5,000 VAERS reports
- Selected vaccine types: `VARCEL`, `VARZOS`, `HPV`, `FLU`, `COVID19`
- All vaccine and symptom rows linked to the selected reports
- Derived report-level tables needed by the Streamlit app

The sample is intended for interface demonstration, pharmacovigilance workflow prototyping, and stakeholder feedback. It is not the full VAERS database.

## Regenerate the sample

```powershell
conda activate vaers
python build_sample_duckdb.py
```

Adjust `SAMPLE_LIMIT` and `SAMPLE_VAX_TYPES` in `build_sample_duckdb.py` if the public demo needs a different scope.

## Streamlit Cloud settings

Repository files needed:

- `vaers_streamlit_app.py`
- `requirements.txt`
- `sample_vaers.duckdb`
- `vaers_vaccine_type_map.csv`
- documentation files as needed

Main file:

```text
vaers_streamlit_app.py
```

Optional environment variable:

```text
VAERS_DB_PATH=sample_vaers.duckdb
```

If `VAERS_DB_PATH` is not set, the app tries `vaers.duckdb` first and then falls back to `sample_vaers.duckdb`.

## Important limitation

The public prototype sample is for demonstration only. It should not be used to make final safety conclusions, estimate true incidence, or infer causality. Full pharmacovigilance analysis should be repeated on the complete VAERS database and interpreted with clinical judgment, report quality review, duplicate-report assessment, exposure context, and appropriate validation.
