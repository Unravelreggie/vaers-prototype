from __future__ import annotations

from pathlib import Path

import duckdb
import pandas as pd


ROOT = Path(__file__).resolve().parent
EXCEL_PATH = ROOT / "meddra_cache.xlsx"
CSV_PATH = ROOT / "meddra_pt_map.csv"
DB_PATH = ROOT / "vaers.duckdb"


def main() -> None:
    if not EXCEL_PATH.exists():
        raise FileNotFoundError(f"Missing MedDRA workbook: {EXCEL_PATH}")
    if not DB_PATH.exists():
        raise FileNotFoundError(f"Missing DuckDB database: {DB_PATH}")

    df = pd.read_excel(EXCEL_PATH, sheet_name="层级结构分析", dtype=str)
    mapping = (
        df[["PT", "PT.1", "PT 编码", "SOC", "SOC.1", "SOC 编码", "主SOC"]]
        .rename(
            columns={
                "PT": "PT_ZH",
                "PT.1": "PT_EN",
                "PT 编码": "PT_CODE",
                "SOC": "SOC_ZH",
                "SOC.1": "SOC_EN",
                "SOC 编码": "SOC_CODE",
                "主SOC": "PRIMARY_SOC",
            }
        )
        .dropna(subset=["PT_EN"])
    )
    for col in mapping.columns:
        mapping[col] = mapping[col].fillna("").astype(str).str.strip()
    mapping = mapping[mapping["PT_EN"] != ""]
    mapping = mapping.sort_values(["PT_EN", "PRIMARY_SOC"], ascending=[True, False])
    mapping = mapping.drop_duplicates(subset=["PT_EN"], keep="first")
    mapping.to_csv(CSV_PATH, index=False, encoding="utf-8-sig")

    con = duckdb.connect(str(DB_PATH))
    con.execute("DROP TABLE IF EXISTS meddra_pt_map")
    con.execute(
        """
        CREATE TABLE meddra_pt_map AS
        SELECT *
        FROM read_csv(?, header=true, all_varchar=true, auto_detect=true)
        """,
        [str(CSV_PATH).replace("\\", "/")],
    )
    con.execute("CREATE INDEX IF NOT EXISTS idx_meddra_pt_en ON meddra_pt_map(PT_EN)")
    total = con.execute("SELECT COUNT(*) FROM meddra_pt_map").fetchone()[0]
    matched = con.execute(
        """
        SELECT COUNT(DISTINCT s.SYMPTOM)
        FROM symptoms_report s
        JOIN meddra_pt_map m ON m.PT_EN = s.SYMPTOM
        """
    ).fetchone()[0]
    vaers_pts = con.execute("SELECT COUNT(DISTINCT SYMPTOM) FROM symptoms_report").fetchone()[0]
    con.close()

    print(f"MedDRA PT map rows: {total:,}")
    print(f"VAERS distinct PT matched: {matched:,}/{vaers_pts:,}")
    print(f"Wrote: {CSV_PATH}")


if __name__ == "__main__":
    main()
