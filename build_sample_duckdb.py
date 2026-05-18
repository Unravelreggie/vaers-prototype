from __future__ import annotations

from pathlib import Path

import duckdb


ROOT = Path(__file__).resolve().parent
SOURCE_DB = ROOT / "vaers.duckdb"
SAMPLE_DB = ROOT / "sample_vaers.duckdb"

# Keep the public prototype small enough for GitHub/Streamlit deployment.
SAMPLE_LIMIT = 5000
SAMPLE_VAX_TYPES = ("VARCEL", "VARZOS", "HPV", "FLU", "COVID19")


def sql_values(values: tuple[str, ...]) -> str:
    return ", ".join("'" + value.replace("'", "''") + "'" for value in values)


def main() -> None:
    if not SOURCE_DB.exists():
        raise FileNotFoundError(f"Missing source database: {SOURCE_DB}")
    if SAMPLE_DB.exists():
        SAMPLE_DB.unlink()

    con = duckdb.connect(str(SAMPLE_DB))
    con.execute(f"ATTACH '{SOURCE_DB.as_posix()}' AS src (READ_ONLY)")

    vax_type_list = sql_values(SAMPLE_VAX_TYPES)
    con.execute(
        f"""
        CREATE TEMP TABLE selected_ids AS
        SELECT DISTINCT VAERS_ID
        FROM src.vax_report
        WHERE VAX_TYPE IN ({vax_type_list})
        ORDER BY hash(VAERS_ID)
        LIMIT {SAMPLE_LIMIT}
        """
    )

    con.execute(
        """
        CREATE TABLE vaers_data AS
        SELECT d.*
        FROM src.vaers_data d
        JOIN selected_ids ids USING (VAERS_ID)
        """
    )
    con.execute(
        """
        CREATE TABLE vaers_vax AS
        SELECT v.*
        FROM src.vaers_vax v
        JOIN selected_ids ids USING (VAERS_ID)
        """
    )
    con.execute(
        """
        CREATE TABLE vaers_symptoms AS
        SELECT s.*
        FROM src.vaers_symptoms s
        JOIN selected_ids ids USING (VAERS_ID)
        """
    )
    con.execute(
        """
        CREATE TABLE symptoms_long AS
        SELECT s.*
        FROM src.symptoms_long s
        JOIN selected_ids ids USING (VAERS_ID)
        """
    )
    con.execute(
        """
        CREATE TABLE vax_report AS
        SELECT v.*
        FROM src.vax_report v
        JOIN selected_ids ids USING (VAERS_ID)
        """
    )
    con.execute(
        """
        CREATE TABLE symptoms_report AS
        SELECT s.*
        FROM src.symptoms_report s
        JOIN selected_ids ids USING (VAERS_ID)
        """
    )
    con.execute(
        """
        CREATE TABLE vax_type_symptom_counts AS
        SELECT
            v.VAX_TYPE,
            s.SYMPTOM,
            COUNT(DISTINCT v.VAERS_ID) AS reports
        FROM vax_report v
        JOIN symptoms_report s USING (VAERS_ID)
        GROUP BY v.VAX_TYPE, s.SYMPTOM
        """
    )

    index_statements = [
        "CREATE INDEX idx_data_id ON vaers_data(VAERS_ID)",
        "CREATE INDEX idx_data_year ON vaers_data(SOURCE_YEAR_NUM)",
        "CREATE INDEX idx_data_sex ON vaers_data(SEX)",
        "CREATE INDEX idx_data_state ON vaers_data(STATE)",
        "CREATE INDEX idx_vax_id ON vaers_vax(VAERS_ID)",
        "CREATE INDEX idx_vax_type ON vaers_vax(VAX_TYPE)",
        "CREATE INDEX idx_vax_report_id ON vax_report(VAERS_ID)",
        "CREATE INDEX idx_vax_report_type ON vax_report(VAX_TYPE)",
        "CREATE INDEX idx_symptoms_report_id ON symptoms_report(VAERS_ID)",
        "CREATE INDEX idx_symptoms_report_symptom ON symptoms_report(SYMPTOM)",
    ]
    for statement in index_statements:
        con.execute(statement)

    summary = con.execute(
        """
        SELECT
            (SELECT COUNT(*) FROM vaers_data) AS reports,
            (SELECT COUNT(*) FROM vaers_vax) AS vaccine_rows,
            (SELECT COUNT(*) FROM symptoms_report) AS symptom_rows,
            (SELECT COUNT(DISTINCT VAX_TYPE) FROM vax_report) AS vaccine_types
        """
    ).fetchone()
    con.close()

    print(
        "Built sample_vaers.duckdb: "
        f"{summary[0]:,} reports, {summary[1]:,} vaccine rows, "
        f"{summary[2]:,} report-PT rows, {summary[3]:,} vaccine types"
    )


if __name__ == "__main__":
    main()
