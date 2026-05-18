from __future__ import annotations

from pathlib import Path

import duckdb


ROOT = Path(__file__).resolve().parent
MERGED_DIR = ROOT / "merged_vaers_tables"
DB_PATH = ROOT / "vaers.duckdb"
MEDDRA_PT_MAP_CSV = ROOT / "meddra_pt_map.csv"


def csv_path(name: str) -> str:
    return str((MERGED_DIR / name).resolve()).replace("\\", "/")


def main() -> None:
    required = [
        "VAERS_DATA_all.csv",
        "VAERS_VAX_all.csv",
        "VAERS_SYMPTOMS_all.csv",
    ]
    missing = [name for name in required if not (MERGED_DIR / name).exists()]
    if missing:
        raise FileNotFoundError(f"Missing merged CSV files: {missing}")

    con = duckdb.connect(str(DB_PATH))
    temp_dir = str((ROOT / "duckdb_tmp").resolve()).replace("\\", "/")
    con.execute("PRAGMA threads=8")
    con.execute("PRAGMA memory_limit='6GB'")
    con.execute(f"PRAGMA temp_directory='{temp_dir}'")

    print(f"Building {DB_PATH}")
    for table in [
        "vaers_data",
        "vaers_vax",
        "vaers_symptoms",
        "symptoms_long",
        "vax_report",
        "symptoms_report",
        "vax_type_symptom_counts",
    ]:
        con.execute(f"DROP TABLE IF EXISTS {table}")

    print("Importing VAERS_DATA_all.csv")
    con.execute(
        """
        CREATE TABLE vaers_data AS
        SELECT
            *,
            TRY_CAST(AGE_YRS AS DOUBLE) AS AGE_YRS_NUM,
            TRY_CAST(NUMDAYS AS DOUBLE) AS NUMDAYS_NUM,
            TRY_CAST(SOURCE_YEAR AS INTEGER) AS SOURCE_YEAR_NUM,
            CASE
                WHEN DIED = 'Y' OR L_THREAT = 'Y' OR HOSPITAL = 'Y'
                  OR X_STAY = 'Y' OR DISABLE = 'Y' OR BIRTH_DEFECT = 'Y'
                THEN 'Y'
                ELSE ''
            END AS SERIOUS
        FROM read_csv(
            ?,
            header=true,
            all_varchar=true,
            auto_detect=true,
            sample_size=-1,
            ignore_errors=false
        )
        """,
        [csv_path("VAERS_DATA_all.csv")],
    )

    print("Importing VAERS_VAX_all.csv")
    con.execute(
        """
        CREATE TABLE vaers_vax AS
        SELECT *
        FROM read_csv(
            ?,
            header=true,
            all_varchar=true,
            auto_detect=true,
            sample_size=-1,
            ignore_errors=false
        )
        """,
        [csv_path("VAERS_VAX_all.csv")],
    )

    print("Importing VAERS_SYMPTOMS_all.csv")
    con.execute(
        """
        CREATE TABLE vaers_symptoms AS
        SELECT *
        FROM read_csv(
            ?,
            header=true,
            all_varchar=true,
            auto_detect=true,
            sample_size=-1,
            ignore_errors=false
        )
        """,
        [csv_path("VAERS_SYMPTOMS_all.csv")],
    )

    print("Creating symptoms_long")
    con.execute(
        """
        CREATE TABLE symptoms_long AS
        SELECT VAERS_ID, SYMPTOM1 AS SYMPTOM, SYMPTOMVERSION1 AS SYMPTOM_VERSION, SOURCE_GROUP, SOURCE_YEAR
        FROM vaers_symptoms
        WHERE NULLIF(TRIM(SYMPTOM1), '') IS NOT NULL
        UNION ALL
        SELECT VAERS_ID, SYMPTOM2, SYMPTOMVERSION2, SOURCE_GROUP, SOURCE_YEAR
        FROM vaers_symptoms
        WHERE NULLIF(TRIM(SYMPTOM2), '') IS NOT NULL
        UNION ALL
        SELECT VAERS_ID, SYMPTOM3, SYMPTOMVERSION3, SOURCE_GROUP, SOURCE_YEAR
        FROM vaers_symptoms
        WHERE NULLIF(TRIM(SYMPTOM3), '') IS NOT NULL
        UNION ALL
        SELECT VAERS_ID, SYMPTOM4, SYMPTOMVERSION4, SOURCE_GROUP, SOURCE_YEAR
        FROM vaers_symptoms
        WHERE NULLIF(TRIM(SYMPTOM4), '') IS NOT NULL
        UNION ALL
        SELECT VAERS_ID, SYMPTOM5, SYMPTOMVERSION5, SOURCE_GROUP, SOURCE_YEAR
        FROM vaers_symptoms
        WHERE NULLIF(TRIM(SYMPTOM5), '') IS NOT NULL
        """
    )

    print("Creating de-duplicated analysis tables")
    con.execute(
        """
        CREATE TABLE vax_report AS
        SELECT DISTINCT VAERS_ID, VAX_TYPE, VAX_NAME, VAX_MANU, SOURCE_GROUP, SOURCE_YEAR
        FROM vaers_vax
        """
    )
    con.execute(
        """
        CREATE TABLE symptoms_report AS
        SELECT DISTINCT VAERS_ID, SYMPTOM
        FROM symptoms_long
        """
    )

    print("Creating vaccine-type symptom aggregate")
    con.execute(
        """
        CREATE TABLE vax_type_symptom_counts AS
        SELECT
            v.VAX_TYPE,
            s.SYMPTOM,
            COUNT(DISTINCT v.VAERS_ID) AS reports
        FROM vax_report v
        JOIN symptoms_report s ON s.VAERS_ID = v.VAERS_ID
        WHERE NULLIF(TRIM(v.VAX_TYPE), '') IS NOT NULL
          AND NULLIF(TRIM(s.SYMPTOM), '') IS NOT NULL
        GROUP BY v.VAX_TYPE, s.SYMPTOM
        """
    )

    print("Creating indexes")
    index_statements = [
        "CREATE INDEX IF NOT EXISTS idx_data_vaers_id ON vaers_data(VAERS_ID)",
        "CREATE INDEX IF NOT EXISTS idx_data_year ON vaers_data(SOURCE_YEAR)",
        "CREATE INDEX IF NOT EXISTS idx_data_sex ON vaers_data(SEX)",
        "CREATE INDEX IF NOT EXISTS idx_vax_vaers_id ON vaers_vax(VAERS_ID)",
        "CREATE INDEX IF NOT EXISTS idx_vax_type ON vaers_vax(VAX_TYPE)",
        "CREATE INDEX IF NOT EXISTS idx_vax_name ON vaers_vax(VAX_NAME)",
        "CREATE INDEX IF NOT EXISTS idx_vax_manu ON vaers_vax(VAX_MANU)",
        "CREATE INDEX IF NOT EXISTS idx_sym_long_vaers_id ON symptoms_long(VAERS_ID)",
        "CREATE INDEX IF NOT EXISTS idx_sym_long_symptom ON symptoms_long(SYMPTOM)",
        "CREATE INDEX IF NOT EXISTS idx_vax_report_vaers_id ON vax_report(VAERS_ID)",
        "CREATE INDEX IF NOT EXISTS idx_vax_report_type ON vax_report(VAX_TYPE)",
        "CREATE INDEX IF NOT EXISTS idx_sym_report_vaers_id ON symptoms_report(VAERS_ID)",
        "CREATE INDEX IF NOT EXISTS idx_sym_report_symptom ON symptoms_report(SYMPTOM)",
        "CREATE INDEX IF NOT EXISTS idx_vax_type_symptom_type ON vax_type_symptom_counts(VAX_TYPE)",
    ]
    for statement in index_statements:
        con.execute(statement)

    if MEDDRA_PT_MAP_CSV.exists():
        print("Importing MedDRA PT map")
        con.execute("DROP TABLE IF EXISTS meddra_pt_map")
        con.execute(
            """
            CREATE TABLE meddra_pt_map AS
            SELECT *
            FROM read_csv(?, header=true, all_varchar=true, auto_detect=true)
            """,
            [str(MEDDRA_PT_MAP_CSV).replace("\\", "/")],
        )
        con.execute("CREATE INDEX IF NOT EXISTS idx_meddra_pt_en ON meddra_pt_map(PT_EN)")

    print("Row counts")
    for table in [
        "vaers_data",
        "vaers_vax",
        "vaers_symptoms",
        "symptoms_long",
        "vax_report",
        "symptoms_report",
        "vax_type_symptom_counts",
    ]:
        count = con.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
        print(f"{table}: {count:,}")
    if MEDDRA_PT_MAP_CSV.exists():
        count = con.execute("SELECT COUNT(*) FROM meddra_pt_map").fetchone()[0]
        print(f"meddra_pt_map: {count:,}")

    con.close()
    print("Done")


if __name__ == "__main__":
    main()
