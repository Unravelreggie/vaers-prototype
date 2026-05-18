from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


TABLES = {
    "DATA": "*VAERSDATA.csv",
    "SYMPTOMS": "*VAERSSYMPTOMS.csv",
    "VAX": "*VAERSVAX.csv",
}


def source_year(file_name: str) -> str:
    match = re.match(r"^(\d{4})", file_name)
    if match:
        return match.group(1)
    if file_name.startswith("NonDomestic"):
        return "NonDomestic"
    return ""


def open_text(path: Path):
    # VAERS text fields can contain Windows-1252 punctuation bytes such as 0x96.
    # Write output as UTF-8 so downstream tools can read one consistent encoding.
    return path.open("r", encoding="cp1252", newline="")


def merge_table(input_dir: Path, output_dir: Path, table_name: str, pattern: str) -> dict[str, int | str]:
    files = sorted(input_dir.glob(pattern), key=lambda p: p.name)
    if not files:
        raise FileNotFoundError(f"No files matched {pattern} in {input_dir}")

    output_path = output_dir / f"VAERS_{table_name}_all.csv"
    expected_header: list[str] | None = None
    rows_written = 0

    with output_path.open("w", encoding="utf-8", newline="") as out_file:
        writer = csv.writer(out_file, lineterminator="\n")

        for path in files:
            with open_text(path) as in_file:
                reader = csv.reader(in_file)
                header = next(reader, None)
                if header is None:
                    continue

                if expected_header is None:
                    expected_header = header
                    writer.writerow(header + ["SOURCE_FILE", "SOURCE_GROUP", "SOURCE_YEAR"])
                elif header != expected_header:
                    raise ValueError(
                        f"Header mismatch in {path.name}\n"
                        f"Expected: {expected_header}\n"
                        f"Actual:   {header}"
                    )

                group = "NonDomestic" if path.name.startswith("NonDomestic") else "Domestic"
                year = source_year(path.name)
                for row in reader:
                    writer.writerow(row + [path.name, group, year])
                    rows_written += 1

    return {
        "table": table_name,
        "files": len(files),
        "rows": rows_written,
        "output": str(output_path),
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Merge annual VAERS CSVs into three table-level CSV files."
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=Path("AllVAERSDataCSVS"),
        help="Directory containing annual VAERS CSV files.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("merged_vaers_tables"),
        help="Directory for merged output CSV files.",
    )
    args = parser.parse_args()

    input_dir = args.input_dir.resolve()
    output_dir = args.output_dir.resolve()
    if not input_dir.exists():
        raise FileNotFoundError(f"Input directory does not exist: {input_dir}")
    output_dir.mkdir(parents=True, exist_ok=True)

    for table_name, pattern in TABLES.items():
        result = merge_table(input_dir, output_dir, table_name, pattern)
        print(
            f"{result['table']}: merged {result['files']} files, "
            f"{result['rows']} rows -> {result['output']}"
        )


if __name__ == "__main__":
    main()
