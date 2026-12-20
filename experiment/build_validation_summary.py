#!/usr/bin/env python
"""Build compact, reproducible checks for the report skill.

Reads project artifacts only. It never modifies source datasets or result files.
Run from any working directory with: python experiment/build_validation_summary.py
"""
from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "experiment" / "validation_summary.json"


def read_csv(rel: str) -> tuple[list[str], list[dict[str, str]]]:
    with (ROOT / rel).open("r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        return list(reader.fieldnames or []), list(reader)


def file_info(rel: str, rows: int | None = None, columns: list[str] | None = None) -> dict:
    path = ROOT / rel
    result = {"path": rel, "bytes": path.stat().st_size}
    if rows is not None:
        result["data_rows_excluding_header"] = rows
    if columns is not None:
        result["columns"] = columns
    return result


def main() -> None:
    selected_cols, selected = read_csv("experiment/selected_representatives.csv")
    pool_cols, pool = read_csv("data/merged_clean_pool.csv")
    track_rows: dict[str, list[dict[str, str]]] = {}
    for row in selected:
        track_rows.setdefault(row["track"], []).append(row)

    selected_tracks = {}
    for track in sorted(track_rows):
        rows = track_rows[track]
        selected_tracks[track] = {
            "rows": len(rows),
            "unique_InChIKey": len({r["InChIKey"] for r in rows}),
            "unique_scaffold_or_cluster_id": len({r["scaffold_or_cluster_id"] for r in rows}),
        }

    admet_cols, admet = read_csv("experiment/admet_predictions_full.csv")
    admet_filters = [
        ("DILI", "<", 0.50), ("hERG", "<", 0.50), ("AMES", "<", 0.50),
        ("ClinTox", "<", 0.50), ("HIA_Hou", ">=", 0.70),
        ("Bioavailability_Ma", ">=", 0.35), ("CYP3A4_Veith", "<", 0.70),
    ]
    def passes(row: dict[str, str]) -> bool:
        return all(
            float(row[col]) < threshold if op == "<" else float(row[col]) >= threshold
            for col, op, threshold in admet_filters
        )
    admet_pass = [r for r in admet if passes(r)]

    docking_cols, docking = read_csv("experiment/report_alignment/docking_results_200_corrected.csv")
    top_cols, top = read_csv("experiment/report_alignment/top_candidates_summary_corrected.csv")
    top.sort(key=lambda r: int(r["final_rank"]))
    rank8 = next(r for r in top if int(r["final_rank"]) == 8)
    reinvent_summary_cols, reinvent_summary_rows = read_csv("experiment/reinvent_chemical_space_summary.csv")
    if len(reinvent_summary_rows) != 1:
        raise ValueError("Expected one data row in reinvent_chemical_space_summary.csv")
    reinvent = reinvent_summary_rows[0]
    reinvent_pass_cols, reinvent_pass = read_csv("experiment/reinvent_admet_pass.csv")

    summary = {
        "schema_version": 1,
        "generated_by": "experiment/build_validation_summary.py",
        "source_files": {
            "selected_representatives": file_info("experiment/selected_representatives.csv", len(selected), selected_cols),
            "merged_clean_pool": file_info("data/merged_clean_pool.csv", len(pool), pool_cols),
            "admet_predictions_full": file_info("experiment/admet_predictions_full.csv", len(admet)),
            "docking_results_200_corrected": file_info("experiment/report_alignment/docking_results_200_corrected.csv", len(docking)),
            "top_candidates_summary_corrected": file_info("experiment/report_alignment/top_candidates_summary_corrected.csv", len(top)),
            "reinvent_chemical_space_summary": file_info("experiment/reinvent_chemical_space_summary.csv", len(reinvent_summary_rows)),
            "reinvent_admet_pass": file_info("experiment/reinvent_admet_pass.csv", len(reinvent_pass)),
        },
        "calculations": {
            "clean_pool": {
                "rows": len(pool),
                "unique_InChIKey": len({r["InChIKey"] for r in pool}),
                "basis": "CSV data rows and distinct non-empty InChIKey values; no normalization or rounding.",
            },
            "selected_representatives": {
                "rows": len(selected),
                "unique_InChIKey": len({r["InChIKey"] for r in selected}),
                "tracks": selected_tracks,
                "basis": "CSV data rows; distinct non-empty InChIKey and scaffold_or_cluster_id grouped by the literal track value.",
            },
            "admet": {
                "input_rows": len(admet),
                "criteria": [{"column": c, "operator": op, "threshold": v} for c, op, v in admet_filters],
                "passing_rows": len(admet_pass),
                "passing_tracks": dict(sorted(Counter(r["track"] for r in admet_pass).items())),
                "basis": "All seven conditions applied conjunctively to each row using the recorded numeric columns and thresholds.",
            },
            "docking": {
                "rows": len(docking),
                "track_counts": dict(sorted(Counter(r["track"] for r in docking).items())),
                "basis": "Literal track values in docking_results_200_corrected.csv.",
            },
            "candidate_table_check": {
                "table_rows": len(top),
                "row_8_ID": rank8["ID"],
                "row_8_CNNaffinity_pK_exact": rank8["cnnaffinity_pk"],
                "basis": "Rank 8 selected by integer final_rank from top_candidates_summary_corrected.csv; original decimal string retained.",
            },
            "reinvent": {
                "metrics": {k: reinvent[k] for k in reinvent_summary_cols},
                "admet_passing_rows": len(reinvent_pass),
                "admet_denominator": int(reinvent["quality_novel_retained_structures"]),
                "admet_pass_fraction_exact": len(reinvent_pass) / int(reinvent["quality_novel_retained_structures"]),
                "basis": "Chemical-space/similarity/scaffold metrics are preserved verbatim from the tracked one-row summary produced by the original full-pool comparison. ADMET numerator is the row count of the retained REINVENT ADMET-pass output; denominator is the tracked QC retained-structure count.",
            },
        },
    }
    OUT.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT.relative_to(ROOT)} ({OUT.stat().st_size} bytes)")
    print(f"selected representatives: {len(selected)} rows; tracks={selected_tracks}")
    print(f"ADMET: {len(admet_pass)} / {len(admet)}; track counts={summary['calculations']['admet']['passing_tracks']}")
    print(f"docking: {len(docking)} rows; tracks={summary['calculations']['docking']['track_counts']}")
    print(f"rank 8 CNNaffinity (pK): {rank8['cnnaffinity_pk']}")


if __name__ == "__main__":
    main()
