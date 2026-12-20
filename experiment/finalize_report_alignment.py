"""Create readout corrections, cleaned figure copies, and alignment notes."""

import csv
import json
import shutil
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

E = Path(__file__).resolve().parent
ROOT = E.parent
MODIFIED = E / "report_alignment"
MODIFIED.mkdir(exist_ok=True)


def copy_renamed_summary():
    copied = copy_corrected_table(E / "top_candidates_summary.csv", "top_candidates_summary_corrected.csv")
    if copied is None:
        raise ValueError("The required CNNaffinity source column was not found in top_candidates_summary.csv")
    return copied


def copy_corrected_table(source, target_name):
    target = MODIFIED / target_name
    with source.open(encoding="utf-8-sig", newline="") as src:
        reader = csv.reader(src)
        header = next(reader)
        rows = list(reader)
    old = "cnnaffinity_kcal_mol"
    new = "cnnaffinity_pk"
    if old not in header:
        return None
    header[header.index(old)] = new
    with target.open("w", encoding="utf-8-sig", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(header)
        writer.writerows(rows)
    return target


def clean_footer(source_name, target_name, rectangles):
    source = E / source_name
    target = MODIFIED / target_name
    with Image.open(source) as opened:
        image = opened.convert("RGB")
    draw = ImageDraw.Draw(image)
    width, height = image.size
    for x1, y1, x2, y2 in rectangles:
        draw.rectangle((round(width*x1), round(height*y1),
                        round(width*x2), round(height*y2)), fill="white")
    image.save(target, format="PNG", optimize=True)
    return target


def label_chemical_space_sample_size():
    path = E / "reinvent_chemical_space.png"
    with Image.open(path) as opened:
        image = opened.convert("RGB")
    draw = ImageDraw.Draw(image)
    width, height = image.size
    draw.rectangle((0, 0, width, round(height * 0.055)), fill="white")
    font = ImageFont.truetype("C:/Windows/Fonts/arial.ttf", max(24, round(height * 0.034)))
    title = "REINVENT retained molecules (n=382) vs. screened candidates"
    bounds = draw.textbbox((0, 0), title, font=font)
    text_width = bounds[2] - bounds[0]
    draw.text(((width - text_width) / 2, 1), title, fill="#111111", font=font)
    image.save(path, format="PNG", optimize=True)


def read_csv_row(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return next(csv.DictReader(handle))


def write_summary():
    docking = json.loads((E / "docking_run_summary.json").read_text(encoding="utf-8"))
    ranking = docking["ranking"]
    target_rows = list(csv.DictReader((E / "target_selection_opentargets.csv").open(
        encoding="utf-8-sig", newline="")))
    scores = {r["target_symbol"]: float(r["overall_association_score"]) for r in target_rows}
    criteria = list(csv.DictReader((E / "admet_filter_criteria.csv").open(
        encoding="utf-8-sig", newline="")))
    criterion_cols = [r["column"] for r in criteria]
    chem = read_csv_row(E / "reinvent_chemical_space_summary.csv")
    qc = json.loads((E / "reinvent" / "reinvent_generation_qc.json").read_text(encoding="utf-8"))
    chem_path = "experiment/reinvent_chemical_space_summary.csv"

    report = f'''# Project and report alignment review

## 1. GNINA scores, ranking rule, and property filters

The original result tables are preserved. Corrected copies of `top_candidates_summary.csv`, `docking_results_200.csv`, `reinvent_top_analogs.csv`, and `reinvent_gnina_top30_all.csv` are in `experiment/report_alignment/`; only the `cnnaffinity_kcal_mol` header was renamed to `cnnaffinity_pk`. No score values changed.

| GNINA field | Meaning | Direction |
|---|---|---|
| `minimizedAffinity` / Vina score | Empirical docking score, kcal/mol | Lower is better |
| `CNNaffinity` | Predicted binding affinity, pK | Higher is better |
| `CNNscore` | Probability that the pose is a good pose (<2 Å RMSD), on a 0–1 scale | Higher is better |

The recorded final docking ranking heuristic is: `{ranking}`. It uses predicted activity (weight 0.40), inverse DILI percentile (0.20), and inverse Vina minimized-affinity percentile (0.40). `CNNscore` is not included; keep it as a separate pose-quality reference. Before docking, the 289 ADMET passers were separately prioritized with `predicted_pEC50 - 1.5 × DILI + 0.3 × Bioavailability_Ma`, with a Track B quota, to select the docking set. The top docked entry should be described as **“rank 1 under the defined final heuristic score rule”**, not as the most promising drug.

The actual sequential ADMET criteria in `admet_filter_criteria.csv` are: {', '.join(criterion_cols)}. Neither solubility nor `logP` appears as a pass/fail criterion. State that they were **not used for filtering and are presented only for candidate comparison and interpretation**.

## 2. Target selection: NR1H4/FXR

Open Targets scores in the saved comparison table are NR1H4 **{scores['NR1H4']:.3f}**, THRB **{scores['THRB']:.3f}**, and PPARA **{scores['PPARA']:.3f}**. NR1H4 is not the score leader; do not call it the “top Open Targets target.” These are association evidence scores, not probabilities of therapeutic success.

The defensible project rationale is practical and mechanistic: FXR/NR1H4 regulates bile-acid signaling, and PDB 6HL1 supplies an agonist-bound human FXR ligand-binding-domain structure with CDCA (ligand JN3) and an NCoA-2 coactivator peptide. This enables a structure-based screen with a defined ligand pocket. 6HL1 is a ligand-binding-domain construct, not full-length NR1H4.

Clinical context should be balanced. Obeticholic acid is an FXR agonist studied in MASH but is **not approved for MASH**; its trial history is a target-class limitation, not evidence that a new in-silico molecule will succeed. In the United States, resmetirom (THR-β agonist) received FDA approval for eligible noncirrhotic MASH/NASH with moderate-to-advanced fibrosis in March 2024, and semaglutide (GLP-1 receptor agonist) received FDA approval for MASH with moderate-to-advanced fibrosis in August 2025. They are clinical comparators with different mechanisms, not FXR comparators.

## 3. REINVENT chemical-space expansion

The generation QC records {qc['raw_generated']} generated rows, {qc['valid_smiles']} valid rows, {qc['unique_canonical_valid']} unique valid structures, and {qc['known_InChIKey_rejected']} known InChIKey rejected. After PAINS, synthesizability, seed-similarity, and known-structure filters, {qc['quality_similarity_novel_unique']} retained novel structures remained. The file `reinvent_generated_all.csv` contains that retained set, not the raw 1,200 rows. The nearest-neighbor Morgan similarity and Murcko scaffold comparison below therefore describe these {chem['similarity_comparison_n']} retained structures against the full representative screen pool.

Comparison used {chem['similarity_comparison_n']} retained structures against {chem['representative_screen_pool_structures']} standardized representatives using Morgan radius {chem['morgan_radius']} fingerprints of {chem['morgan_fp_size']} bits (chirality excluded) and maximum Tanimoto similarity. Mean / median / 10th–90th percentile maximum similarity: {float(chem['max_tanimoto_mean']):.3f} / {float(chem['max_tanimoto_median']):.3f} / {float(chem['max_tanimoto_q10']):.3f}–{float(chem['max_tanimoto_q90']):.3f}. Exact canonical-structure overlap with the representative pool: {chem['retained_exact_structure_overlap_with_screen_pool']}; retained structures new to that pool: {chem['retained_unique_structures_new_to_screen_pool']}. The 1.000 upper tail can include stereochemical variants because chirality is excluded from the fingerprint.

The retained structures contain {chem['unique_generated_murcko_scaffolds_including_acyclic']} unique Murcko scaffold categories (including the acyclic category); {chem['novel_murcko_scaffolds_vs_screen_pool']} are absent from the representative pool ({float(chem['novel_murcko_scaffold_fraction']):.1%}). The full metric row, including all 1,200 → 1,193 → 842 → 382 stage counts, is in `{chem_path}`; the English visualization is `experiment/reinvent_chemical_space.png`.

## 4. Existing visualization footers

The source figures are preserved. The cleaned copy `experiment/report_alignment/fig2_dataset_overview_clean.png` removes only the small lower-margin metadata notes, without changing plotted data or the figure layout. The ligand-efficiency figure's lower note identifies three candidates omitted by its displayed axis range; it is retained because removing it would conceal a data-range exclusion.

## Sources and saved evidence

- PDB 6HL1: https://www.rcsb.org/structure/6HL1
- GNINA score semantics: https://gnina.github.io/gnina/rsc_workshop2021/
- Open Targets association-score interpretation: https://www.ebi.ac.uk/training/online/courses/open-targets-quick-tour/open-targets-platform/explore-target-disease-associations/
- FDA resmetirom approval: https://www.fda.gov/news-events/press-announcements/fda-approves-first-treatment-patients-liver-scarring-due-fatty-liver-disease
- FDA semaglutide MASH approval: https://www.fda.gov/drugs/news-events-human-drugs/fda-approves-treatment-serious-liver-disease-known-mash
- FDA obeticholic-acid MASH advisory review: https://www.fda.gov/media/168215/download#page=8
- Final phase 3 MASH trial results for obeticholic acid: https://pubmed.ncbi.nlm.nih.gov/43139210/
- Saved project evidence: `experiment/docking_run_summary.json`, `experiment/admet_filter_criteria.csv`, `experiment/target_selection_opentargets.csv`, `experiment/reinvent_generation_qc.json`, and `experiment/reinvent_chemical_space_summary.csv`.
'''
    (ROOT / "experiment" / "report_alignment_summary.md").write_text(report, encoding="utf-8")

    log = E / "attempt_log.md"
    marker = "| 2026-12-18 | Report alignment review"
    existing = log.read_text(encoding="utf-8")
    if marker not in existing:
        entry = (
            "\n\n| 2026-12-18 | Report alignment review | Corrected-unit candidate summary copy, "
            "transparent ranking/property/target rationale, and RDKit Morgan/Murcko comparison "
            "of 382 retained REINVENT structures against 1,041,623 representatives; created a "
            "cleaned copy of the database-overview figure. | No docking, model inference, or "
            "generation rerun. Raw generation counts retained from QC: 1,200 / 1,193 valid / "
            "842 unique / 382 quality-filtered retained. | Morgan max-Tanimoto median 0.799; "
            "84/103 retained Murcko scaffold categories absent from representative pool. | "
            "See experiment/report_alignment_summary.md and experiment/reinvent_chemical_space_summary.csv. |"
        )
        with log.open("a", encoding="utf-8", newline="") as handle:
            handle.write(entry)


def main():
    corrected = [copy_renamed_summary()]
    related_tables = [
        (E / "docking_results_200.csv", "docking_results_200_corrected.csv"),
        (E / "reinvent_top_analogs.csv", "reinvent_top_analogs_corrected.csv"),
        (E / "reinvent" / "reinvent_gnina_top30_all.csv", "reinvent_gnina_top30_all_corrected.csv"),
        (E / "redocking_ex8" / "runs" / "20261216T133205207944Z" / "ranking_main_ex8.csv",
         "ranking_main_ex8_corrected.csv"),
        (E / "redocking_ex8" / "runs" / "20261216T133205207944Z" / "ranking_reinvent_ex8.csv",
         "ranking_reinvent_ex8_corrected.csv"),
    ]
    corrected.extend(
        copied for src, dst in related_tables if src.exists()
        if (copied := copy_corrected_table(src, dst)) is not None
    )
    clean_footer(
        "fig2_dataset_overview.png", "fig2_dataset_overview_clean.png",
        [(0.055, 0.933, 0.27, 0.957), (0.825, 0.933, 0.995, 0.957)],
    )
    label_chemical_space_sample_size()
    write_summary()
    print("corrected_copies", corrected)
    print("summary", ROOT / "experiment" / "report_alignment_summary.md")


if __name__ == "__main__":
    main()
