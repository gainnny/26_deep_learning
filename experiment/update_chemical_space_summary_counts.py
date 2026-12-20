"""Add raw generation-stage QC counts to the completed fingerprint comparison."""

import csv
import json
from pathlib import Path
from PIL import Image, ImageDraw

E = Path(__file__).resolve().parent
path = E / "reinvent_chemical_space_summary.csv"
qc = json.loads((E / "reinvent" / "reinvent_generation_qc.json").read_text(encoding="utf-8"))
with path.open(encoding="utf-8-sig", newline="") as handle:
    row = next(csv.DictReader(handle))

renames = {
    "generated_rows": "retained_output_rows",
    "valid_generated_rows": "retained_valid_rows",
    "invalid_generated_rows": "retained_invalid_rows",
    "unique_valid_generated_structures": "retained_unique_valid_structures",
    "exact_structure_overlap_with_screen_pool": "retained_exact_structure_overlap_with_screen_pool",
    "unique_structures_new_to_screen_pool": "retained_unique_structures_new_to_screen_pool",
}
for old, new in renames.items():
    if old in row:
        row[new] = row.pop(old)

row.update({
    "raw_generated_rows": qc["raw_generated"],
    "raw_valid_generated_rows": qc["valid_smiles"],
    "raw_invalid_generated_rows": qc["invalid_smiles"],
    "raw_unique_valid_generated_structures": qc["unique_canonical_valid"],
    "known_InChIKey_rejected": qc["known_InChIKey_rejected"],
    "quality_novel_retained_structures": qc["quality_similarity_novel_unique"],
    "morgan_include_chirality": False,
})

preferred = [
    "raw_generated_rows", "raw_valid_generated_rows", "raw_invalid_generated_rows",
    "raw_unique_valid_generated_structures", "known_InChIKey_rejected",
    "quality_novel_retained_structures", "retained_output_rows", "retained_valid_rows",
    "retained_invalid_rows", "retained_unique_valid_structures",
    "representative_screen_pool_structures", "retained_exact_structure_overlap_with_screen_pool",
    "retained_unique_structures_new_to_screen_pool", "unique_generated_murcko_scaffolds_including_acyclic",
    "novel_murcko_scaffolds_vs_screen_pool", "novel_murcko_scaffold_fraction",
    "morgan_radius", "morgan_fp_size", "morgan_include_chirality", "similarity_comparison_n", "max_tanimoto_mean",
    "max_tanimoto_median", "max_tanimoto_q10", "max_tanimoto_q25", "max_tanimoto_q75",
    "max_tanimoto_q90", "max_tanimoto_max",
]
with path.open("w", encoding="utf-8-sig", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=preferred)
    writer.writeheader()
    writer.writerow(row)

figure = E / "reinvent_chemical_space.png"
with Image.open(figure) as opened:
    image = opened.convert("RGB")
draw = ImageDraw.Draw(image)
width, height = image.size
draw.rectangle((round(width * 0.60), round(height * 0.95), width, height), fill="white")
image.save(figure, format="PNG", optimize=True)
print(row)
