"""Compare saved quality-filtered REINVENT molecules with the frozen screen pool."""

import csv
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold


ROOT = Path(__file__).resolve().parent
GENERATED = ROOT / "reinvent_generated_all.csv"
POOL = ROOT / "selected_representatives.csv"
OUT_CSV = ROOT / "reinvent_chemical_space_summary.csv"
OUT_PNG = ROOT / "reinvent_chemical_space.png"
QC_JSON = ROOT / "reinvent" / "reinvent_generation_qc.json"
FP_SIZE = 2048
RADIUS = 2
BATCH_SIZE = 20_000


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def scaffold_key(mol):
    scaffold = MurckoScaffold.GetScaffoldForMol(mol)
    if scaffold is None or scaffold.GetNumAtoms() == 0:
        return "ACYCLIC"
    return Chem.MolToSmiles(scaffold, canonical=True, isomericSmiles=False)


def main():
    gen_rows = read_rows(GENERATED)
    gen_mols = []
    for row in gen_rows:
        mol = Chem.MolFromSmiles(row.get("generated_smiles", ""))
        if mol is not None:
            canonical = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
            gen_mols.append((canonical, mol, scaffold_key(mol)))

    unique_generated = {}
    for canonical, mol, scaffold in gen_mols:
        unique_generated.setdefault(canonical, (mol, scaffold))
    query_items = list(unique_generated.items())
    fpgen = rdFingerprintGenerator.GetMorganGenerator(radius=RADIUS, fpSize=FP_SIZE)
    query_fps = [fpgen.GetFingerprint(item[1][0]) for item in query_items]
    query_scaffolds = [item[1][1] for item in query_items]

    exact_pool_smiles = set()
    pool_scaffolds = set()
    max_similarities = np.zeros(len(query_fps), dtype=np.float32)
    pool_count = 0
    batch = []

    def compare_batch(fingerprints):
        if not fingerprints:
            return
        for idx, query in enumerate(query_fps):
            similarities = DataStructs.BulkTanimotoSimilarity(query, fingerprints)
            batch_max = max(similarities, default=0.0)
            if batch_max > max_similarities[idx]:
                max_similarities[idx] = batch_max

    with POOL.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            smiles = row.get("canonical_smiles", "")
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                continue
            pool_count += 1
            exact_pool_smiles.add(Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True))
            pool_scaffolds.add(scaffold_key(mol))
            batch.append(fpgen.GetFingerprint(mol))
            if len(batch) >= BATCH_SIZE:
                compare_batch(batch)
                batch.clear()
        compare_batch(batch)

    generated_scaffolds = set(query_scaffolds)
    novel_scaffolds = generated_scaffolds - pool_scaffolds
    exact_overlap = len(set(unique_generated) & exact_pool_smiles)
    novel_structure_count = len(unique_generated) - exact_overlap
    similarity_stats = {
        "mean": float(np.mean(max_similarities)),
        "median": float(np.median(max_similarities)),
        "q10": float(np.quantile(max_similarities, 0.10)),
        "q25": float(np.quantile(max_similarities, 0.25)),
        "q75": float(np.quantile(max_similarities, 0.75)),
        "q90": float(np.quantile(max_similarities, 0.90)),
        "maximum": float(np.max(max_similarities)),
    }
    scaffold_denominator = len(generated_scaffolds)
    novel_scaffold_fraction = (
        len(novel_scaffolds) / scaffold_denominator if scaffold_denominator else math.nan
    )

    qc = json.loads(QC_JSON.read_text(encoding="utf-8"))
    summary = {
        "raw_generated_rows": qc["raw_generated"],
        "raw_valid_generated_rows": qc["valid_smiles"],
        "raw_unique_valid_generated_structures": qc["unique_canonical_valid"],
        "quality_novel_retained_structures": qc["quality_similarity_novel_unique"],
        "retained_rows_in_similarity_analysis": len(gen_rows),
        "retained_valid_rows_in_similarity_analysis": len(gen_mols),
        "retained_unique_structures_in_similarity_analysis": len(unique_generated),
        "representative_screen_pool_structures": pool_count,
        "retained_exact_structure_overlap_with_screen_pool": exact_overlap,
        "retained_unique_structures_new_to_screen_pool": novel_structure_count,
        "unique_generated_murcko_scaffolds_including_acyclic": scaffold_denominator,
        "novel_murcko_scaffolds_vs_screen_pool": len(novel_scaffolds),
        "novel_murcko_scaffold_fraction": novel_scaffold_fraction,
        "morgan_radius": RADIUS,
        "morgan_fp_size": FP_SIZE,
        "morgan_include_chirality": False,
        "similarity_comparison_n": len(max_similarities),
        "max_tanimoto_mean": similarity_stats["mean"],
        "max_tanimoto_median": similarity_stats["median"],
        "max_tanimoto_q10": similarity_stats["q10"],
        "max_tanimoto_q25": similarity_stats["q25"],
        "max_tanimoto_q75": similarity_stats["q75"],
        "max_tanimoto_q90": similarity_stats["q90"],
        "max_tanimoto_max": similarity_stats["maximum"],
    }
    with OUT_CSV.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary))
        writer.writeheader()
        writer.writerow(summary)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
    ax = axes[0]
    ax.hist(max_similarities, bins=np.linspace(0, 1, 26), color="#267f8e",
            edgecolor="white", linewidth=0.6)
    ax.axvline(similarity_stats["median"], color="#d87832", linestyle="--", linewidth=2,
               label=f"Median {similarity_stats['median']:.2f}")
    ax.set(xlim=(0, 1), xlabel="Maximum Morgan Tanimoto similarity",
           ylabel="Retained unique structures", title="Similarity to screened candidates")
    ax.legend(frameon=False)
    ax.grid(axis="y", alpha=0.2)

    ax = axes[1]
    ax.barh(["Murcko scaffolds"], [novel_scaffold_fraction], color="#267f8e", label="Novel")
    ax.barh(["Murcko scaffolds"], [1 - novel_scaffold_fraction],
            left=[novel_scaffold_fraction], color="#d8e2e7", label="Already represented")
    ax.set(xlim=(0, 1), xlabel="Fraction of unique generated scaffolds",
           title="Scaffold expansion")
    ax.set_yticks([])
    ax.text(novel_scaffold_fraction / 2, 0,
            f"{len(novel_scaffolds)} new\n{novel_scaffold_fraction:.1%}",
            ha="center", va="center", color="white" if novel_scaffold_fraction > 0.22 else "#17324d",
            fontsize=11, fontweight="bold")
    ax.text(novel_scaffold_fraction + (1 - novel_scaffold_fraction) / 2, 0,
            f"{scaffold_denominator - len(novel_scaffolds)} existing\n{1 - novel_scaffold_fraction:.1%}",
            ha="center", va="center", color="#17324d", fontsize=10)
    fig.suptitle(
        f"REINVENT retained molecules (n={len(unique_generated)}) vs. screened candidates",
        fontsize=14,
    )
    fig.savefig(OUT_PNG, dpi=220, facecolor="white")
    plt.close(fig)
    print(summary)


if __name__ == "__main__":
    main()
