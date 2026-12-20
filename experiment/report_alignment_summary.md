# Project and report alignment review

## 1. GNINA scores, ranking rule, and property filters

The original result tables are preserved. Corrected copies of `top_candidates_summary.csv`, `docking_results_200.csv`, `reinvent_top_analogs.csv`, and `reinvent_gnina_top30_all.csv` are in `experiment/report_alignment/`; only the `cnnaffinity_kcal_mol` header was renamed to `cnnaffinity_pk`. No score values changed.

| GNINA field | Meaning | Direction |
|---|---|---|
| `minimizedAffinity` / Vina score | Empirical docking score, kcal/mol | Lower is better |
| `CNNaffinity` | Predicted binding affinity, pK | Higher is better |
| `CNNscore` | Probability that the pose is a good pose (<2 Å RMSD), on a 0–1 scale | Higher is better |

The recorded final docking ranking heuristic is: `final_score = 0.40 activity percentile + 0.20 inverse DILI percentile + 0.40 inverse Vina affinity percentile; heuristic, no calibration`. It uses predicted activity (weight 0.40), inverse DILI percentile (0.20), and inverse Vina minimized-affinity percentile (0.40). `CNNscore` is not included; keep it as a separate pose-quality reference. Before docking, the 289 ADMET passers were separately prioritized with `predicted_pEC50 - 1.5 × DILI + 0.3 × Bioavailability_Ma`, with a Track B quota, to select the docking set. The top docked entry should be described as **“rank 1 under the defined final heuristic score rule”**, not as the most promising drug.

The actual sequential ADMET criteria in `admet_filter_criteria.csv` are: DILI, hERG, AMES, ClinTox, HIA_Hou, Bioavailability_Ma, CYP3A4_Veith. Neither solubility nor `logP` appears as a pass/fail criterion. State that they were **not used for filtering and are presented only for candidate comparison and interpretation**.

## 2. Target selection: NR1H4/FXR

Open Targets scores in the saved comparison table are NR1H4 **0.332**, THRB **0.359**, and PPARA **0.401**. NR1H4 is not the score leader; do not call it the “top Open Targets target.” These are association evidence scores, not probabilities of therapeutic success.

The defensible project rationale is practical and mechanistic: FXR/NR1H4 regulates bile-acid signaling, and PDB 6HL1 supplies an agonist-bound human FXR ligand-binding-domain structure with CDCA (ligand JN3) and an NCoA-2 coactivator peptide. This enables a structure-based screen with a defined ligand pocket. 6HL1 is a ligand-binding-domain construct, not full-length NR1H4.

Clinical context should be balanced. Obeticholic acid is an FXR agonist studied in MASH but is **not approved for MASH**; its trial history is a target-class limitation, not evidence that a new in-silico molecule will succeed. In the United States, resmetirom (THR-β agonist) received FDA approval for eligible noncirrhotic MASH/NASH with moderate-to-advanced fibrosis in March 2024, and semaglutide (GLP-1 receptor agonist) received FDA approval for MASH with moderate-to-advanced fibrosis in August 2025. They are clinical comparators with different mechanisms, not FXR comparators.

## 3. REINVENT chemical-space expansion

The generation QC records 1200 generated rows, 1193 valid rows, 842 unique valid structures, and 1 known InChIKey rejected. After PAINS, synthesizability, seed-similarity, and known-structure filters, 382 retained novel structures remained. The file `reinvent_generated_all.csv` contains that retained set, not the raw 1,200 rows. The nearest-neighbor Morgan similarity and Murcko scaffold comparison below therefore describe these 382 retained structures against the full representative screen pool.

Comparison used 382 retained structures against 1041623 standardized representatives using Morgan radius 2 fingerprints of 2048 bits (chirality excluded) and maximum Tanimoto similarity. Mean / median / 10th–90th percentile maximum similarity: 0.801 / 0.799 / 0.702–1.000. Exact canonical-structure overlap with the representative pool: 0; retained structures new to that pool: 382. The 1.000 upper tail can include stereochemical variants because chirality is excluded from the fingerprint.

The retained structures contain 103 unique Murcko scaffold categories (including the acyclic category); 84 are absent from the representative pool (81.6%). The full metric row, including all 1,200 → 1,193 → 842 → 382 stage counts, is in `experiment/reinvent_chemical_space_summary.csv`; the English visualization is `experiment/reinvent_chemical_space.png`.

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
