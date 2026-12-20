---
name: nr1h4-mash-screening-report
description: 인간 NR1H4(FXR, PDB 6HL1) 타겟 MASH 치료제 발굴을 위한 다중 DB 정제, 2D QSAR 활성 예측, ADMET-AI 필터링, GNINA 3D 도킹·LE/유연 측쇄 검증, REINVENT 4 분자 생성 결과를 취합·수치 검증하여 근거 중심의 학술 보고서(한국어, Word .docx)를 생성한다.
---

# NR1H4 MASH Virtual Screening Report

## Purpose and scope

Use this skill to assemble a Korean, evidence-centered research report about the NR1H4(FXR) virtual-screening and REINVENT 4 lead-optimization project. The final deliverables are a Markdown manuscript, a machine-run integrity checker, and a formatted Word document. Treat every existing file under `experiment/` and `data/` as read-only. Do not rerun experiments, recompute completed outputs, edit source tables, or replace source figures. Any corrected or newly derived display asset belongs under `report/assets/` and must cite the unmodified source files from `experiment/`.

## Required reasoning and scientific narrative

Do not write sections as lists of outcomes. In each scientific section, connect:

1. Why the target, structure, assay endpoint, threshold, or model was selected, with medicinal-chemistry or statistical reasoning.
2. The hypothesis and comparison performed, including the six-model ablation and the Track A/Track B split.
3. The result and the limit it exposed, including the 2D ADMET acyclic-track advantage versus the 3D docking cyclic-track advantage and the observed affinity/heavy-atom correlation `r = -0.594`.
4. The follow-up used to probe the limit, including LE/LLE correction and the seven local flexible-side-chain docking runs.

Explain that docking score differences are protocol-dependent predictions, not experimental binding free energies, measured potency, clinical efficacy, or proof of safety. Present causal interpretations such as conformational-entropy penalties as hypotheses consistent with the observed results, not as demonstrated mechanisms.

## Evidence, identifiers, and citations

- Identify human NR1H4 by UniProt `Q96RI1` and the ligand-binding-domain structure by PDB `6HL1`. State that the construct is not full-length protein. Identify the co-crystal ligand as `JN3`, chenodeoxycholic acid (`CDCA`). Cite the pocket center and box only from `experiment/pdb_pocket_info.json`.
- Name source libraries exactly: ChEMBL 37, COCONUT, and ZINC20. Explain that source attribution overlaps after deduplication and that source-specific valid-parse counts were not retained when absent from the source records.
- Identify candidate IDs and generated analog IDs exactly as stored, including `105764`, `142376`, `191285`, and `REINVENT_001`.
- Give software versions only when recorded in project artifacts. Cite official project/database/repository URLs in the software and data-source table. At minimum cover RDKit, LightGBM, ADMET-AI 2.0.1, GNINA v1.3.3, and REINVENT 4 v4.9.34. If a version or repository URL is not evidenced in local records or a verifiable official source, state it as unavailable rather than guessing.
- Put a source line under every table and figure, in the form `Source: experiment/<filename>`. For multi-file derivations, list every contributing file. For an image derived to correct a source-figure discrepancy, preserve the source image and state the corrected value and derivation in the caption/source line.
- Include source IDs and clickable links where they materially aid reproducibility. Cite the data record or official repository, not a search-result page.

## Required engineering history

Include one concise table titled “연구 재현성과 데이터 무결성을 위해 수행한 시도와 해결” with exactly these four project events. Keep each event to a few sentences and distinguish recorded fact from interpretation.

1. The strict Bemis-Murcko split used 2,215 training compounds and held out 240 scaffolds among 722 test compounds. Expanded 2,431-dimensional descriptors (MAE 0.507) and fine-tuned ChemBERTa (MAE 0.699) did not improve on the Morgan+RDKit LightGBM baseline (MAE 0.494, R2 0.661), so the baseline was retained for screening.
2. Default ETKDG embedding failed for cyclic candidate `CHEMBL2229479`; alternate seeds were checked against the original CIP stereochemistry, enabling the completed 200/200 GNINA docking set.
3. The observed docking affinity/heavy-atom correlation (`r = -0.594`) motivated LE/LLE analysis and seven local flexible-side-chain sensitivity runs. Describe the runs as local refinements from existing poses.
4. A State 1-9 pose-overlay visualization problem was resolved by using Pose 1 alone for `experiment/fig7_binding_pose.png`. Do not claim a specific software error unless a source artifact records it.

## Numerical and logical integrity gate

- Extract every reported numerical result from `experiment/*.csv` or `experiment/*.json`; use `experiment/attempt_log*.md` only to explain recorded methods and engineering history. A user prompt is not a numerical source of record.
- Never invent, infer as fact, or silently repair a missing number. If sources disagree, preserve the source files and report the discrepancy. Prefer the authoritative structured record for the narrative and create a corrected derivative figure under `report/assets/` only if needed; never overwrite the original figure.
- In this project, `counts.csv` records `clean_pool_after_all_filters = 2,517,346`. Do not use `2,493,636` as a project result unless a structured experiment CSV/JSON is later found to support it. `unique_structures_before_controls` source attributions sum to 3,493,636. Final representative source attributions sum to 1,052,781, which exceeds the unique combined total 1,041,623 by 11,158 because structures may be attributed to multiple databases. Explain this explicitly.
- Before building DOCX, run `report/check_report_integrity.py`. It must verify numerical evidence claims against their named source records, all required table/figure source lines, presence of every referenced image, and absence of unsupported efficacy/safety/free-energy claims. Any error blocks the build. Re-read the source artifacts and correct the manuscript or checker mappings; never alter experiment inputs to make a check pass.
- Record all discrepancies, failed tool calls, and fallback authoring methods in an append-only row in `experiment/attempt_log.md` after the report outputs are complete. Never rewrite prior log entries.

## Report structure

Create a complete report of about 20 pages, concise within that target, with these sections:

1. Four-row summary table at the top (objective, core methods, final results, implication), then a compact end-to-end result summary.
2. Background and rationale for target, structure, ligand, pocket, and two-track strategy.
3. Multi-database construction, deduplication, scaffold/cluster representative selection, and chemical-space analysis.
4. Activity data, strict scaffold split, six-model ablation, baseline selection, and candidate triage.
5. MASH-tailored ADMET-AI criteria, JN3 reference predictions, sequential pass counts, and docking-set selection.
6. GNINA redocking validation, track comparison, top candidates, size bias, LE/LLE, and flexible-side-chain sensitivity.
7. REINVENT 4 generation and filtering, lead `REINVENT_001`, structure-activity hypotheses, and Pose 1 binding-pose analysis.
8. Limitations, the four engineering events, and proposed in-vitro validation plan.
9. Reproducibility summary table covering software, versions, models, databases, identifiers, and official links.

Use all available project figures from `fig1` through `fig7`, including `fig3b` and `fig3c`, with real image embeds and captions. Include tables based on `counts.csv`, `activity_model_comparison_full.csv`, `counts_admet.csv` plus `jn3_admet_reference.csv`, `top_candidates_summary.csv` plus `flexible_docking_validation.csv`, and `counts_reinvent.csv` plus `reinvent_top_analogs.csv`. If a referenced source figure is missing, stop and report the missing path; do not fabricate a replacement pose or chart.

## Word document requirements

- Write Korean declarative prose ending naturally in `다` in the manuscript body.
- Set the body font to Malgun Gothic 11 pt and line spacing to 1.15.
- Place the four-row summary table first. Use shaded header rows, visible light borders, readable cell padding, and repeated table headers when a table spans pages.
- Insert each actual figure image (fig1, fig2, fig3, fig3b, fig3c, fig4, fig5, fig5b, fig6, fig7) with a figure caption and source line. Never use an empty placeholder in place of an image.
- Render the DOCX to page images, inspect every page for clipping, missing glyphs, broken tables, and image omissions, then rerender after any correction. Report the verified page count and image/table audit result.

## Solar Pro 4 authoring route

If an authorized Solar Pro 4 API client and credentials are available, use Solar Pro 4 only for prose synthesis from a bounded, source-indexed fact ledger. It must not receive or rewrite experiment files. If the API is unavailable or restricted, record that fact and author locally from the same fact ledger. Do not describe a local draft as Solar-generated.
