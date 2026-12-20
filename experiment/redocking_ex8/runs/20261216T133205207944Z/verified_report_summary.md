# Verified NR1H4 Virtual-Screening Summary

Run `20261216T133205207944Z`: GNINA v1.3.3, CPU, exhaustiveness 8, 5 poses, CNN rescore; no pose cache was read.

## Funnel Counts

Main branch: 3,708,102 → 3,412,256 → 3,408,925 → 3,208,524 → 2,517,346 → 1,041,623 → 166,202 → 10,458 → 289 → 200.
QSAR-to-ADMET selection: predicted-pEC50 top 10,000 + acyclic quota 500 - 42 overlaps = 10,458. The 200 docking set is the top priority-score subset of 289 ADMET passers (34 cyclic, 166 acyclic).

REINVENT separate parent-analog branch: 1,200 → 1,193 → 842 → 382 → 200 → 68 → 30.
Counts represent generated, valid, unique, novel/quality-filtered, activity-ranked, ADMET-passing, and docked structures, respectively.

## QSAR Evaluation

Scaffold split: train 2,215; test 722; held-out scaffolds 240; scaffold overlap 0. JN3 is only the co-crystal redocking control (historical RMSD 1.58 Å); it is in the QSAR training set and is not an independent QSAR validation compound.
Regression metrics are used for model comparison. F1 is omitted because classification thresholds/heads differ across model rows.

| Model | MAE | RMSE | R2 |
| --- | ---: | ---: | ---: |
| Morgan2048+RDKit6+LightGBM | 0.4935 | 0.6643 | 0.6606 |
| ChemBERTa+RDKit6+LightGBM | 0.6004 | 0.8020 | 0.5053 |
| Expanded LightGBM | 0.5073 | 0.6916 | 0.6321 |
| Optuna Tree Ensemble | 0.5243 | 0.7151 | 0.6067 |
| Fine-tuned ChemBERTa | 0.6988 | 0.9057 | 0.3692 |
| Final Hybrid Ensemble (B+C) | 0.5818 | 0.7798 | 0.5323 |

## ADMET-AI

The 104 output columns are 52 predicted physicochemical/ADMET properties plus 52 DrugBank-approved-drug percentile columns. Seven raw prediction columns were used sequentially: DILI <0.50; hERG <0.50; AMES <0.50; ClinTox <0.50; HIA_Hou ≥0.70; Bioavailability_Ma ≥0.35; CYP3A4_Veith <0.70. These are project screening cutoffs, not clinical safety limits.

## Stereo Exclusion QC

Of the selected main 200, 58 were excluded and 142 were eligible. Of the REINVENT 30, 8 were excluded and 22 were eligible. Exclusion covers unresolved InChI layers and RDKit unspecified potential stereo elements; exact full InChIKey preservation cannot be guaranteed for a single stereospecified 3D conformer.

Main excluded IDs and QC reasons: CHEMBL451633 (unassigned potential CIP atom(s) 8; unspecified potential stereo: Atom_Tetrahedral@8); 1116765 (unassigned potential CIP atom(s) 7; unspecified potential stereo: Atom_Tetrahedral@7); CHEMBL466399 (unassigned potential CIP atom(s) 9; unspecified potential stereo: Atom_Tetrahedral@9); 624904 (unassigned potential CIP atom(s) 6; unspecified potential stereo: Atom_Tetrahedral@6); 142376 (InChI unresolved stereo layer; unspecified potential stereo: Atom_Tetrahedral@33,Atom_Tetrahedral@36); CHEMBL486572 (unassigned potential CIP atom(s) 1; unspecified potential stereo: Atom_Tetrahedral@1); CHEMBL1496609|4342834 (unspecified potential stereo: Atom_Tetrahedral@8,Atom_Tetrahedral@10,Atom_Tetrahedral@12,Atom_Tetrahedral@14); 614516 (unassigned potential CIP atom(s) 8; unspecified potential stereo: Atom_Tetrahedral@8); 630508 (InChI unresolved stereo layer; unassigned potential CIP atom(s) 10,11,16; unspecified potential stereo: Atom_Tetrahedral@10,Atom_Tetrahedral@11,Atom_Tetrahedral@16); CHEMBL3186967 (unassigned potential CIP atom(s) 5; unspecified potential stereo: Atom_Tetrahedral@5); CHEMBL1222739 (InChI unresolved stereo layer; unspecified potential stereo: Atom_Tetrahedral@12,Atom_Tetrahedral@14,Atom_Tetrahedral@16,Atom_Tetrahedral@18); CHEMBL479622 (unassigned potential CIP atom(s) 1; unspecified potential stereo: Atom_Tetrahedral@1); CHEMBL480798 (unassigned potential CIP atom(s) 8; unspecified potential stereo: Atom_Tetrahedral@8); CHEMBL468903 (unassigned potential CIP atom(s) 1; unspecified potential stereo: Atom_Tetrahedral@1); CHEMBL5081091 (unspecified potential stereo: Atom_Tetrahedral@9,Atom_Tetrahedral@11,Atom_Tetrahedral@13,Atom_Tetrahedral@15); CHEMBL3185956 (unassigned potential CIP atom(s) 7; unspecified potential stereo: Atom_Tetrahedral@7); 1113867 (unassigned potential CIP atom(s) 4; unspecified potential stereo: Atom_Tetrahedral@4); CHEMBL3553272|CHEMBL3499999 (unassigned potential CIP atom(s) 6; unspecified potential stereo: Atom_Tetrahedral@6); CHEMBL1998347 (unassigned potential CIP atom(s) 7; unspecified potential stereo: Atom_Tetrahedral@7); 611565 (unassigned potential CIP atom(s) 9; unspecified potential stereo: Atom_Tetrahedral@9); CHEMBL4127113 (unassigned potential CIP atom(s) 12,17; unspecified potential stereo: Atom_Tetrahedral@12,Atom_Tetrahedral@17); 584997 (InChI unresolved stereo layer; unassigned potential CIP atom(s) 11; unspecified potential stereo: Atom_Tetrahedral@11); CHEMBL3185164 (unassigned potential CIP atom(s) 2; unspecified potential stereo: Atom_Tetrahedral@2); 1113547 (unassigned potential CIP atom(s) 3; unspecified potential stereo: Atom_Tetrahedral@3); 589155 (unassigned potential CIP atom(s) 6; unspecified potential stereo: Atom_Tetrahedral@6); CHEMBL3501500|CHEMBL3555931 (unassigned potential CIP atom(s) 14; unspecified potential stereo: Atom_Tetrahedral@14); 578848 (InChI unresolved stereo layer; unassigned potential CIP atom(s) 10; unspecified potential stereo: Atom_Tetrahedral@10); CHEMBL2086992 (unassigned potential CIP atom(s) 2; unspecified potential stereo: Atom_Tetrahedral@2); 609350 (unassigned potential CIP atom(s) 3; unspecified potential stereo: Atom_Tetrahedral@3); CHEMBL2086997 (unassigned potential CIP atom(s) 2; unspecified potential stereo: Atom_Tetrahedral@2); CHEMBL1828922 (unassigned potential CIP atom(s) 12; unspecified potential stereo: Atom_Tetrahedral@12); CHEMBL3188283 (unassigned potential CIP atom(s) 6; unspecified potential stereo: Atom_Tetrahedral@6); 704227 (unassigned potential CIP atom(s) 8; unspecified potential stereo: Atom_Tetrahedral@8); CHEMBL4558913 (unspecified potential stereo: Bond_Double@4); 278852 (unassigned potential CIP atom(s) 5; unspecified potential stereo: Atom_Tetrahedral@5,Bond_Double@2); 64567 (unassigned potential CIP atom(s) 2,10; unspecified potential stereo: Atom_Tetrahedral@2,Atom_Tetrahedral@10); 1116368 (unassigned potential CIP atom(s) 5; unspecified potential stereo: Atom_Tetrahedral@5); CHEMBL1871010 (unassigned potential CIP atom(s) 7; unspecified potential stereo: Atom_Tetrahedral@7); CHEMBL1880924 (unassigned potential CIP atom(s) 4; unspecified potential stereo: Atom_Tetrahedral@4); 665055 (unassigned potential CIP atom(s) 2; unspecified potential stereo: Atom_Tetrahedral@2,Bond_Double@6); CHEMBL544822|CHEMBL1193420 (unassigned potential CIP atom(s) 5; unspecified potential stereo: Atom_Tetrahedral@5); CHEMBL3183434 (unassigned potential CIP atom(s) 8; unspecified potential stereo: Atom_Tetrahedral@8); CHEMBL309239 (unassigned potential CIP atom(s) 8; unspecified potential stereo: Atom_Tetrahedral@8); CHEMBL3185717 (unassigned potential CIP atom(s) 4; unspecified potential stereo: Atom_Tetrahedral@4); 614507 (unassigned potential CIP atom(s) 10; unspecified potential stereo: Atom_Tetrahedral@10); CHEMBL2086998 (unassigned potential CIP atom(s) 4; unspecified potential stereo: Atom_Tetrahedral@4); 1107021 (unassigned potential CIP atom(s) 5; unspecified potential stereo: Atom_Tetrahedral@5); CHEMBL3187600 (unspecified potential stereo: Bond_Double@1,Bond_Double@3); 624701 (unassigned potential CIP atom(s) 3; unspecified potential stereo: Atom_Tetrahedral@3); 99404 (unassigned potential CIP atom(s) 7; unspecified potential stereo: Atom_Tetrahedral@7); CHEMBL3183335|121624 (unassigned potential CIP atom(s) 10; unspecified potential stereo: Atom_Tetrahedral@10); 1032781 (unspecified potential stereo: Bond_Double@6); CHEMBL3492440 (unassigned potential CIP atom(s) 6; unspecified potential stereo: Atom_Tetrahedral@6); 295176 (unassigned potential CIP atom(s) 6; unspecified potential stereo: Atom_Tetrahedral@6); 36898 (unassigned potential CIP atom(s) 4; unspecified potential stereo: Atom_Tetrahedral@4); CHEMBL97495 (unassigned potential CIP atom(s) 7; unspecified potential stereo: Atom_Tetrahedral@7); 555142 (unassigned potential CIP atom(s) 3; unspecified potential stereo: Atom_Tetrahedral@3); CHEMBL1869371 (unassigned potential CIP atom(s) 4; unspecified potential stereo: Atom_Tetrahedral@4)

REINVENT excluded IDs and QC reasons: REINVENT_009 (InChI unresolved stereo layer; unspecified potential stereo: Atom_Tetrahedral@34,Atom_Tetrahedral@37); REINVENT_005 (InChI unresolved stereo layer; unassigned potential CIP atom(s) 34; unspecified potential stereo: Atom_Tetrahedral@34); REINVENT_002 (InChI unresolved stereo layer; unspecified potential stereo: Atom_Tetrahedral@33,Atom_Tetrahedral@36); REINVENT_004 (InChI unresolved stereo layer; unspecified potential stereo: Atom_Tetrahedral@33,Atom_Tetrahedral@36); REINVENT_001 (InChI unresolved stereo layer; unspecified potential stereo: Atom_Tetrahedral@33,Atom_Tetrahedral@36); REINVENT_019 (InChI unresolved stereo layer; unassigned potential CIP atom(s) 28; unspecified potential stereo: Atom_Tetrahedral@28); REINVENT_021 (InChI unresolved stereo layer; unassigned potential CIP atom(s) 33; unspecified potential stereo: Atom_Tetrahedral@33); REINVENT_029 (InChI unresolved stereo layer; unassigned potential CIP atom(s) 10,11,16; unspecified potential stereo: Atom_Tetrahedral@10,Atom_Tetrahedral@11,Atom_Tetrahedral@16)

## New GNINA ex8 Results

Stereo-safe prepared ligands: 164/164. GNINA completed main 142/142 and REINVENT 22/22. Pose identity/stereo failures: 0. Every emitted mode in each successful SDF was coordinate-checked and the verified SDF was checked again for the source full InChIKey. Only fully verified candidates receive a new rank; see `pose_stereo_validation.csv` and per-ligand logs.
Composite score is within-set: 0.40 × predicted-pEC50 percentile + 0.20 × inverse DILI percentile + 0.40 × inverse GNINA minimized-affinity percentile. It is a heuristic rank, not a probability, free energy, or agonist efficacy.

### New Main-Branch Top 10

| ID | redocking_rank | pred_pec50 | DILI | redocking_vina_affinity_kcal_mol | redocking_composite_score |
| --- | --- | --- | --- | --- | --- |
| 105764 | 1 | 6.7139 | 0.0574 | -10.9171 | 0.9423 |
| 191285 | 2 | 6.8174 | 0.1108 | -12.9098 | 0.9310 |
| 715568 | 3 | 6.6340 | 0.0752 | -11.9949 | 0.9155 |
| 751142 | 4 | 6.7263 | 0.1322 | -11.8509 | 0.8817 |
| 322709 | 5 | 6.5480 | 0.0177 | -8.6748 | 0.8732 |
| 923012 | 6 | 6.7263 | 0.1359 | -10.6770 | 0.8690 |
| CHEMBL1985226 | 7 | 6.7525 | 0.1584 | -8.3170 | 0.8437 |
| 1113935 | 8 | 7.0627 | 0.1118 | -6.4845 | 0.8394 |
| 951466 | 9 | 6.7388 | 0.2118 | -8.0761 | 0.7930 |
| CHEMBL3442871 | 10 | 6.5898 | 0.1876 | -9.0899 | 0.7732 |

### New REINVENT-Branch Top 10

| candidate_ID | redocking_rank | pred_pec50 | DILI | redocking_vina_affinity_kcal_mol | redocking_composite_score |
| --- | --- | --- | --- | --- | --- |
| REINVENT_013 | 1 | 6.9630 | 0.0657 | -13.0504 | 0.9818 |
| REINVENT_016 | 2 | 6.8202 | 0.1702 | -12.3690 | 0.8000 |
| REINVENT_012 | 3 | 6.6990 | 0.0877 | -12.6112 | 0.7727 |
| REINVENT_014 | 4 | 6.8202 | 0.1914 | -12.1385 | 0.7545 |
| REINVENT_003 | 5 | 6.8964 | 0.1323 | -11.7304 | 0.7182 |
| REINVENT_017 | 6 | 6.7118 | 0.1147 | -12.0887 | 0.7091 |
| REINVENT_008 | 7 | 6.8202 | 0.1702 | -11.7466 | 0.7000 |
| REINVENT_010 | 8 | 6.7610 | 0.0503 | -11.5789 | 0.6636 |
| REINVENT_011 | 9 | 6.7221 | 0.0747 | -11.6367 | 0.6455 |
| REINVENT_020 | 10 | 6.6776 | 0.1197 | -11.8802 | 0.6273 |

Compare old/new ranks in `ranking_comparison_main.csv` and `ranking_comparison_reinvent.csv`. Raw poses and source-stereo-verified coordinate-mapped poses are kept separately in `poses_raw/` and `poses_verified/`.
