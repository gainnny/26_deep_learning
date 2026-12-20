# REINVENT4 신규 NR1H4 작동제 설계 실행 기록

## 실행 구성
- 공식 REINVENT4 4.9.34를 격리 Conda `reinvent4` 환경(Python 3.11.18, PyTorch 2.13.0 CPU)에서 실행했다. WSL 목록에는 Ubuntu가 없고 Docker Desktop만 등록돼 있어 Windows CPU를 사용했다.
- 공식 Zenodo record 20701824의 `pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior`를 사용했다. 크기 81,205,029 bytes, MD5 `97a16081c3b5897b9e900d2f448e0bf6`; PyTorch checkpoint의 모델 타입은 Mol2Mol이다.
- 부모 seed 105764, 142376, 191285 각각에 대해 multinomial sampling 400개(총 1,200개)를 요청했다. Prior가 randomized SMILES로 학습되지 않았다고 REINVENT가 경고해 입력 SMILES randomized 처리는 자동 비활성화됐다. 기본 sampling만 실행했고 RL/staged learning은 실행하지 않았다.

## 품질·신규성 및 3중 검증
- RDKit 유효성: 1,193/1,200 (99.42%); 고유 canonical SMILES: 842/1,193 valid (70.58%).
- 유효 고유 구조 중 기존 ChEMBL 및 1,041,623개 frozen 대표 풀의 InChIKey와 일치한 1개를 제외했다. PAINS 19개, SA score >4.5 229개, seed 최대 Morgan Tanimoto 0.4–0.85 범위 밖 211개도 제거했다. 최종 신규 구조 382개이며 retained novelty 382/382 (100%).
- 활성 예측 상위 200개를 ADMET-AI 2.0.1의 104개 지표로 예측했다. 7개 지정 기준 통과 68개(34.0%). 이 중 pEC50 상위 30개 GNINA v1.3.3, 14 CPU worker, exhaustiveness 8, CNN rescore로 도킹했고 30개 모두 결과를 얻었다.
- 기존 Morgan2048+RDKit6+LightGBM의 저장 가중치 파일을 찾지 못했다. 동일한 42번 seed, Bemis–Murcko group split 학습 fold 2,215개와 기록된 LightGBM 파라미터로 별도 재학습했다. 따라서 가중치 파일과 바이트 단위 동일한 재현은 아니다.

## 부모 대비 관찰 및 해석 한계
- 상위 신규물질은 부모 142376에서 pEC50 예측 6.655→6.793, GNINA −12.234→−13.066 kcal/mol로 더 유리한 점수를 보였고, DILI 예측은 0.068→0.087로 소폭 높아졌다. GNINA 점수는 기존 1위 부모 105764(−13.018)보다도 0.048 kcal/mol 더 음수다. 이 차이는 score상 미미하며 실험적 우월성을 뜻하지 않는다.
- 상위 유도체는 steroidal tetracyclic core와 ester–succinyl–amide tail을 유지하는 경향이 있고, 일부 상위 구조에서 A-ring 불포화 위치 또는 amide 꼬리의 cyclic/aryl 치환이 달라졌다. 이는 model/docking 결과에서 관찰된 SAR 가설일 뿐이며 실험 확인이 필요하다.
- 예측 활성은 작은 assay 데이터셋 외삽에 취약하고, ADMET 확률은 독성·약동학 실험값이 아니다. GNINA affinity/CNN은 자유에너지/효능 측정치가 아니며 receptor 유연성, 용매·물, protonation/tautomer, sampling 및 scoring 편향을 포함한다.

세부 수치: `counts_reinvent.csv`, `reinvent_generated_all.csv`, `reinvent_admet_predictions_top200.csv`, `reinvent_top_analogs.csv`, `fig6_reinvent_generation.png` 참조. 기존 `attempt_log.md`와 `modeling_rationale.json`은 보존했고, 이번 실행 기록은 별도 파일로 작성했다.

## 심화 검증: 리간드 효율 및 유연 측쇄 도킹 (2026-11-28)

- `docking_results_200.csv` 200개와 `reinvent_top_analogs.csv` 상위 30개에 대해 RDKit heavy atom count와 Crippen MolLogP를 재계산했다. 입력 affinity는 GNINA의 `vina_affinity_kcal_mol`(최소화 affinity)이며, LE = -affinity / heavy atom count, LLE = pred_pEC50 - MolLogP로 계산했다.
- LE ≥ 0.30 통과: 부모 후보 184/200, REINVENT 상위 30개 10/30. Heavy atom 수와 affinity의 상관계수 r=-0.594; 점수가 음수일수록 유리하므로 크기 편향 방향을 시사하는 상관관계다.
- 주요 비교: 105764 LE 0.325, LLE 2.905; REINVENT_001 LE 0.311, LLE 2.867; JN3 LE 0.446, LLE 결측. JN3에는 이 프로젝트 입력 자료의 pred_pEC50이 없어 LLE를 계산하지 않았다.
- 해석상 MW ≥500 및 LE <0.30은 큰 분자 크기에 비해 점수 효율이 낮은 후보로, MW ≤300 및 LE ≥0.30은 비교적 작은 크기에서 효율 기준을 만족한 후보로 표시했다. 전체 비교는 `deep_validation_summary.json`의 두 후보 목록을 참조한다. 이 컷오프는 이번 분석의 설명용 정의다.
- 유연 도킹은 JN3, 부모 105764/142376/191285, 생성 REINVENT_001/002/003에 GNINA v1.3.3 `--flexdist 3.5`를 적용했다. 기존 각 분자의 첫 rigid pose를 입력으로 하는 국소 탐색(`--local_only`, exhaustiveness 1, 1 mode)을 사용했다. rigid 대비 flexible 점수 차이는 `flexible_docking_validation.csv`에 저장했다.
- 단백질 원본의 MET A:328 alternate location A/B가 GNINA flex 파서에서 중복 잔기로 충돌했다. 유연 도킹 전용 receptor에서만 원자별 최고 점유율 위치를 선택해 별도로 준비했으며, 기존 rigid receptor와 완료 산출물은 수정하지 않았다.
- flexible 점수는 국소 포즈 및 측쇄 재배열의 scoring 변화이며 실험적 결합 자유에너지로 해석할 수 없다. constrained local search와 exhaustiveness 1은 빠른 유연성 민감도 검증이며, 포괄적인 수용체 conformational ensemble을 대체하지 않는다.
- 신규 산출물: `ligand_efficiency_analysis.csv`, `flexible_docking_validation.csv`, `fig5b_le_and_flex_docking.png`, `deep_validation_summary.json`.

## 심화 검증: 리간드 효율 및 유연 측쇄 도킹 (2026-11-28)

- `docking_results_200.csv` 200개와 `reinvent_top_analogs.csv` 상위 30개에 대해 RDKit heavy atom count와 Crippen MolLogP를 재계산했다. 입력 affinity는 GNINA의 `vina_affinity_kcal_mol`(최소화 affinity)이며, LE = -affinity / heavy atom count, LLE = pred_pEC50 - MolLogP로 계산했다.
- LE ≥ 0.30 통과: 부모 후보 184/200, REINVENT 상위 30개 10/30. Heavy atom 수와 affinity의 상관계수 r=-0.594; 점수가 음수일수록 유리하므로 크기 편향 방향을 시사하는 상관관계다.
- 주요 비교: 105764 LE 0.325, LLE 2.905; REINVENT_001 LE 0.311, LLE 2.867; JN3 LE 0.446, LLE 결측. JN3에는 이 프로젝트 입력 자료의 pred_pEC50이 없어 LLE를 계산하지 않았다.
- 해석상 MW ≥500 및 LE <0.30은 큰 분자 크기에 비해 점수 효율이 낮은 후보로, MW ≤300 및 LE ≥0.30은 비교적 작은 크기에서 효율 기준을 만족한 후보로 표시했다. 전체 비교는 `deep_validation_summary.json`의 두 후보 목록을 참조한다. 이 컷오프는 이번 분석의 설명용 정의다.
- 유연 도킹은 JN3, 부모 105764/142376/191285, 생성 REINVENT_001/002/003에 GNINA v1.3.3 `--flexdist 3.5`를 적용했다. 기존 각 분자의 첫 rigid pose를 입력으로 하는 국소 탐색(`--local_only`, exhaustiveness 1, 1 mode)을 사용했다. rigid 대비 flexible 점수 차이는 `flexible_docking_validation.csv`에 저장했다.
- 단백질 원본의 MET A:328 alternate location A/B가 GNINA flex 파서에서 중복 잔기로 충돌했다. 유연 도킹 전용 receptor에서만 원자별 최고 점유율 위치를 선택해 별도로 준비했으며, 기존 rigid receptor와 완료 산출물은 수정하지 않았다.
- flexible 점수는 국소 포즈 및 측쇄 재배열의 scoring 변화이며 실험적 결합 자유에너지로 해석할 수 없다. constrained local search와 exhaustiveness 1은 빠른 유연성 민감도 검증이며, 포괄적인 수용체 conformational ensemble을 대체하지 않는다.
- 신규 산출물: `ligand_efficiency_analysis.csv`, `flexible_docking_validation.csv`, `fig5b_le_and_flex_docking.png`, `deep_validation_summary.json`.


## Deep validation: ligand efficiency and flexible side-chain docking (2026-11-28)

- Recalculated RDKit heavy-atom count and Crippen MolLogP for 200 docking candidates and the 30 REINVENT analogs. The source column `vina_affinity_kcal_mol` is GNINA minimizedAffinity; LE = -affinity / heavy-atom count and LLE = predicted pEC50 - MolLogP.
- LE >= 0.30: 184/200 parent candidates and 10/30 REINVENT candidates. Heavy-atom count and affinity correlate at r=-0.594; since more negative scores are favorable, this is consistent with a size-related scoring trend.
- Key values: 105764 LE 0.325, LLE 2.905; REINVENT_001 LE 0.311, LLE 2.867; JN3 LE 0.446. JN3 LLE is missing because the provided project inputs contain no predicted pEC50 for JN3.
- For descriptive separation, MW >=500 and LE <0.30 marks large, low-efficiency compounds; MW <=300 and LE >=0.30 marks moderate-mass compounds meeting the efficiency threshold. Examples are listed in `deep_validation_summary.json`; these cutoffs are analysis labels, not universal lead criteria.
- GNINA v1.3.3 flexible docking used `--flexdist 3.5` for JN3, parents 105764/142376/191285, and REINVENT_001/002/003. Each run started from one existing rigid pose and used local search (`--local_only`, exhaustiveness 1, one mode). Rigid-to-flex score changes are in `flexible_docking_validation.csv`.
- The source receptor contains alternate-location A/B atoms for MET A:328, which the GNINA flex parser treats as duplicate residues. A separate receptor for flexible docking retained the highest-occupancy coordinate per atom. The existing rigid receptor and completed artifacts were left intact.
- All seven flexible scores were more favorable than their rigid references (delta -0.23 to -0.93 kcal/mol); 142376 showed the largest shift (-0.93 kcal/mol). This indicates sensitivity to side-chain relaxation under this local setup, not experimentally confirmed affinity gain.
- Flexible scores are local pose/side-chain rescoring shifts, not experimental binding free energies. This constrained local search is a sensitivity check and does not represent a receptor conformational ensemble.
- New artifacts: `ligand_efficiency_analysis.csv`, `flexible_docking_validation.csv`, `fig5b_le_and_flex_docking.png`, and `deep_validation_summary.json`.
