---
name: fxr-mash-virtual-screening-report
description: NR1H4/FXR 가상 스크리닝 및 REINVENT 산출물을 바탕으로 20페이지 이내 한국어 학술 보고서 DOCX(report/report.docx)를 생성한다.
---

# FXR–MASH 가상 스크리닝 보고서 생성 지침

이 지침은 보고서 생성 스크립트를 작성·실행하기 위한 **내부 실행 규칙**이다.
**중요:** 지침 문장, 작업 안내문, 메모성 문구(`— 본문 기술`, `본문 참조`, `공인교`, `목표 5개`, `OK`), 그리고 **`자체 점검 결과` 섹션은 최종 DOCX 본문·표·캡션·각주 어디에도 절대 포함하지 않는다.** 자체 점검 결과는 실행 완료 후 터미널/채팅으로만 출력한다.

---

## 1. 결과물 및 실행 규칙

1. **스크립트 새로 작성 및 실행:** 기존 `experiment/build_report.py`나 이전 `report/report.docx`가 있으면 재사용하지 말고, 이 지침에 맞춰 처음부터 새로 작성해 직접 실행한다.
2. **출력 경로:** 최종 파일은 **`report/report.docx` 1부만** 저장한다. 스크립트·로그·임시 파일은 `report/`에 두지 않는다.
3. **글꼴 및 분량:** 한국어 본문(`맑은 고딕`, **11 pt 고정**, 필요한 전문 용어·약어·단위 영문 병기), **최대 20페이지 이내**. 표·캡션만 `8.5–9 pt`로 구성한다.
4. **원본 보존:** `data/` 원본 입력, 기존 분석·도킹·생성 스크립트, 완료된 계산 결과는 읽기 전용으로 유지한다.
5. **오류 보고:** `python-docx` 미설치나 실행 오류가 발생하면 성공으로 보고하지 않고 정확한 에러 메시지만 보고한다.
6. **중단 없는 완결 실행:** 실행 중 경미한 해석 차이가 생겨도 사용자에게 되묻지 말고, 이 지침을 우선해 최종 `report/report.docx` 생성까지 완료한다.
7. **실행 환경 권장 설정:** 이 스킬은 `solar-pro-4` 모델, **`reasoning_effort: high`** 설정을 기준으로 작성한다. (단, 이 LLM 모델명과 추론 레벨 설정은 최종 `report/report.docx` 본문·표·각주에 적지 않는다.)

---

## 2. 레이아웃 · 표 · 이미지 배치 규칙

1. **1페이지 구성:** 첫 페이지에 `Executive Summary` 표(`9 pt`, **4행 각 1–2줄 / 60–80자 이내**, 셀 상하 여백 축소)와 `fig_project_pipeline_overview.png`(가로폭 `85%` 이내, 최대 높이 `3.3 inch`)를 함께 배치하고, 직후에만 페이지 나눔을 1회 넣는다.
2. **자연스러운 흐름:** 이후 섹션 제목이나 본문에는 강제 페이지 나눔(`page_break_before=True`)을 넣지 않는다.
3. **표 설계 (데이터 표 총 5개 고정, 중복 표·중복 제목 금지):**
   - 표 글자 크기는 `8.5–9 pt`로 통일하고, 셀 내용은 명사형·핵심 키워드(최대 2줄)로 간결하게 작성한다.
   - **표 제목(캡션)은 표 아래 1회만 작성**한다(표 위와 아래에 중복 작성하지 않는다).
   - 빈 칸(`—`)이 연속으로 생기는 행은 표에 넣지 말고 본문 문장으로 뺀다.
   - 모든 표에 `cantSplit`(행 분리 금지)과 `tblHeader`(머리글 반복)를 적용한다.
   - `CHEMBL1496609|4342834`처럼 파이프 문자(`|`)를 포함한 ID는 파이썬 리스트 원소로 분리 매핑하고, 생성 후 모든 표의 행별 열 개수가 헤더와 일치하는지 `assert`로 검증한다.
4. **이미지 배치:**
   - 단일 이미지는 원본 비율을 유지하면서 **최대 높이 `3.0–3.2 inch`** 이내로 맞춘다.
   - 보조 그림이나 분포 비교 그림은 테두리 없는 `1×2` 표에 나란히 배치해 빈 공간을 줄인다.
   - 테두리 없는 `1×2` 이미지 배치용 표는 데이터 표 개수(`5개`) 산정에서 제외한다.
   - 그림 문단에 `keep_with_next=True`를 적용해 캡션과 분리되지 않게 한다.
   - 그림 번호는 1페이지 전체 흐름도를 포함해 **`그림 1`~`그림 13`으로 순차 부여**하고, 본문 참조와 캡션 번호를 100% 일치시킨다.

---

## 3. 문체 · 맞춤법 · 표현 원칙

1. **문체:** 모든 본문 문장은 해라체(`~했다.`, `~이었다.`, `~이다.`)로 통일한다. 한 문장은 2줄(약 80자 내외) 이내로 간결하게 쓰고, 능동형 서술을 우선한다.
2. **어휘:** 강조 부사(`매우`, `상당히`, `획기적으로`, `압도적으로`)와 과장 표현(`최적의`, `가장 유망한`, `입증`, `완벽한`, `100% 신규`)을 쓰지 않는다. 수치와 관찰 결과를 바탕으로 `정의된 휴리스틱 점수 규칙 기준 1위`, `예측치 기준 유리`, `관찰되었다`, `시사한다`, `부합한다`로 담백하게 기술한다. `점수 리더이나` 같은 어색한 표현 대신 `연관 점수가 더 높으나`처럼 쓴다.
3. **영문 병기:** 처음 등장할 때만 `담즙산(bile acid)`처럼 병기하고, 이후에는 한국어 또는 약어(`FXR`, `DILI`, `RMSD`, `pK`) 하나로 통일한다.
4. **범위 안내:** 예측치의 해석 범위는 1페이지 `Executive Summary` 마지막 행(`말할 수 있는 범위`) 1줄과 `JN3 재도킹` 설명 1문장으로만 간결하게 제시한다.
5. **출처 표기:** 본문·표·캡션에는 로컬 파일명이나 폴더 경로(`.csv`, `.json`, `.py`, `.uri`, `ZINC-downloader-2D-smi.uri`, `data/`, `experiment/`, `report_alignment/`)를 쓰지 않고 `ZINC 병합 파일`, `프로젝트 계산 결과`, 공개 DB 및 공식 URL만 기재한다. 출처 URL에는 조회 날짜를 붙이지 않는다.
6. **절대 혼동 금지 용어 및 맞춤법·오타·모순 검수:**
   - **FXR 명칭:** 반드시 `FXR(파네소이드 X 수용체, NR1H4)`로 표기한다. **`Takeda G 단백질 결합 수용체 5(TGR5/GPBAR1)`와 혼동하거나 병기하지 않는다.**
   - **비교 표적명:** `THRB`를 **`THRA`로 오기재하지 않는다.** Open Targets 점수 1위는 **`PPARA(0.401)` 단일**이므로 `점수 1위(THRA·PPARA)` 대신 `점수 상위 표적(PPARA·THRB)` 또는 `점수 1위(PPARA)`로 쓴다.
   - **결정 리간드 표기:** `JN3`는 `CDCA`의 PDB 리간드 코드이므로 `CDCA+JN3`처럼 쓰지 말고 본문·표 1·표 4 모두 **`CDCA(JN3)`**로 통일한다.
   - **오타 금지:** `선별`(오타 `선적` 금지), `작동제`(오타 `작전제` 금지), `리간드 효율과`(오타 `효율와` 금지), `도킹 점수는`(오타 `점스는` 금지), `CNNscore`(오타 `CnetScore` 금지), `실험 검증 전의 예측치`(오타 `공인교 없는` 금지)만 사용한다.
   - **ZINC 헤더 설명 통일(표 3):** `4줄 반복 헤더`와 `3건 초과 집계(3,708,105 → 3,708,102)` 사이에 모순이 없도록 **`4줄 반복 헤더 중 데이터 행으로 오인된 3건`**으로 명확히 기술한다.
   - `그림 12`(`fig6_reinvent_generation.png`)가 실제 삽입되어 있으므로 "그림 12가 포함되지 않았다" 같은 모순 문장을 절대 쓰지 않는다.
   - `그림 13`(`reinvent_chemical_space.png`)은 히스토그램이므로 캡션에 `분포 곡선` 대신 `막대 분포`로 표기한다.

---

## 4. 실제 폴더 산출물 교차 검증 및 핵심 기준

보고서의 수치는 `experiment/validation_summary.json`과 저장된 산출물(`experiment/report_alignment/*_corrected.csv` 등)을 대조한다. 비율은 JSON의 정수 분자·분모로 계산한다. JSON 생성 기준은 `experiment/build_validation_summary.py`에 기록되어 있다.

### GitHub 클론에서의 데이터 검증

| GitHub에서 제외된 원본 | 로컬 크기 | 데이터 행 수 | 검증 항목 |
|---|---:|---:|---|
| `experiment/selected_representatives.csv` | 233,316,015 bytes | 1,041,623 | 고유 InChIKey, Track별 행 수, Track A 고유 scaffold ID 770,422개, Track B 고유 cluster ID 12,093개, REINVENT 비교 분모 |
| `data/merged_clean_pool.csv` | 586,523,966 bytes | 2,517,346 | 정제 풀 행 수와 고유 InChIKey 수 |

정확한 행 수, 컬럼명, 파일 크기 및 계산 결과는 `experiment/validation_summary.json`에 둔다. JSON에는 ADMET 7개 조건의 통과 수와 Track별 수(289개 중 Track B 249개), 도킹 후보 수와 Track별 수(200개 중 Track B 166개), 표 2 rank 8의 CNNaffinity 정밀 값, REINVENT 화학 공간 통계 및 68/382 통과율을 기록한다. REINVENT의 유사도 및 scaffold 통계는 전체 대표 풀 비교 산출물 `experiment/reinvent_chemical_space_summary.csv`의 원래 정밀도를 보존한다.

ChEMBL·COCONUT·ZINC 원본과 SQLite 체크포인트도 GitHub에서 제외되지만, 이 보고서의 수치 검증은 원본 입력을 직접 읽지 않는다. 집계 검증값은 추적 가능한 저장 산출물에 있다. 원본 파일이 있는 환경에서는 `python experiment/build_validation_summary.py`로 JSON을 다시 계산할 수 있다. 원본이 없는 클론 환경에서는 JSON과 저장 산출물로 같은 항목을 대조한다.

1. **초기 풀 및 대표 선발:**
   - 실제 통합 입력: **`3,708,102`건** (`ChEMBL 37` `2,897,819` + `COCONUT` `738,793` + `ZINC20` `71,490`)
   - 중복 제거 `3,412,256` → 양성 대조군 분리 `3,408,925` → PAINS 통과 `3,208,524` → 최종 정제 풀 `2,517,346`
   - Track A(고리형): Bemis–Murcko 골격 대표 `1,023,406`개
   - Track B(비고리형): `RDKit LeaderPicker.LazyBitVectorPick`(Morgan radius 2, 2048-bit, **distance threshold 0.4**, 클러스터당 **최대 2개**) → `18,217`개 (합계 `1,041,623`개)
2. **표적 선정 및 임상 맥락:**
   - Open Targets 점수: `NR1H4` `0.331858`, `THRB` `0.359242`, `PPARA` `0.401240`
   - `PDB 6HL1`: 해상도 `1.599 Å`, 인간 FXR 리간드 결합 도메인(전장 단백질 아님), `CDCA(JN3)` + `NCoA-2` 공동활성자 펩타이드 포함, 도킹 포켓 중심 좌표 `(11.313, -14.166, 12.479) Å`, 박스 `20 × 20 × 20 Å`
   - 임상 맥락: `obeticholic acid`(FXR 작용제)는 MASH 임상에서 항섬유화 가능성을 보였으나 MASH 적응증은 승인되지 않았다. 현재 승인 약물인 `resmetirom`(THR-β 작용제)과 `semaglutide`(GLP-1 수용체 작용제)는 대사·간지방 축을 겨냥하는 다른 기전의 치료제이므로, 담즙산 신호·섬유화 축(FXR)을 표적으로 하는 소분자 작용제는 보완적 탐색 공간이다.
3. **활성 예측 모델 (scaffold 80/20 분할, seed 42, 학습 2,215 · 테스트 722 · 골격 240 · 겹침 0):**
   - 주 선별 기본 모델: Morgan 2048 + RDKit 6개 물성 LightGBM (`MAE 0.4935`, `R² 0.6606`, `ROC-AUC 0.8745`, `PR-AUC 0.9607`, `F1 0.9018`)
   - 비교 모델 5종: ChemBERTa+RDKit6 LightGBM (`0.6004`, `0.5053`), 확장 LightGBM (`0.5073`, `0.6321`), Optuna 트리 앙상블 (`0.5243`, `0.6067`), 미세조정 ChemBERTa (`0.6988`, `0.3692`), 하이브리드 앙상블 (`0.5818`, `0.5323`)
   - 대표 `1,041,623`개 점수화 → 예측 pEC50 ≥ 6: `166,202`개 → ADMET 입력 `10,458`개 (Track A `9,958`, Track B `500`)
4. **ADMET-AI 2.0.1 필터 (모집단 구분 엄수):**
   - 7개 필터 기준: `DILI < 0.50`, `hERG < 0.50`, `AMES < 0.50`, `ClinTox < 0.50`, `HIA_Hou ≥ 0.70`, `Bioavailability_Ma ≥ 0.35`, `CYP3A4_Veith < 0.70`
   - `Solubility`·`logP`는 필터가 아닌 후보 비교·해석용 물성으로 활용한다.
   - 통과 흐름: 입력 `10,458` → DILI `1,594` → 전신 독성 `310` → 경구 흡수 `289` → CYP3A4 `289` (**`ADMET 7필터 통과 풀 289개 중 Track B 249개, 약 86.2%`**) → 도킹 선발 `200` (**`Track A 34개, Track B 166개, 83.0%`**). **`도킹 선발 200개 중 249/289`처럼 분모를 섞어 쓰지 않는다.**
5. **GNINA 도킹(`v1.3.3`) 및 순위:**
   - `CHEMBL2229479`는 `ETKDGv3(enforceChirality=False)` 다중 seed 중 세 CIP 입체중심이 일치하는 `seed 17 conformer`로 복구해 **`200/200` 도킹 완료**.
   - 재도킹 `JN3` heavy-atom RMSD = **`1.5785 Å`** (`-12.4995 kcal/mol`, `CNNscore 0.9655`, `CNNaffinity 7.5935 pK`).
   - 점수 정의: `minimizedAffinity`(Vina, kcal/mol)는 낮을수록, `CNNaffinity`(pK)와 `CNNscore`(0–1 포즈 확률)는 높을수록 유리하다.
   - 최종 휴리스틱 순위식: `0.40 Activity percentile + 0.20 inverse DILI percentile + 0.40 inverse Vina affinity percentile` (`CNNscore` 미포함).
   - Track A(n=34) 평균 `-7.5647 kcal/mol`, Track B(n=166) 평균 `-5.0927 kcal/mol`.
6. **REINVENT 4 (Mol2Mol 샘플링):**
   - 생성 `1,200` → 유효 `1,193` → 고유 `842` → DB 대비 신규 고유 `841` → **QC 통과 `382`개**
   - 화학 공간 지표는 **QC 통과 `382`개 vs 대표 집합 `1,041,623`개** 기준이다.
   - Morgan(radius 2, 2048-bit, chirality 미포함) 최대 Tanimoto 중앙값 `0.799`, 평균 `0.801`, 10–90 백분위 `0.702–1.000`, exact canonical overlap `0`.
   - 신규 Murcko scaffold 비율: **고유 Murcko scaffold 범주 `103`개 중 `84`개 (`81.6%`)**.
   - ADMET 통과율: `68 / 382` (약 `17.8%`).

---

## 5. 핵심 서사 및 의사결정 논리

각 절은 단순 수치 나열 대신 **질문 → 데이터 근거 → 의사결정** 흐름이 드러나도록 본문 2–4문장으로 작성한다.

1. **표적 선정(`NR1H4/FXR`):** Open Targets 점수 1위 추종이 아니라 담즙산 신호·섬유화 축의 기전적 관련성과 `PDB 6HL1` X선 결정 구조의 적합성, 기존 승인 약물(`resmetirom`, `semaglutide`)과의 기전적 보완성을 근거로 선정했다.
2. **라이브러리 확장과 Track A/B 분리:** 고리형 중심으로 몰리는 Murcko 골격 편향을 줄이고 천연물·비고리형 다양성을 보존하기 위해 `COCONUT`·`ZINC20`을 통합하고 Track B(`LeaderPicker`)를 분리했다.
3. **모델 선정 논리 (성능 + 역할 + 자원 제약):**
   - **검증 성능:** 동일 골격 분할(겹침 0)에서 비교 모델 5종이 모두 기본 Morgan + RDKit6 LightGBM(`MAE 0.4935, R² 0.6606`)을 넘지 못해 기본 모델을 채택했다.
   - **단계별 역할:** 2D 활성 선별(`LightGBM`), 독성·흡수·대사 필터(`ADMET-AI 2.0.1`), 3D 포즈·점수 평가(`GNINA v1.3.3`), 화학 공간 확장(`REINVENT 4`)으로 역할을 분리했다.
   - **자원 최적화 배치:** CPU 중심 환경에서 대규모 대표 풀(104만 개)은 빠른 2D 모델로 거르고, 연산량이 큰 3D 도킹과 분자 생성은 상위 후보군에 집중하는 단계형 구조로 설계했다.
4. **ADMET 7개 필터 vs `Solubility·logP` 분리:** 간질환 맥락에서 독성·흡수·대사 7개 항목을 하드 필터로 적용하고, 물리화학적 특성은 과도한 조기 탈락을 피하기 위해 비교·해석 지표로 남겼다.
5. **2D ADMET vs 3D 도킹 역전 관찰:** 앞단 ADMET 통과 풀(`289`개)에서는 비고리형(Track B `249`개, 약 `86.2%`) 비중이 높았으나 도킹 상위권은 고리형(Track A)이 차지했다. 이는 2D 물성·독성의 유리함이 3D 결합부위 적합성으로 그대로 이어지지 않음을 보여주며, 표본 수 불균형(`Track A 34` vs `Track B 166`)과 선택 편향을 함께 해석한다.
6. **REINVENT 화학 공간 확장:** 기존 DB 탐색을 넘어 인접 신규 골격(고유 Murcko scaffold 범주 `103`개 중 `84`개, `81.6%`)을 탐색해 화학 공간을 확장했다.

---

## 6. 보고서 고정 순서 및 표 구성 (데이터 표 총 5개)

보고서는 아래 **정확히 9개 구성**만 순서대로 작성한다. **`통합 해석 및 한계`**, **`핵심 한계`**, **`자체 점검 결과`** 섹션은 절대 작성하지 않는다.

1. **[1페이지] `Executive Summary` 표** (**4행, 각 행 60–80자 이내 핵심 요약**)
   - `수행 내용` / `후보 수 및 핵심 결과` / `핵심 모델·점수 기준` / `말할 수 있는 범위`
   - 직후 `fig_project_pipeline_overview.png`(`그림 1`) 배치 → **페이지 나눔 1회**
2. **연구 질문, 임상 맥락 및 표적 선정 근거** + **`표 1. 표적 설정 근거`**
   - **정확히 3개 표적 행만 유지** (`NR1H4 (FXR)`, `THRB`, `PPARA`). `THRB`·`PPARA`의 `PDB 구조` 칸은 `미사용`으로 적고, `선정 근거` 칸에는 메모성 문구(`— 본문 기술`)를 쓰지 않는다. `CDCA(JN3)` 표기를 사용한다.
3. **다중 데이터베이스 정제 및 대표 선발** + `그림 2` + `그림 3`·`그림 4` (`1×2` 배치)
4. **활성 예측 모델 비교** + `그림 5` + `그림 6`·`그림 7` (`1×2` 배치)
5. **ADMET 선별** + `그림 8`
6. **GNINA 도킹, 순위 및 최종 후보 핵심 요약** + 본문 3줄 불릿(GNINA 점수 정의) + `그림 9` + `그림 10`·`그림 11` (`1×2` 배치) + **`표 2. 최종 후보 핵심 요약`** (상위 10개, 8열: `최종 순위 / ID / Track / 예측 pEC50 / DILI / Vina (kcal/mol) / CNNscore / CNNaffinity (pK)`) + **상위 1–3위 후보의 구조적 특징 설명(2–3문장: 고리형 골격 특성, `그림 11`의 결합 포켓 내 배치, `그림 12`의 부모–아날로그 치환기 변화)**
7. **REINVENT 화학 공간 확장** + `그림 12`·`그림 13` (`1×2` 배치)
8. **시행착오 및 문제 해결 (트러블슈팅)** + 짧은 도입 문장 1–2개 + **`표 3. 계획 대비 구현 및 예외 복구`** (4열: `사례 / 문제·현상 / 원인 / 해결 방식`, 셀당 2줄 이내 — ① `ZINC 병합 파일` 4줄 반복 헤더 중 데이터 행으로 오인된 3건 예외 처리 → `71,490`건 확정, ② `CHEMBL2229479` ETKDG 임베딩 미생성 → `ETKDGv3` `seed 17` 복구(`200/200`), ③ 비교 모델 5종 성능 저하 → 기본 LightGBM 채택, ④ `Butina` 계획 → 연산 규모 조율로 `RDKit LeaderPicker`(최대 2개) 전환)
9. **재현성 정보 및 출처** + **`표 4. 사용 모델·데이터베이스·저장소`** (5열: `역할 / 이름 / 공식 URL / 버전·설정 / 실행 여부`, 아래 12개 항목 전부 포함)

### 표 4 포함 12개 항목 및 공식 URL
- `ChEMBL 37`: `https://www.ebi.ac.uk/chembl/`
- `COCONUT`: `https://coconut.naturalproducts.net/`
- `ZINC20`: `https://zinc20.docking.org/`
- `Open Targets`: `https://platform.opentargets.org/`
- `RCSB PDB (6HL1)`: `https://www.rcsb.org/structure/6HL1`
- `RDKit` (`2026.03.6`): `https://www.rdkit.org/`
- `LightGBM` (`4.6.0`): `https://lightgbm.readthedocs.io/`
- `ChemBERTa` (`Transformers 5.22.1`): `https://huggingface.co/seyonec/ChemBERTa-zinc-base-v1`
- `ADMET-AI` (`2.0.1`): `https://admet.ai/`
- `GNINA` (`v1.3.3, Docker gnina/gnina:v1.3.3`): `https://gnina.github.io/gnina/`
- `REINVENT 4` (`Mol2Mol sampling`): `https://github.com/MolecularAI/Reinvent`
- `Open Babel` (`pH 7.4 PDBQT 준비`): `https://openbabel.org/`

### 출처와 근거 (공식 URL만 기재)
- `PDB 6HL1`: `https://www.rcsb.org/structure/6HL1`
- `Open Targets (NR1H4)`: `https://platform.opentargets.org/target/ENSG00000012504`
- `Open Targets (MASH)`: `https://platform.opentargets.org/disease/MONDO_0007027`
- `GNINA 점수 정의`: `https://gnina.github.io/gnina/rsc_workshop2021/`
- `FDA resmetirom`: `https://www.fda.gov/news-events/press-announcements/fda-approves-first-treatment-patients-liver-scarring-due-fatty-liver-disease`
- `FDA semaglutide (MASH)`: `https://www.fda.gov/drugs/news-events-human-drugs/fda-approves-treatment-serious-liver-disease-known-mash`

---

## 7. 그림 삽입 규칙 (`experiment/figures/` 13장, `그림 1`~`그림 13` 순차 부여)

아래 활성 그림 13장을 모두 삽입하며, `fig1_pipeline_flowchart.png`는 사용하지 않는다. **모든 캡션과 본문 참조는 실제 이미지 내용과 일치해야 한다.**

1. **그림 1** — `fig_project_pipeline_overview.png` (1페이지, 가로폭 85% 이내·최대 높이 `3.3 inch`)
2. **그림 2** — `fig1_filtering_funnel.png`
3. **그림 3** — `fig2_dataset_overview.png`
4. **그림 4** — `fig2_scaffold_highlight.png`
5. **그림 5** — `fig3_activity_distribution.png`
6. **그림 6** — `fig3b_model_comparison.png` — 실제 내용: 모델 간 `R²`·`ROC-AUC` 막대 비교 및 held-out 패리티 플롯
7. **그림 7** — `fig3c_ensemble_distribution.png`
8. **그림 8** — `fig4_admet_filtering.png`
9. **그림 9** — `fig5_docking_analysis.png` — 실제 내용: Track A/B별 Vina 친화도 분포 및 예측 pEC50 vs 3D 도킹 점수 산점도 (`CNNscore·CNNaffinity 비교`나 `결합 포켓 내 배치`로 오기재 금지)
10. **그림 10** — `fig5b_le_and_flex_docking.png` — 실제 내용: 리간드 효율(크기 편향) 및 강직/유연 도킹 비교
11. **그림 11** — `fig7_binding_pose.png` — 실제 내용: 6HL1 결합 포켓 내 상위 후보 결합 포즈
12. **그림 12** — `fig6_reinvent_generation.png` — 캡션: `상위 생성 후보 분포 및 부모·아날로그 2D 구조 비교`
13. **그림 13** — `reinvent_chemical_space.png` — 캡션: `REINVENT 화학 공간 — Morgan 최대 Tanimoto 막대 분포와 신규 Murcko 골격 비율(81.6%)`

---

## 8. 완료 전 자동 점검 (채팅으로만 보고, DOCX에 기록 금지)

스크립트 실행 후 생성된 `report/report.docx`를 파이썬으로 다시 열어 아래 항목을 **전수 점검**하고, 결과는 **채팅으로만 간결하게 보고**한다.

1. `report/report.docx` 생성 및 `report/` 내 단일 파일 유지 여부
2. 본문 `11 pt` 고정 여부
3. **명령문구·금지 문자열·오타 전수 검사 (`0건` 필수):**
   - 경로/파일명: `.csv`, `.json`, `.py`, `.uri`, `ZINC-downloader-2D-smi.uri`, `data/`, `experiment/`
   - 생물학/표적 오류: `Takeda G 단백질 결합 수용체 5`, `TGR5`, `THRA`, `CDCA+JN3`
   - 내부 지침/메모성 문구: `자체 점검 결과`, `본문 기술`, `통합 해석 및 한계`, `핵심 한계`, `목표 5개`, `포함되지 않았`
   - 오타/부적절 표현: `선적`, `작전제`, `효율와`, `점스는`, `CnetScore`, `공인교`, `점수 리더이나`
4. **데이터·표 구조 교차 검증:** JSON 및 저장 표와 수치 일치, 데이터 표 `5개`(`1×2` 이미지 배치용 표 제외), `표 1` 데이터 `3행`, `표 2` 8행(`CHEMBL1496609|4342834`) `CNNaffinity (pK)` 정확값 `6.7072558403` (표 표시값 `6.7073`)
5. **분모·비율 논리 검증:** `ADMET 7필터 통과 풀 289개 중 Track B 249개(86.2%)`, `도킹 선발 200개 중 Track B 166개(83.0%)`, `고유 Murcko scaffold 범주 103개 중 84개(81.6%)`, `REINVENT ADMET 통과율 68/382(17.8%)`
6. **맞춤법 검토:** 생성된 DOCX의 모든 문단과 표 셀 텍스트를 읽어 어색한 조사·오탈자·중복 단어가 없는지 확인
7. 그림 `13장` 전체 삽입 및 `그림 1`~`그림 13` 실제 내용–캡션–본문 참조 일치 여부, 1페이지(`Executive Summary` + 전체 흐름도) 배치 여부, PDF 렌더링 가능 시 `20페이지 이하` 확인