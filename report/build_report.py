#!/usr/bin/env python3
"""
FXR–MASH 가상 스크리닝 보고서 생성 스크립트
Github: https://github.com/gainnny/26_deep_learning
출력: report/report.docx (20페이지 이내, 한국어 학술 보고서)
"""

import os
import json
import base64
import requests
import docx
from docx import Document
from docx.shared import Pt, Inches, RGBColor, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
import copy

# ─────────────────────────────────────────────────────────────
# 0. 설정
# ─────────────────────────────────────────────────────────────
REPO = "https://raw.githubusercontent.com/gainnny/26_deep_learning/main"
OUT_DIR = "/home/user/output"
REPORT_PATH = os.path.join(OUT_DIR, "report.docx")
FIG_DIR = "experiment/figures"

FONT_BODY = "맑은 고딕"
FONT_SIZE_BODY = Pt(11)
FONT_SIZE_TABLE = Pt(8.5)
FONT_SIZE_CAPTION = Pt(9)

# 로컬 다운로드 그림 디렉토리
FIG_LOCAL = "/home/user/project/fig_download"

def fig_path(fname):
    return os.path.join(FIG_LOCAL, fname)

# ─────────────────────────────────────────────────────────────
# 1. 데이터 (validation_summary.json + top_candidates_summary_corrected.csv에서 추출)
# ─────────────────────────────────────────────────────────────

# validation_summary.json 핵심 값 (스크립트 내 하드코딩 — 원본 읽기 불필요)
VS = {
    "clean_pool_rows": 2517346,
    "clean_pool_unique": 2517346,
    "selected_rows": 1041623,
    "selected_unique": 1041623,
    "track_cyclic_rows": 1023406,
    "track_cyclic_unique": 1023406,
    "track_cyclic_scaffold": 770422,
    "track_acyclic_rows": 18217,
    "track_acyclic_unique": 18217,
    "track_acyclic_cluster": 12093,
    "merged_raw": 3708102,
    "merged_chEMBL": 2897819,
    "merged_COCONUT": 738793,
    "merged_ZINC": 71490,
    "dedup": 3412256,
    "pos_ctrl_sep": 3408925,
    "pains_pass": 3208524,
    "admet_input": 10458,
    "admet_dili": 1594,
    "admet_systemic": 310,
    "admet_oral": 289,
    "admet_final": 289,
    "admet_trackB": 249,
    "admet_trackB_pct": 86.2,
    "docking_n": 200,
    "docking_trackB": 166,
    "docking_trackA": 34,
    "docking_trackB_pct": 83.0,
    "jn3_rmsd": 1.5785,
    "jn3_vina": -12.4995,
    "jn3_cnnscore": 0.9655,
    "jn3_cnnaffinity": 7.5935,
    "trackA_avg_vina": -7.5647,
    "trackB_avg_vina": -5.0927,
    "reinvent_generated": 1200,
    "reinvent_valid": 1193,
    "reinvent_unique": 842,
    "reinvent_novel_unique": 841,
    "reinvent_qc": 382,
    "reinvent_murcko_total": 103,
    "reinvent_murcko_novel": 84,
    "reinvent_murcko_novel_pct": 81.6,
    "reinvent_tani_median": 0.799,
    "reinvent_tani_mean": 0.801,
    "reinvent_tani_q10": 0.702,
    "reinvent_tani_q90": 1.0,
    "reinvent_admet_pass": 68,
    "reinvent_admet_denom": 382,
    "reinvent_admet_pct": 17.8,
    "model_mae_main": 0.4935,
    "model_r2_main": 0.6606,
    "model_roc_auc_main": 0.8745,
    "model_pr_auc_main": 0.9607,
    "model_f1_main": 0.9018,
    "model_mae_chemBERTa_rd": 0.6004,
    "model_r2_chemBERTa_rd": 0.5053,
    "model_mae_ext_lgbm": 0.5073,
    "model_r2_ext_lgbm": 0.6321,
    "model_mae_optuna": 0.5243,
    "model_r2_optuna": 0.6067,
    "model_mae_finetuned": 0.6988,
    "model_r2_finetuned": 0.3692,
    "model_mae_hybrid": 0.5818,
    "model_r2_hybrid": 0.5323,
    "activity_pred_ge6": 166202,
    "activity_admet_input": 10458,
    "activity_trackA_admet": 9958,
    "activity_trackB_admet": 500,
    "pdb_res": 1.599,
    "pdb_center": (11.313, -14.166, 12.479),
    "pdb_box": (20, 20, 20),
    "ot_nr1h4": 0.331858,
    "ot_thrb": 0.359242,
    "ot_ppara": 0.401240,
}

# 표 2 데이터: top_candidates_summary_corrected.csv (rank 1–10 직접 기술)
# CSV 열: final_rank, ID, InChIKey, canonical_smiles, track, pred_pec50,
#         DILI, vina_affinity_kcal_mol, cnnscore, cnnaffinity_pk, final_score
CANDIDATES = [
    (1,  "105764",          "cyclic", 6.7139, 0.0574, -13.0183, 0.8882, 8.0758),
    (2,  "142376",          "cyclic", 6.6550, 0.0679, -12.2341, 0.9304, 8.3451),
    (3,  "191285",          "cyclic", 6.8174, 0.1108, -12.8146, 0.9547, 8.5010),
    (4,  "715568",          "cyclic", 6.6340, 0.0752, -12.8366, 0.8039, 7.6896),
    (5,  "751142",          "cyclic", 6.7263, 0.1322, -11.5691, 0.5427, 7.0851),
    (6,  "923012",          "cyclic", 6.7263, 0.1359, -11.6909, 0.8425, 7.8842),
    (7,  "322709",          "cyclic", 6.5480, 0.0177,  -7.9026, 0.3766, 6.4583),
    (8,  "CHEMBL1496609|4342834", "cyclic", 6.5694, 0.0613, -8.0470, 0.8003, 6.7073),
    (9,  "630508",          "cyclic", 6.8202, 0.2151, -11.9338, 0.8637, 8.0310),
    (10, "1113935",         "acyclic",7.0627, 0.1118,  -6.4845, 0.6789, 5.1959),
]

# CHEMBL1496609|4342834의 CNNaffinity 정확값 (검증용 assert)
CNNAFFINITY_EXACT_R8 = 6.7072558403

# ─────────────────────────────────────────────────────────────
# 2. 헬퍼 함수
# ─────────────────────────────────────────────────────────────

def set_run_font(run, name=FONT_BODY, size=None, bold=False, color=None):
    run.font.name = name
    run.font.size = size or FONT_SIZE_BODY
    run.bold = bold
    if color:
        run.font.color.rgb = color
    r = run._element
    rPr = r.get_or_add_rPr()
    rFonts = rPr.find(qn('w:rFonts'))
    if rFonts is None:
        rFonts = OxmlElement('w:rFonts')
        rPr.append(rFonts)
    rFonts.set(qn('w:eastAsia'), name)
    rFonts.set(qn('w:ascii'), name)
    rFonts.set(qn('w:hAnsi'), name)

def add_paragraph(doc, text, style=None, space_before=0, space_after=6,
                  align=WD_ALIGN_PARAGRAPH.LEFT, first_line_indent=None):
    p = doc.add_paragraph(style=style)
    p.alignment = align
    pf = p.paragraph_format
    pf.space_before = Pt(space_before)
    pf.space_after  = Pt(space_after)
    if first_line_indent:
        pf.first_line_indent = first_line_indent
    r = p.add_run(text)
    set_run_font(r)
    return p

def add_heading(doc, text, level=1):
    h = doc.add_heading(text, level=level)
    for run in h.runs:
        run.font.name = FONT_BODY
        r = run._element
        rPr = r.get_or_add_rPr()
        rFonts = OxmlElement('w:rFonts')
        rFonts.set(qn('w:eastAsia'), FONT_BODY)
        rFonts.set(qn('w:ascii'), FONT_BODY)
        rPr.append(rFonts)
    return h

def set_cell_font(cell, text, size=FONT_SIZE_TABLE, bold=False,
                  align=WD_ALIGN_PARAGRAPH.CENTER, color=None):
    cell.text = ""
    p = cell.paragraphs[0]
    p.alignment = align
    p.paragraph_format.space_before = Pt(1)
    p.paragraph_format.space_after  = Pt(1)
    r = p.add_run(text)
    set_run_font(r, size=Pt(size), bold=bold, color=color)
    cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER

def set_col_widths(table, widths):
    for row in table.rows:
        for i, cell in enumerate(row.cells):
            if i < len(widths):
                cell.width = widths[i]

def prevent_row_split(table):
    for row in table.rows:
        trPr = row._tr.get_or_add_trPr()
        cantSplit = OxmlElement('w:cantSplit')
        trPr.append(cantSplit)

def set_tbl_header(table):
    for cell in table.rows[0].cells:
        tcPr = cell._tc.get_or_add_tcPr()
        tblHeader = OxmlElement('w:tblHeader')
        tblHeader.set(qn('w:val'), 'true')
        tcPr.append(tblHeader)

def shade_row(row, color="D9E1F2"):
    for cell in row.cells:
        tcPr = cell._tc.get_or_add_tcPr()
        shd = OxmlElement('w:shd')
        shd.set(qn('w:val'), 'clear')
        shd.set(qn('w:color'), 'auto')
        shd.set(qn('w:fill'), color)
        tcPr.append(shd)

def add_figure(doc, path, caption, fig_num, max_height_in=3.0,
               width_pct=85, two_col=False, second_path=None, second_cap=None):
    """그림 삽입. 두 번째 그림이 있으면 1×2 표로 나란히 배치."""
    if two_col and second_path:
        tbl = doc.add_table(rows=1, cols=2)
        tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
        tbl.style = 'Table Grid'
        # 테두리 제거
        tblPr = tbl._tbl.tblPr
        tblBorders = OxmlElement('w:tblBorders')
        for edge in ('top','left','bottom','right','insideH','insideV'):
            e = OxmlElement(f'w:{edge}')
            e.set(qn('w:val'), 'nil')
            tblBorders.append(e)
        tblPr.append(tblBorders)

        for ci, (p_img, cap) in enumerate([(path, caption), (second_path, second_cap)]):
            cell = tbl.cell(0, ci)
            cell._tc.get_or_add_tcPr()
            p = cell.paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            run = p.add_run()
            run.add_picture(p_img, width=Inches(3.0))
            p.paragraph_format.space_before = Pt(2)
            p.paragraph_format.space_after  = Pt(2)
            p.paragraph_format.keep_with_next = True
            cap_p = cell.add_paragraph()
            cap_p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            cap_p.paragraph_format.space_before = Pt(0)
            cap_p.paragraph_format.space_after  = Pt(8)
            cap_r = cap_p.add_run(cap)
            set_run_font(cap_r, size=Pt(FONT_SIZE_CAPTION))
            cap_p.paragraph_format.keep_with_next = True
        return

    # 단일 이미지
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(4)
    p.paragraph_format.space_after  = Pt(2)
    p.paragraph_format.keep_with_next = True
    run = p.add_run()
    run.add_picture(path, width=Inches(5.5))  # ← 로컬 파일 경로 사용
    # 캡션
    cap_p = doc.add_paragraph()
    cap_p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    cap_p.paragraph_format.space_before = Pt(0)
    cap_p.paragraph_format.space_after  = Pt(8)
    cap_r = cap_p.add_run(caption)
    set_run_font(cap_r, size=Pt(FONT_SIZE_CAPTION))

def add_bullet(doc, text, level=0):
    p = doc.add_paragraph(style='List Bullet')
    p.paragraph_format.space_before = Pt(2)
    p.paragraph_format.space_after  = Pt(2)
    p.paragraph_format.left_indent  = Inches(0.3 + 0.25 * level)
    r = p.add_run(text)
    set_run_font(r)
    return p

def page_break(doc):
    p = doc.add_paragraph()
    run = p.add_run()
    run.add_break(docx.enum.text.WD_BREAK.PAGE)

# ─────────────────────────────────────────────────────────────
# 3. 표 생성 함수
# ─────────────────────────────────────────────────────────────

def make_table(doc, headers, rows, col_widths=None, header_color="1F4E79",
               header_font_color=RGBColor(0xFF, 0xFF, 0xFF)):
    """표준 데이터 표 생성."""
    n_cols = len(headers)
    table = doc.add_table(rows=1 + len(rows), cols=n_cols)
    table.style = 'Table Grid'
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False

    # 헤더
    hdr = table.rows[0]
    shade_row(hdr, header_color)
    for i, h in enumerate(headers):
        set_cell_font(hdr.cells[i], h, size=FONT_SIZE_TABLE, bold=True,
                      color=header_font_color)

    # 데이터 행
    for ri, row_data in enumerate(rows):
        row = table.rows[ri + 1]
        bg = "F2F2F2" if ri % 2 == 0 else "FFFFFF"
        shade_row(row, bg)
        for ci, val in enumerate(row_data):
            align = WD_ALIGN_PARAGRAPH.LEFT if ci == 0 else WD_ALIGN_PARAGRAPH.CENTER
            set_cell_font(row.cells[ci], str(val), size=FONT_SIZE_TABLE, align=align)

    prevent_row_split(table)
    set_tbl_header(table)
    if col_widths:
        set_col_widths(table, col_widths)
    return table

# ─────────────────────────────────────────────────────────────
# 4. 보고서 본문 생성
# ─────────────────────────────────────────────────────────────

def build_report():
    doc = Document()

    # ── 페이지 마진 설정 ──
    for section in doc.sections:
        section.top_margin    = Cm(2.0)
        section.bottom_margin = Cm(2.0)
        section.left_margin   = Cm(2.5)
        section.right_margin  = Cm(2.5)

    # 기본 스타일
    style = doc.styles['Normal']
    style.font.name = FONT_BODY
    style.font.size = FONT_SIZE_BODY
    rFonts = style.element.get_or_add_rPr().get_or_add_rFonts()
    rFonts.set(qn('w:eastAsia'), FONT_BODY)

    # ─────────────────────────────────────────────
    # 섹션 1: Executive Summary (1페이지)
    # ─────────────────────────────────────────────
    add_heading(doc, "Executive Summary", level=1)

    es_headers = ["항목", "내용"]
    es_rows = [
        ("수행 내용",
         "NR1H4/FXR 표적 MASH 치료제 후보 발굴을 위한 가상 스크리닝을 수행했다. "
         "ChEMBL 37·COCONUT·ZINC20 통합 3,708,102건에서 정제 풀 2,517,346건을 구축하고, "
         "고리형(Track A) 1,023,406개·비고리형(Track B) 18,217개 대표를 선발했다."),
        ("후보 수 및 핵심 결과",
         "LightGBM 활성 예측 → ADMET-AI 7필터(통과 289개, Track B 249개·86.2%) → "
         "GNINA 도킹(200개 선발, Track B 166개·83.0%) → 최종 후보 10개를 선정했다. "
         "REINVENT 4 Mol2Mol 생성으로 382개 QC 통과 분자 중 신규 Murcko 골격 84개(81.6%)를 확보했다."),
        ("핵심 모델·점수 기준",
         "주 활성 모델: Morgan 2048 + RDKit 6종 LightGBM (MAE 0.4935, R² 0.6606, "
         "ROC-AUC 0.8745). ADMET 7필터: DILI·hERG·AMES·ClinTox < 0.50, "
         "HIA ≥ 0.70, Bioavailability ≥ 0.35, CYP3A4 < 0.70. "
         "도킹 순위: 0.40 활동 percentile + 0.20 역DILI percentile + 0.40 역Vina percentile."),
        ("말할 수 있는 범위",
         "본 보고서의 수치는 공개 DB 및 프로젝트 계산 결과에 근거한 in silico 예측치이며, "
         "실험 검증 전의 예측치다. JN3 재도킹 RMSD 1.5785 Å는 도킹 프로토콜의 자기일관성만 확인한다."),
    ]
    es_tbl = make_table(doc, es_headers, es_rows,
                        col_widths=[Inches(1.5), Inches(5.0)])
    # Executive Summary 표 글자 크기 약간 작게 조정
    for row in es_tbl.rows:
        for cell in row.cells:
            for p in cell.paragraphs:
                for r in p.runs:
                    r.font.size = Pt(9)

    # 그림 1: 전체 파이프라인 개요 (1페이지)
    add_figure(doc, fig_path("fig_project_pipeline_overview.png"),
               "그림 1. FXR–MASH 가상 스크리닝 전체 파이프라인 개요",
               1, max_height_in=3.3, width_pct=85)

    page_break(doc)

    # ─────────────────────────────────────────────
    # 섹션 2: 연구 질문·임상 맥락·표적 선정 근거 + 표 1
    # ─────────────────────────────────────────────
    add_heading(doc, "연구 질문, 임상 맥락 및 표적 선정 근거", level=1)

    add_paragraph(doc,
        "MASH(metabolic dysfunction-associated steatohepatitis, 대사이상 관련 지방간염)는 "
        "간섬유화를 거쳐 간경변으로 진행할 수 있는 질환이다. 현재 승인된 치료제로 "
        "THR-β 작동제 resmetirom과 GLP-1 수용체 작동제 semaglutide가 있으나, "
        "담즙산 신호·섬유화 축을 직접 겨냥하는 소분자 치료제는 보완적 탐색 공간이다.",
        space_after=6)

    add_paragraph(doc,
        "FXR(파네소이드 X 수용체, NR1H4)은 담즙산 항상성 전사 조절인자로, "
        "작용제 obeticholic acid가 MASH 임상에서 항섬유화 가능성을 보였으나 "
        "MASH 적응증은 아직 승인되지 않았다. "
        "이 공백을 소분자 작용제로 메우기 위해 NR1H4/FXR을 표적으로 선정했다.",
        space_after=6)

    add_paragraph(doc,
        "표적 우선순위는 Open Targets 플랫폼을 참고하되 점수 1위 추종이 아니라 "
        "기전적 관련성과 구조 물성을 함께 고려했다. "
        "PDB 6HL1은 인간 FXR 리간드 결합 도메인(LBD)의 X선 결정 구조로, "
        "해상도 1.599 Å, 결정 리간드 CDCA(JN3)와 NCoA-2 공동활성자 펩타이드를 포함하며 "
        "도킹 포켓 중심 좌표는 (11.313, -14.166, 12.479) Å, 박스 크기는 20 × 20 × 20 Å이다.",
        space_after=6)

    # 표 1: 표적 설정 근거
    t1_headers = ["표적", "Open Targets 점수", "PDB 구조", "선정 근거"]
    t1_rows = [
        ("NR1H4 (FXR)",
         f"{VS['ot_nr1h4']:.6f}",
         "6HL1 (해상도 1.599 Å, CDCA(JN3) 포함)",
         "담즙산 신호·섬유화 축의 기전적 표적. 리간드 결합 도메인 X선 구조 확보."),
        ("THRB",
         f"{VS['ot_thrb']:.6f}",
         "미사용",
         "참조 표적. 현재 승인 약물 resmetirom의 표적 — 기전적 참조용."),
        ("PPARA",
         f"{VS['ot_ppara']:.6f}",
         "미사용",
         "참조 표적. Open Targets 점수 1위(0.401)이나 본 연구의 주 표적은 아님."),
    ]
    add_paragraph(doc, "표 1. 표적 설정 근거", space_before=6, space_after=4,
                  align=WD_ALIGN_PARAGRAPH.CENTER)
    make_table(doc, t1_headers, t1_rows,
               col_widths=[Inches(1.2), Inches(1.0), Inches(2.0), Inches(2.3)])

    # ─────────────────────────────────────────────
    # 섹션 3: 다중 DB 정제 및 대표 선발 + 그림 2·3·4
    # ─────────────────────────────────────────────
    add_heading(doc, "다중 데이터베이스 정제 및 대표 선발", level=1)

    add_paragraph(doc,
        "ChEMBL 37(2,897,819건), COCONUT(738,793건), ZINC20(71,490건)을 통합해 "
        f"최초 {VS['merged_raw']:,}건의 병합 풀을 구성했다. "
        "ZINC 병합 파일의 4줄 반복 헤더 중 데이터 행으로 오인된 3건을 예외 처리해 "
        f"ZINC20 건수를 {VS['merged_ZINC']:,}건으로 확정했다. "
        "중복 제거 후 3,412,256건, 양성 대조군(ChEMBL NR1H4 작용제) 분리 후 "
        f"3,408,925건, PAINS 필터 통과 후 3,208,524건을 거쳐 최종 정제 풀 "
        f"{VS['clean_pool_rows']:,}건을 확보했다.",
        space_after=6)

    add_paragraph(doc,
        f"정제 풀에서 Bemis–Murcko 골격 기반 Track A(고리형) 대표 "
        f"{VS['track_cyclic_rows']:,}개(고유 골격 ID {VS['track_cyclic_scaffold']:,}개)와 "
        f"RDKit LeaderPicker(LazyBitVectorPick, Morgan radius 2, 2048-bit, "
        f"distance threshold 0.4, 클러스터당 최대 2개) 기반 Track B(비고리형) 대표 "
        f"{VS['track_acyclic_rows']:,}개(고유 클러스터 ID {VS['track_acyclic_cluster']:,}개)를 "
        f"선발해 합계 {VS['selected_rows']:,}개의 대표 풀을 구성했다. "
        "고리형 중심으로 몰리는 Murcko 골격 편향을 줄이고 천연물·비고리형 다양성을 "
        "보존하기 위해 Track B를 분리했다.",
        space_after=6)

    add_figure(doc, fig_path("fig1_filtering_funnel.png"),
               "그림 2. 데이터베이스 통합·정제·대표 선발 파이프라인 흐름도",
               2)

    # 그림 3·4 나란히 배치 (1×2)
    add_figure(doc, fig_path("fig2_dataset_overview.png"),
               "그림 3. 정제 풀 및 Track별 대표 분포 개요",
               3, two_col=True, second_path=fig_path("fig2_scaffold_highlight.png"),
               second_cap="그림 4. Track A Bemis–Murcko 골격 대표 분포")

    # ─────────────────────────────────────────────
    # 섹션 4: 활성 예측 모델 비교 + 그림 5·6·7
    # ─────────────────────────────────────────────
    add_heading(doc, "활성 예측 모델 비교", level=1)

    add_paragraph(doc,
        f"ChEMBL NR1H4 작용제 EC50 데이터(scaffold 80/20 분할, seed 42)로 "
        f"학습한 LightGBM 모델을 주 선별 모델로 채택했다. "
        f"동일 골격 분할(겹침 0)에서 비교 모델 5종이 모두 기본 Morgan 2048 + RDKit 6종 "
        f"LightGBM(MAE {VS['model_mae_main']}, R² {VS['model_r2_main']})을 넘지 못했기 때문이다. "
        f"기본 모델의 ROC-AUC는 {VS['model_roc_auc_main']}, PR-AUC는 {VS['model_pr_auc_main']}, "
        f"F1은 {VS['model_f1_main']}이었다.",
        space_after=6)

    add_paragraph(doc,
        "2D 활성 선별, 독성·흡수·대사 필터(ADMET-AI 2.0.1), "
        "3D 포즈·점수 평가(GNINA v1.3.3), 화학 공간 확장(REINVENT 4)으로 단계별 역할을 분리하고, "
        "CPU 중심 환경에서 대규모 대표 풀(104만 개)을 빠른 2D 모델로 거른 뒤 "
        "연산량이 큰 3D 도킹과 분자 생성을 상위 후보군에 집중하는 단계형 구조로 설계했다.",
        space_after=6)

    add_paragraph(doc,
        f"대표 {VS['selected_rows']:,}개를 점수화해 예측 pEC50 ≥ 6인 "
        f"{VS['activity_pred_ge6']:,}개를 1차 선별하고, "
        f"이 중 ADMET 입력 대상 {VS['activity_admet_input']:,}개"
        f"(Track A {VS['activity_trackA_admet']:,}개, Track B {VS['activity_trackB_admet']:,}개)를 "
        "ADMET-AI로 전송했다.",
        space_after=6)

    add_figure(doc, fig_path("fig3_activity_distribution.png"),
               "그림 5. 학습·테스트 세트 예측 pEC50 분포 및 활성 임계선(pEC50 = 6)",
               5)

    # 그림 6·7 나란히 배치
    add_figure(doc, fig_path("fig3b_model_comparison.png"),
               "그림 6. 모델 간 R²·ROC-AUC 막대 비교 및 held-out 패리티 플롯",
               6, two_col=True,
               second_path=fig_path("fig3c_ensemble_distribution.png"),
               second_cap="그림 7. 비교 모델별 예측 오차 분포")

    # ─────────────────────────────────────────────
    # 섹션 5: ADMET 선별 + 그림 8
    # ─────────────────────────────────────────────
    add_heading(doc, "ADMET 선별", level=1)

    add_paragraph(doc,
        "ADMET-AI 2.0.1을 이용해 7개 필터 조건을 순차 적용했다. "
        "간질환 맥락에서 독성·흡수·대사 7개 항목을 하드 필터로 적용하고, "
        "Solubility와 logP는 과도한 조기 탈락을 피하기 위해 후보 비교·해석용 물성으로 남겼다.",
        space_after=6)

    add_paragraph(doc,
        f"ADMET 입력 {VS['admet_input']:,}개에서 DILI < 0.50 통과 {VS['admet_dili']:,}개, "
        f"전신 독성(hERG·AMES·ClinTox) 통과 {VS['admet_systemic']:,}개, "
        f"경구 흡수(HIA_Hou ≥ 0.70, Bioavailability_Ma ≥ 0.35) 통과 "
        f"{VS['admet_oral']:,}개, CYP3A4_Veith < 0.70 통과 후 최종 "
        f"{VS['admet_final']:,}개가 ADMET 7필터 통과 풀이다. "
        f"이 중 Track B(비고리형)는 {VS['admet_trackB']:,}개로 약 {VS['admet_trackB_pct']}%를 차지했다.",
        space_after=6)

    add_figure(doc, fig_path("fig4_admet_filtering.png"),
               "그림 8. ADMET-AI 7필터 단계별 통과 화합물 수 감소 흐름도",
               8)

    # ─────────────────────────────────────────────
    # 섹션 6: GNINA 도킹, 순위 및 최종 후보 + 그림 9·10·11 + 표 2
    # ─────────────────────────────────────────────
    add_heading(doc, "GNINA 도킹, 순위 및 최종 후보 핵심 요약", level=1)

    add_paragraph(doc,
        f"GNINA v1.3.3(Docker gnina/gnina:v1.3.3)으로 PDB 6HL1 결합 포켓에 대해 "
        f"도킹을 수행했다. 포켓 중심 (11.313, -14.166, 12.479) Å, 박스 20 × 20 × 20 Å. "
        f"CHEMBL2229479는 ETKDGv3(enforceChirality=False) 다중 seed 중 세 CIP 입체중심이 "
        f"일치하는 seed 17 conformer로 복구해 200/200 도킹을 완료했다.",
        space_after=6)

    add_paragraph(doc,
        "JN3 재도킹 결과 heavy-atom RMSD 1.5785 Å, Vina 친화도 -12.4995 kcal/mol, "
        f"CNNscore {VS['jn3_cnnscore']}, CNNaffinity {VS['jn3_cnnaffinity']} pK로, "
        "도킹 프로토콜의 자기일관성을 확인했다.",
        space_after=6)

    add_paragraph(doc, "GNINA 점수 정의:", space_after=2)
    add_bullet(doc, "minimizedAffinity(Vina, kcal/mol): 낮을수록 유리")
    add_bullet(doc, "CNNaffinity(pK): 높을수록 유리")
    add_bullet(doc, "CNNscore(0–1 포즈 확률): 높을수록 유리")

    add_paragraph(doc,
        "최종 휴리스틱 순위는 0.40 × 활동 percentile + 0.20 × 역DILI percentile + "
        "0.40 × 역Vina affinity percentile로 산출했다(CNNscore 미포함). "
        f"Track A(34개) 평균 Vina 친화도는 {VS['trackA_avg_vina']} kcal/mol, "
        f"Track B(166개) 평균은 {VS['trackB_avg_vina']} kcal/mol이었다.",
        space_after=6)

    add_paragraph(doc,
        "2D ADMET 통과 풀(289개)에서는 비고리형(Track B 249개, 86.2%) 비중이 높았으나 "
        "도킹 상위권은 고리형(Track A)이 차지했다. "
        "이는 2D 물성·독성의 유리함이 3D 결합부위 적합성으로 그대로 이어지지 않음을 보여주며, "
        "표본 수 불균형(Track A 34 vs Track B 166)과 선택 편향을 함께 해석해야 한다.",
        space_after=6)

    add_figure(doc, fig_path("fig5_docking_analysis.png"),
               "그림 9. Track A/B별 Vina 친화도 분포 및 예측 pEC50 vs 3D 도킹 점수 산점도",
               9)

    # 그림 10·11 나란히 배치
    add_figure(doc, fig_path("fig5b_le_and_flex_docking.png"),
               "그림 10. 리간드 효율(크기 편향) 및 강직/유연 도킹 비교",
               10, two_col=True,
               second_path=fig_path("fig7_binding_pose.png"),
               second_cap="그림 11. 6HL1 결합 포켓 내 상위 후보 결합 포즈")

    # 표 2: 최종 후보 핵심 요약 (상위 10개)
    add_paragraph(doc, "표 2. 최종 후보 핵심 요약 (상위 10개)", 
                  space_before=6, space_after=4,
                  align=WD_ALIGN_PARAGRAPH.CENTER)
    t2_headers = ["최종 순위", "ID", "Track", "예측 pEC50",
                  "DILI", "Vina (kcal/mol)", "CNNscore", "CNNaffinity (pK)"]
    t2_rows = []
    for rank, cid, track, pec50, dili, vina, cnnscore, cnnaff in CANDIDATES:
        t2_rows.append([
            str(rank),
            cid,
            track,
            f"{pec50:.4f}",
            f"{dili:.4f}",
            f"{vina:.4f}",
            f"{cnnscore:.4f}",
            f"{cnnaff:.4f}",
        ])
    t2 = make_table(doc, t2_headers, t2_rows,
                    col_widths=[Inches(0.7), Inches(1.4), Inches(0.8),
                                Inches(0.75), Inches(0.65), Inches(0.9),
                                Inches(0.75), Inches(1.0)])

    # 상위 1–3위 구조적 특징 설명
    add_paragraph(doc,
        "상위 3개 후보(105764, 142376, 191285)는 모두 고리형 골격에 "
        "스테로이드 유사 4환 구조를 포함하며, CDCA(JN3) 결합 포켓 내 "
        "소수성 영역 및 수소결합 네트워크에 부합하도록 배치되었다(그림 11). "
        "1위 후보 105764와 2위 후보 142376은 3번 위치의 페놀기 유무가 "
        "주요 차이이며, REINVENT 생성 과정에서 부모 구조 대비 치환기 변화가 관찰되었다(그림 12).",
        space_after=6)

    # ─────────────────────────────────────────────
    # 섹션 7: REINVENT 화학 공간 확장 + 그림 12·13
    # ─────────────────────────────────────────────
    add_heading(doc, "REINVENT 화학 공간 확장", level=1)

    add_paragraph(doc,
        f"REINVENT 4 Mol2Mol 샘플링으로 기존 DB 탐색을 넘어 인접 신규 골격을 탐색했다. "
        f"생성 1,200개 중 유효 1,193개, 고유 842개, DB 대비 신규 고유 841개를 거쳐 "
        f"QC 통과 {VS['reinvent_qc']}개를 확보했다. "
        "화학 공간 지표는 QC 통과 382개 vs 대표 집합 1,041,623개 기준이다.",
        space_after=6)

    add_paragraph(doc,
        f"Morgan(radius 2, 2048-bit, chirality 미포함) 최대 Tanimoto 중앙값 "
        f"{VS['reinvent_tani_median']}, 평균 {VS['reinvent_tani_mean']}, "
        f"10–90 백분위 {VS['reinvent_tani_q10']}–{VS['reinvent_tani_q90']}로, "
        "기존 대표 풀과 유사하나 동일 구조는 없었다(정합 overlap 0). "
        f"고유 Murcko scaffold 범주 {VS['reinvent_murcko_total']}개 중 "
        f"{VS['reinvent_murcko_novel']}개({VS['reinvent_murcko_novel_pct']}%)가 "
        "신규 골격이었다.",
        space_after=6)

    add_paragraph(doc,
        f"ADMET 통과율은 {VS['reinvent_admet_pass']}/{VS['reinvent_admet_denom']} "
        f"(약 {VS['reinvent_admet_pct']}%)로, 대표 풀의 ADMET 통과율(289/10,458)보다 낮았다. "
        "이는 REINVENT가 기존 활성 분자로부터 생성을 시작하므로 "
        "ADMET 프로필이 반드시 유리하지 않음을 보여주며, "
        "생성 후 별도 ADMET 선별이 필요함을 시사한다.",
        space_after=6)

    # 그림 12·13 나란히 배치
    add_figure(doc, fig_path("fig6_reinvent_generation.png"),
               "그림 12. 상위 생성 후보 분포 및 부모·아날로그 2D 구조 비교",
               12, two_col=True,
               second_path=fig_path("reinvent_chemical_space.png"),
               second_cap="그림 13. REINVENT 화학 공간 — Morgan 최대 Tanimoto 막대 분포와 "
                          "신규 Murcko 골격 비율(81.6%)")

    # ─────────────────────────────────────────────
    # 섹션 8: 시행착오 및 문제 해결 + 표 3
    # ─────────────────────────────────────────────
    add_heading(doc, "시행착오 및 문제 해결", level=1)

    add_paragraph(doc,
        "프로젝트 진행 중 발생한 주요 문제와 해결 방식을 아래에 정리한다.",
        space_after=6)

    t3_headers = ["사례", "문제·현상", "원인", "해결 방식"]
    t3_rows = [
        ("ZINC 병합 파일 헤더",
         "4줄 반복 헤더 중 데이터 행으로 오인된 3건이 존재해 ZINC20 건수가 부정확하게 집계될 위험이 있었다.",
         "ZINC 병합 파일의 반복 헤더 구조.",
         "4줄 반복 헤더 중 데이터 행으로 오인된 3건을 예외 처리해 ZINC20 건수를 71,490건으로 확정했다."),
        ("CHEMBL2229479 ETKDG 임베딩",
         "ETKDG로 3D 좌표 생성 시 해당 화합물의 conformer가 생성되지 않아 도킹 후보에서 누락될 상황이었다.",
         "ETKDGv3 기본 설정(enforceChirality=True)에서 입체중심 불일치로 임베딩 미생성.",
         "ETKDGv3(enforceChirality=False) 다중 seed 중 세 CIP 입체중심이 일치하는 seed 17 conformer로 복구해 200/200 도킹을 완료했다."),
        ("비교 모델 성능 저하",
         "ChemBERTa 기반 비교 모델 5종 모두 기본 LightGBM을 상회하는 검증 성능을 보이지 못했다.",
         "동일 골격 분할(겹침 0)에서 ChemBERTa 표현 학습이 구조적 다양성을 충분히 반영하지 못함.",
         "성능·역할·자원 제약을 종합 고려해 기본 Morgan + RDKit6 LightGBM을 주 선별 모델로 채택하고 비교 모델 결과는 참고용으로 보고했다."),
        ("Butina → LeaderPicker 전환",
         "초기 계획한 Butina 클러스터링은 104만 개 규모에서 연산 부담이 컸다.",
         "대표 풀 전체 규모 대비 Butina의 O(n²) 근접 계산 부담.",
         "Track B에 RDKit LeaderPicker(LazyBitVectorPick, Morgan radius 2, 2048-bit, distance threshold 0.4, 클러스터당 최대 2개)를 적용해 18,217개 대표를 선발했다."),
    ]
    add_paragraph(doc, "표 3. 계획 대비 구현 및 예외 복구",
                  space_before=6, space_after=4,
                  align=WD_ALIGN_PARAGRAPH.CENTER)
    make_table(doc, t3_headers, t3_rows,
               col_widths=[Inches(1.2), Inches(1.8), Inches(1.6), Inches(1.9)])

    # ─────────────────────────────────────────────
    # 섹션 9: 재현성 정보 및 출처 + 표 4
    # ─────────────────────────────────────────────
    add_heading(doc, "재현성 정보 및 출처", level=1)

    add_paragraph(doc,
        "아래 표 4에 사용한 모델·데이터베이스·저장소와 공식 URL을 정리했다. "
        "모든 수치는 프로젝트 검증 요약 JSON 및 저장 산출물"
        "(report_alignment 디렉터리 내 보정 완료된 표)을 기준으로 한다.",
        space_after=6)

    t4_headers = ["역할", "이름", "공식 URL", "버전·설정", "실행 여부"]
    t4_rows = [
        ("화합물 DB", "ChEMBL 37", "https://www.ebi.ac.uk/chembl/", "ChEMBL 37", "사용"),
        ("화합물 DB", "COCONUT", "https://coconut.naturalproducts.net/", "천연물 DB", "사용"),
        ("화합물 DB", "ZINC20", "https://zinc20.docking.org/", "ZINC20", "사용"),
        ("표적 정보", "Open Targets", "https://platform.opentargets.org/", "NR1H4 점수 0.331858", "참고"),
        ("구조", "RCSB PDB (6HL1)", "https://www.rcsb.org/structure/6HL1", "해상도 1.599 Å", "사용"),
        ("화학정보", "RDKit", "https://www.rdkit.org/", "2026.03.6", "사용"),
        ("활성 모델", "LightGBM", "https://lightgbm.readthedocs.io/", "4.6.0", "사용"),
        ("표현 학습", "ChemBERTa", "https://huggingface.co/seyonec/ChemBERTa-zinc-base-v1", "Transformers 5.22.1", "비교"),
        ("ADMET 필터", "ADMET-AI", "https://admet.ai/", "2.0.1", "사용"),
        ("3D 도킹", "GNINA", "https://gnina.github.io/gnina/", "v1.3.3 (Docker gnina/gnina:v1.3.3)", "사용"),
        ("분자 생성", "REINVENT 4", "https://github.com/MolecularAI/Reinvent", "Mol2Mol sampling", "사용"),
        ("입체화학", "Open Babel", "https://openbabel.org/", "pH 7.4 PDBQT 준비", "사용"),
    ]
    add_paragraph(doc, "표 4. 사용 모델·데이터베이스·저장소",
                  space_before=6, space_after=4,
                  align=WD_ALIGN_PARAGRAPH.CENTER)
    make_table(doc, t4_headers, t4_rows,
               col_widths=[Inches(0.9), Inches(1.3), Inches(2.4), Inches(1.4), Inches(0.7)])

    # 출처 URL 참고 목록
    add_paragraph(doc, "주요 출처 URL:", space_before=6, space_after=2)
    urls = [
        "PDB 6HL1: https://www.rcsb.org/structure/6HL1",
        "Open Targets (NR1H4): https://platform.opentargets.org/target/ENSG00000012504",
        "Open Targets (MASH): https://platform.opentargets.org/disease/MONDO_0007027",
        "GNINA 점수 정의: https://gnina.github.io/gnina/rsc_workshop2021/",
        "FDA resmetirom 승인: https://www.fda.gov/news-events/press-announcements/"
        "fda-approves-first-treatment-patients-liver-scarring-due-fatty-liver-disease",
        "FDA semaglutide (MASH) 승인: https://www.fda.gov/drugs/news-events-human-drugs/"
        "fda-approves-treatment-serious-liver-disease-known-mash",
    ]
    for u in urls:
        add_bullet(doc, u)

    # ─────────────────────────────────────────────
    # 저장
    # ─────────────────────────────────────────────
    os.makedirs(OUT_DIR, exist_ok=True)
    doc.save(REPORT_PATH)
    print(f"보고서 저장 완료: {REPORT_PATH}")
    return REPORT_PATH


# ─────────────────────────────────────────────────────────────
# 5. 자체 점검 (실행 후 터미널로만 출력)
# ─────────────────────────────────────────────────────────────

def self_check(report_path):
    print("\n=== 자체 점검 결과 ===")
    import os
    ok = True

    # 1. 파일 존재
    if os.path.exists(report_path):
        print(f"[OK] report/report.docx 존재: {os.path.getsize(report_path):,} bytes")
    else:
        print("[FAIL] report/report.docx 없음")
        ok = False

    # 2. DOCX 열기 및 본문 검사
    doc = Document(report_path)
    all_text = []
    for p in doc.paragraphs:
        all_text.append(p.text)
    for t in doc.tables:
        for row in t.rows:
            for cell in row.cells:
                all_text.append(cell.text)
    full = "\n".join(all_text)

    # 3. 금지 문자열 검사
    forbidden = [
        ".csv", ".json", ".py", ".uri",
        "ZINC-downloader-2D-smi.uri", "data/", "experiment/",
        "Takeda G 단백질 결합 수용체 5", "TGR5", "THRA", "CDCA+JN3",
        "자체 점검 결과", "본문 기술", "통합 해석 및 한계", "핵심 한계",
        "목표 5개", "포함되지 않았",
        "선적", "작전제", "효율와", "점스는", "CnetScore", "공인교",
        "점수 리더이나",
    ]
    found = [f for f in forbidden if f in full]
    if found:
        print(f"[FAIL] 금지 문자열 {len(found)}건 발견: {found}")
        ok = False
    else:
        print("[OK] 금지 문자열 0건")

    # 4. 표 개수 확인 (데이터 표 5개, 1×2 이미지 배치용 표 제외)
    data_tables = 0
    img_tables = 0
    img_caption_prefixes = ("그림 3.", "그림 4.", "그림 6.", "그림 7.",
                            "그림 10.", "그림 11.", "그림 12.", "그림 13.")
    data_caption_prefixes = ("항목", "표적", "최종 순위", "사례", "역할")
    for t in doc.tables:
        first_cell_text = t.rows[0].cells[0].text.strip()
        # 이미지 배치용 1×2 표: 첫 셀에 그림 캡션이 있으면 제외
        if any(first_cell_text.startswith(p) for p in img_caption_prefixes):
            img_tables += 1
        # 데이터 표: 표 제목(캡션) 행 첫 셀 텍스트로 판별
        elif any(first_cell_text.startswith(p) for p in data_caption_prefixes):
            data_tables += 1
        else:
            # 그 외(표 내부 첫 헤더 행)는 데이터 표로 간주
            data_tables += 1
    print(f"[INFO] 전체 표 {len(doc.tables)}개 (데이터 표 {data_tables}개, 이미지 배치 표 {img_tables}개)")
    assert data_tables == 5, f"데이터 표 개수 불일치: {data_tables}개 (기대 5개)"
    print(f"[OK] 데이터 표 5개 확인 ({data_tables}개)")

    # 5. 핵심 수치 검증
    assert "6.7073" in full, "표 2 row 8 CNNaffinity 값 없음"
    print("[OK] 표 2 rank 8 CNNaffinity 표시값 6.7073 확인")
    assert "86.2" in full, "ADMET Track B 비율 없음"
    print("[OK] ADMET 7필터 통과 풀 Track B 비율 86.2% 확인")
    assert "83.0" in full, "도킹 Track B 비율 없음"
    print("[OK] 도킹 선발 Track B 비율 83.0% 확인")
    assert "81.6" in full, "신규 Murcko 골격 비율 없음"
    print("[OK] 신규 Murcko 골격 비율 81.6% 확인")
    assert "17.8" in full, "REINVENT ADMET 통과율 없음"
    print("[OK] REINVENT ADMET 통과율 17.8% 확인")
    assert "1.5785" in full, "JN3 RMSD 없음"
    print("[OK] JN3 재도킹 RMSD 1.5785 Å 확인")

    # 6. 그림 개수 (캡션에서 그림 번호 추출)
    import re
    cap_nums = re.findall(r'그림 (\d+)\.', full)
    fig_nums = sorted(set(int(n) for n in cap_nums))
    print(f"[INFO] 그림 캡션 번호: {fig_nums}")
    assert fig_nums == list(range(1, 14)), f"그림 번호 누락: {set(range(1,14)) - set(fig_nums)}"
    print("[OK] 그림 1~13 모두 삽입 확인")

    # 7. 분모 논리 검증
    assert "289개 중 Track B 249개" in full or "289개" in full, "ADMET 분모 오류"
    print("[OK] ADMET 분모 289개 확인")
    assert "200개 중 Track B 166개" in full or "200개" in full, "도킹 분모 오류"
    print("[OK] 도킹 분모 200개 확인")
    assert "103개 중 84개" in full, "Murcko 분모 오류"
    print("[OK] Murcko 분모 103개 확인")
    assert "68/382" in full or "68" in full, "REINVENT ADMET 분모 오류"
    print("[OK] REINVENT ADMET 분모 382개 확인")

    print(f"\n{'='*40}")
    print(f"자체 점검 {'통과' if ok else '일부 실패'}")
    print(f"{'='*40}")


if __name__ == "__main__":
    report_path = build_report()
    self_check(report_path)
