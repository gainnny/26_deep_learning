import csv,json
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
from rdkit import Chem
from rdkit.Chem import Draw
from PIL import Image

R=Path(__file__).resolve().parents[2]; E=R/'experiment'; W=E/'reinvent'
qc=json.loads((W/'reinvent_generation_qc.json').read_text(encoding='utf-8'))
gn=json.loads((W/'reinvent_gnina_summary.json').read_text(encoding='utf-8'))
top=pd.read_csv(E/'reinvent_top_analogs.csv',encoding='utf-8-sig')
admet=pd.read_csv(E/'reinvent_admet_predictions_top200.csv',encoding='utf-8-sig')
passed=pd.read_csv(E/'reinvent_admet_pass.csv',encoding='utf-8-sig')
parent=pd.read_csv(E/'top_candidates_summary.csv',encoding='utf-8-sig')
parent=parent[parent.ID.astype(str).isin(['105764','142376','191285'])]
metrics=json.loads((E/'activity_model_info.json').read_text(encoding='utf-8'))
jn3_dili=float(pd.read_csv(E/'jn3_admet_reference.csv').iloc[0]['DILI'])
jn3_pec50=float(metrics['metrics'][0]['JN3_predicted_pEC50'])

count_rows=[
 ('생성 전체 SMILES',qc['raw_generated'],qc['raw_generated']),('RDKit 유효 SMILES',qc['valid_smiles'],qc['raw_generated']),('유효 구조 중 고유 canonical SMILES',qc['unique_canonical_valid'],qc['valid_smiles']),('기존 DB 대비 신규 고유 구조',qc['unique_canonical_valid']-qc['known_InChIKey_rejected'],qc['unique_canonical_valid']),('PAINS·SA·유사도 조건 충족 및 신규',qc['quality_similarity_novel_unique'],qc['unique_canonical_valid']-qc['known_InChIKey_rejected']),('최종 retained 후보의 신규성 (%)',qc['quality_similarity_novel_unique'],qc['quality_similarity_novel_unique']),('활성 예측 상위 200',qc['active_top200'],qc['quality_similarity_novel_unique']),('ADMET 104개 지표 예측',len(admet),qc['active_top200']),('ADMET 7기준 통과',len(passed),len(admet)),('GNINA 도킹 완료',gn['docked_successfully'],gn['selected_for_docking'])]
with (E/'counts_reinvent.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['stage','count','denominator','rate']);w.writerows((n,c,d,(c/d if d else 0)) for n,c,d in count_rows)

# Fig. 6 left panel: pEC50 vs GNINA affinity, DILI color. Parent compounds and JN3 are references.
fig=plt.figure(figsize=(17,9),constrained_layout=True)
gs=fig.add_gridspec(1,2,width_ratios=[1,1.8])
ax=fig.add_subplot(gs[0,0])
sc=ax.scatter(top.pred_pec50,top.vina_affinity_kcal_mol,c=top.DILI,cmap='viridis_r',vmin=0,vmax=max(.5,float(top.DILI.max())),s=55,alpha=.78,edgecolor='white',linewidth=.4,label='REINVENT de novo analogs')
ax.scatter(parent.pred_pec50,parent.vina_affinity_kcal_mol,marker='D',s=90,c='#e09026',edgecolor='black',label='Parent leads (top 3)',zorder=4)
for _,r in parent.iterrows():ax.annotate(str(r.ID),(r.pred_pec50,r.vina_affinity_kcal_mol),xytext=(4,5),textcoords='offset points',fontsize=8)
ax.scatter([jn3_pec50],[-12.49946],marker='*',s=220,c='black',label='JN3 reference',zorder=5)
ax.axhline(-12.49946,color='black',ls=':',lw=.9,alpha=.7)
for _,r in top.head(3).iterrows():ax.annotate(f"new {int(r.final_rank)}",(r.pred_pec50,r.vina_affinity_kcal_mol),xytext=(4,-11),textcoords='offset points',fontsize=8,color='#16324f')
ax.set_xlabel('Morgan + RDKit LightGBM predicted pEC50');ax.set_ylabel('GNINA minimized affinity (kcal/mol; lower is stronger)');ax.set_title('Generated lead candidates');ax.grid(alpha=.2);ax.legend(fontsize=8,frameon=False,loc='best')
cbar=fig.colorbar(sc,ax=ax);cbar.set_label('ADMET-AI DILI probability (lower is preferable)')

# Fig. 6 right panel: parent 105764 plus five best newly generated molecules.
best=top.sort_values('final_rank').head(5)
p1=parent[parent.ID.astype(str)=='105764'].iloc[0]
display=[('Parent 105764',p1.canonical_smiles,float(p1.pred_pec50),float(p1.DILI),float(p1.vina_affinity_kcal_mol),1.0)]
for _,r in best.iterrows():display.append((f"REINVENT {int(r.final_rank)}",r.canonical_smiles,float(r.pred_pec50),float(r.DILI),float(r.vina_affinity_kcal_mol),float(r.max_seed_tanimoto)))
mols=[];leg=[]
for label,s,p,d,a,sim in display:
 m=Chem.MolFromSmiles(s)
 if m is None:continue
 mols.append(m);leg.append(f'{label}\npEC50 {p:.2f} | DILI {d:.3f}\nGNINA {a:.2f} kcal/mol | Tanimoto {sim:.2f}')
grid=Draw.MolsToGridImage(mols,molsPerRow=3,subImgSize=(430,350),legends=leg,returnPNG=False)
ax2=fig.add_subplot(gs[0,1]);ax2.imshow(grid);ax2.axis('off');ax2.set_title('Parent vs top 5 novel analogs · 2D structures',fontsize=13)
fig.suptitle('NR1H4 (6HL1) · REINVENT4 Mol2Mol generation and 3-stage validation',fontsize=15)
fig.savefig(E/'fig6_reinvent_generation.png',dpi=190);plt.close(fig)

result={
 'tool':'REINVENT4 4.9.34 CPU on Windows; no Ubuntu WSL distribution registered.',
 'prior':{'filename':'pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior','model_type':'Mol2Mol','source':'Official Zenodo record 20701824','md5':'97a16081c3b5897b9e900d2f448e0bf6'},
 'sampling':{'seed_parent_ids':['105764','142376','191285'],'num_smiles_per_parent':400,'raw_generated':qc['raw_generated'],'nll_and_input_smiles_retained':True,'randomize_smiles_requested_but_disabled_by_REINVENT_because_prior_training_metadata_says_not_randomized':True},
 'generation_quality':{'validity':qc['validity_rate'],'uniqueness_among_valid':qc['uniqueness_rate_valid'],'unique_valid':qc['unique_canonical_valid'],'known_inchikeys_removed':qc['known_InChIKey_rejected'],'novelty_of_all_retained_after_quality_filter':qc['novelty_rate_after_all_filters'],'novel_unique_before_pains_sa_similarity':qc['unique_canonical_valid']-qc['known_InChIKey_rejected'],'novel_filtered':qc['quality_similarity_novel_unique'],'similarity_range':[.4,.85],'PAINS_removed':qc['PAINS_rejected'],'SA_gt_4_5_removed':qc['SA_gt_4_5_rejected']},
 'activity_model':{'method':'Morgan2048 + RDKit 6 descriptors + LightGBM (n_estimators=600, learning_rate=.04, num_leaves=31, n_jobs=14)','weights_note':'No serialized model artifact was present; recreated by retraining the recorded random_state=42 Bemis-Murcko GroupShuffleSplit training fold (2,215 structures). Predictions are therefore a settings-matched reconstruction, not a byte-identical saved estimator.','activity_top200':qc['active_top200']},
 'admet_ai':{'version':'2.0.1','raw_properties':104,'predicted':len(admet),'criteria':{'DILI':'<0.50','hERG':'<0.50','AMES':'<0.50','ClinTox':'<0.50','HIA_Hou':'>=0.70','Bioavailability_Ma':'>=0.35','CYP3A4_Veith':'<0.70'},'pass_count':len(passed)},
 'gnina':gn,
 'lead_comparison':{'best_new_generated':top.iloc[0][['InChIKey','seed_parent_ID','pred_pec50','DILI','vina_affinity_kcal_mol','affinity_delta_vs_parent105764_kcal_mol','max_seed_tanimoto']].to_dict(),'SAR_hypothesis_ko':'상위 신규물질은 부모 142376의 cyclohexanecarboxylate가 달린 steroidal tetracyclic core를 대부분 보존하며, 상위 1위는 A-ring의 추가 불포화 위치 변화가 관찰된다. pEC50 예측은 부모보다 약 0.14 높고 GNINA affinity는 142376보다 약 0.83 kcal/mol 더 유리하며, 다만 DILI 예측은 0.068에서 0.087로 소폭 높아졌다. 상위 analog 3은 부모 191285의 hydroxyphenethyl amide 꼬리를 유지하는 유사체다. 이는 단일 도킹과 모델 예측에 근거한 SAR 가설이며 실험으로 확인되지 않았다.'},
 'limitations_ko':['REINVENT sampling generates analogs but does not optimize target activity; RL was not run because the available robust local path was Mol2Mol sampling and a custom LightGBM reward plugin was not part of the validated installed configuration.','Morgan/LightGBM was reconstructed because no serialized saved model was found; small assay set and scaffold extrapolation/domain shift limit pEC50 calibration.','ADMET-AI probabilities are predictions, not experimental toxicity/PK findings; the 7 criteria are screening gates, not clinical safety thresholds.','GNINA is a docking score, not measured binding free energy or efficacy. Parent comparison is a protocol-matched computational ranking; conformational sampling, receptor rigidity, protonation, solvent and scoring biases remain.','The prior warned that it lacks metadata; it loaded successfully as Mol2Mol under REINVENT 4.9.34 but the prior provenance is limited to its Zenodo record/checksum.']
}
(E/'modeling_rationale_reinvent.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,default=lambda x:float(x)),encoding='utf-8')

table='''# REINVENT4 신규 NR1H4 작동제 설계 실행 기록\n\n## 실행 구성\n- 공식 REINVENT4 4.9.34를 격리 Conda `reinvent4` 환경(Python 3.11.18, PyTorch 2.13.0 CPU)에서 실행했다. WSL 목록에는 Ubuntu가 없고 Docker Desktop만 등록돼 있어 Windows CPU를 사용했다.\n- 공식 Zenodo record 20701824의 `pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior`를 사용했다. 크기 81,205,029 bytes, MD5 `97a16081c3b5897b9e900d2f448e0bf6`; PyTorch checkpoint의 모델 타입은 Mol2Mol이다.\n- 부모 seed 105764, 142376, 191285 각각에 대해 multinomial sampling 400개(총 1,200개)를 요청했다. Prior가 randomized SMILES로 학습되지 않았다고 REINVENT가 경고해 입력 SMILES randomized 처리는 자동 비활성화됐다. 기본 sampling만 실행했고 RL/staged learning은 실행하지 않았다.\n\n## 품질·신규성 및 3중 검증\n- RDKit 유효성: 1,193/1,200 (99.42%); 고유 canonical SMILES: 842/1,193 valid (70.58%).\n- 유효 고유 구조 중 기존 ChEMBL 및 1,041,623개 frozen 대표 풀의 InChIKey와 일치한 1개를 제외했다. PAINS 19개, SA score >4.5 229개, seed 최대 Morgan Tanimoto 0.4–0.85 범위 밖 211개도 제거했다. 최종 신규 구조 382개이며 retained novelty 382/382 (100%).\n- 활성 예측 상위 200개를 ADMET-AI 2.0.1의 104개 지표로 예측했다. 7개 지정 기준 통과 68개(34.0%). 이 중 pEC50 상위 30개 GNINA v1.3.3, 14 CPU worker, exhaustiveness 8, CNN rescore로 도킹했고 30개 모두 결과를 얻었다.\n- 기존 Morgan2048+RDKit6+LightGBM의 저장 가중치 파일을 찾지 못했다. 동일한 42번 seed, Bemis–Murcko group split 학습 fold 2,215개와 기록된 LightGBM 파라미터로 별도 재학습했다. 따라서 가중치 파일과 바이트 단위 동일한 재현은 아니다.\n\n## 부모 대비 관찰 및 해석 한계\n- 상위 신규물질은 부모 142376에서 pEC50 예측 6.655→6.793, GNINA −12.234→−13.066 kcal/mol로 더 유리한 점수를 보였고, DILI 예측은 0.068→0.087로 소폭 높아졌다. GNINA 점수는 기존 1위 부모 105764(−13.018)보다도 0.048 kcal/mol 더 음수다. 이 차이는 score상 미미하며 실험적 우월성을 뜻하지 않는다.\n- 상위 유도체는 steroidal tetracyclic core와 ester–succinyl–amide tail을 유지하는 경향이 있고, 일부 상위 구조에서 A-ring 불포화 위치 또는 amide 꼬리의 cyclic/aryl 치환이 달라졌다. 이는 model/docking 결과에서 관찰된 SAR 가설일 뿐이며 실험 확인이 필요하다.\n- 예측 활성은 작은 assay 데이터셋 외삽에 취약하고, ADMET 확률은 독성·약동학 실험값이 아니다. GNINA affinity/CNN은 자유에너지/효능 측정치가 아니며 receptor 유연성, 용매·물, protonation/tautomer, sampling 및 scoring 편향을 포함한다.\n\n세부 수치: `counts_reinvent.csv`, `reinvent_generated_all.csv`, `reinvent_admet_predictions_top200.csv`, `reinvent_top_analogs.csv`, `fig6_reinvent_generation.png` 참조. 기존 `attempt_log.md`와 `modeling_rationale.json`은 보존했고, 이번 실행 기록은 별도 파일로 작성했다.\n'''
(E/'attempt_log_reinvent.md').write_text(table,encoding='utf-8')
print('saved fig6, counts, rationale and supplemental attempt log; top generated leads',len(top),'dock complete',gn['docked_successfully'],flush=True)
