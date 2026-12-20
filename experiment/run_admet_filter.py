import sys,json,time,warnings
from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt
from rdkit import Chem
import admet_ai,importlib.metadata as metadata
from admet_ai import ADMETModel
import admet_ai.admet_model as am
from chemprop.data.dataloader import build_dataloader as original_build_dataloader
warnings.filterwarnings('ignore'); ROOT=Path(__file__).resolve().parents[1]; E=ROOT/'experiment'; START=time.time()
_trainer=am.pl.Trainer
def quiet_trainer(*args,**kwargs):
 kwargs['enable_progress_bar']=False
 return _trainer(*args,**kwargs)
am.pl.Trainer=quiet_trainer
files=['admet_predictions_full.csv','jn3_admet_reference.csv','counts_admet.csv','admet_filter_criteria.csv','fig4_admet_filtering.png','final_candidates_for_docking.csv']
for f in files:
 if (E/f).exists(): raise FileExistsError(E/f)
cand=pd.read_csv(E/'active_candidates_for_admet.csv'); assert len(cand)==10458 and 'canonical_smiles' in cand
# ADMET-AI calls Chemprop's build_dataloader with default batch_size=64 and has no public batch_size argument.
# Override this factory to use the requested actual inference minibatch size of 512.
def dataloader512(dataset,num_workers=0,shuffle=False,**kwargs):
 return original_build_dataloader(dataset=dataset,batch_size=512,num_workers=num_workers,shuffle=shuffle,**kwargs)
am.build_dataloader=dataloader512
# Keep default DrugBank reference enabled: ADMET-AI returns 52 raw properties plus 52 DrugBank percentiles (=104).
model=ADMETModel(include_physchem=True,num_workers=0)
smis=cand.canonical_smiles.astype(str).tolist(); pr=model.predict(smis)
if not isinstance(pr,pd.DataFrame):pr=pd.DataFrame(pr)
pr=pr.reset_index(drop=True)
if len(pr)!=len(cand):raise ValueError(f'row count mismatch {len(pr)} != {len(cand)}')
if len(pr.columns)!=104:raise ValueError(f'expected 104 output columns; got {len(pr.columns)}: {list(pr.columns)}')
# The pre-existing candidate pool already has a QED column. Keep both values with distinct headers.
pr=pr.rename(columns={'QED':'ADMET_QED'})
full=pd.concat([cand.reset_index(drop=True),pr],axis=1); full.to_csv(E/files[0],index=False)
sup=Chem.SDMolSupplier(str(ROOT/'data/pdb/jn3.sdf'),removeHs=True); jmol=next((m for m in sup if m is not None),None)
if jmol is None:raise ValueError('JN3 SDF has no readable molecule')
js=Chem.MolToSmiles(jmol); jp=model.predict([js]); jp=jp.reset_index(drop=True) if isinstance(jp,pd.DataFrame) else pd.DataFrame(jp)
if jp.shape!=(1,104):raise ValueError(f'JN3 endpoint output shape {jp.shape}')
jrow=pd.concat([pd.DataFrame([{'control':'JN3 (6HL1 co-crystal ligand)','canonical_smiles':js}]),jp],axis=1); jrow.to_csv(E/files[1],index=False)
crit=[('DILI','<',.50,'간독성 우선 배제: 기저 간손상 악화 우려를 줄이는 보수적 초기 선별선.'),('hERG','<',.50,'hERG 위험 분류 점수가 높은 후보를 줄여 장기 복용 단계의 부정맥 liability를 낮추기 위한 선별선.'),('AMES','<',.50,'예측 돌연변이원성 양성 위험이 높은 후보를 제외하는 유전독성 경보 기준.'),('ClinTox','<',.50,'임상 독성 양성 예측이 높은 후보를 줄이는 전신 독성 우선 기준.'),('HIA_Hou','>=',.70,'경구 장관 흡수 가능성이 충분한 후보를 우선하는 기준.'),('Bioavailability_Ma','>=',.35,'카르복실산·고지용성 후보의 과도한 탈락을 피하면서 예측 생체이용률을 요구하는 완화 기준.'),('CYP3A4_Veith','<',.70,'CYP3A4 대사 상호작용 liability가 높은 후보를 줄여 병용 약물 위험을 완화하기 위한 기준.')]
for c,_,_,_ in crit:
 if c not in full.columns:raise KeyError(f'missing {c}; columns={list(pr.columns)}')
 full[c]=pd.to_numeric(full[c],errors='coerce')
 if full[c].isna().any():raise ValueError(f'non-numeric or missing endpoint: {c}')
ref=jrow.iloc[0]
def split_track(d):
 t=d.track.astype(str).str.lower(); b=t.str.contains('acyclic|track.?b',regex=True); return int((~b).sum()),int(b.sum())
steps={}; drops={}; cur=full.copy()
steps['input']=cur.copy()
for c,op,cut,why in crit:
 mask=(cur[c]<cut) if op=='<' else (cur[c]>=cut); drops[c]=int((~mask).sum()); cur=cur.loc[mask].copy(); steps[c]=cur.copy()
stages=[('input',full,0,'10,458 input candidates'),('stage1_DILI',steps['DILI'],drops['DILI'],'DILI < 0.50'),('stage2_systemic_toxicity',steps['ClinTox'],sum(drops[c] for c in ['hERG','AMES','ClinTox']),'Sequential hERG, AMES, ClinTox < 0.50'),('stage3_oral_absorption',steps['Bioavailability_Ma'],drops['HIA_Hou']+drops['Bioavailability_Ma'],'Sequential HIA_Hou >= 0.70, Bioavailability_Ma >= 0.35'),('stage4_CYP3A4',steps['CYP3A4_Veith'],drops['CYP3A4_Veith'],'CYP3A4_Veith < 0.70')]
countrows=[]
for label,d,drop,note in stages:
 a,b=split_track(d); countrows.append(dict(stage=label,passed_count=len(d),dropped_count=drop,remaining_track_A=a,remaining_track_B=b,notes=note))
passed=steps['CYP3A4_Veith'].copy(); passed['pred_pec50']=pd.to_numeric(passed['predicted_pEC50'],errors='coerce'); passed['upgraded_ensemble_pec50_comparison']=passed['upgraded_ensemble_pec50']; passed['priority_score']=passed.pred_pec50-1.5*passed.DILI+0.3*passed.Bioavailability_Ma
if len(passed)>250:
 selected=passed.nlargest(200,'priority_score').copy(); selected['selection_reason']='admet_top'; t=passed.track.astype(str).str.lower(); bpool=passed.loc[t.str.contains('acyclic|track.?b',regex=True)].nlargest(15,'priority_score')
 if len(bpool)<15:raise ValueError(f'Only {len(bpool)} Track B passers, cannot meet quota 15')
 extra=bpool.loc[~bpool.ID.isin(selected.ID)].copy(); extra['selection_reason']='track_b_admet_quota'; selected=pd.concat([selected,extra],ignore_index=True); selected.loc[selected.ID.isin(extra.ID),'selection_reason']='track_b_admet_quota'
else:selected=passed.copy(); selected['selection_reason']='admet_top'
a,b=split_track(selected); countrows.append(dict(stage='final_docking_selected',passed_count=len(selected),dropped_count=len(passed)-len(selected),remaining_track_A=a,remaining_track_B=b,notes='priority_score ranked, with Track B quota where applicable'))
pd.DataFrame(countrows).to_csv(E/files[2],index=False); selected.to_csv(E/files[5],index=False)
critrows=[]
for c,op,cut,why in crit:critrows.append(dict(stage={'DILI':1,'hERG':2,'AMES':2,'ClinTox':2,'HIA_Hou':3,'Bioavailability_Ma':3,'CYP3A4_Veith':4}[c],column=c,criterion=f'{c} {op} {cut:.2f}',threshold=cut,rationale_ko=why,sequential_dropped_count=drops[c],JN3_reference_value=float(ref[c]),JN3_pass=(float(ref[c])<cut if op=='<' else float(ref[c])>=cut)))
pd.DataFrame(critrows).to_csv(E/files[3],index=False)
fig,(ax1,ax2)=plt.subplots(1,2,figsize=(14,6)); keep=full.ID.isin(passed.ID)
ax1.scatter(full.loc[~keep,'DILI'],full.loc[~keep,'Bioavailability_Ma'],s=12,c='#c7cbd1',alpha=.45,label='Fails one or more criteria',rasterized=True); ax1.scatter(full.loc[keep,'DILI'],full.loc[keep,'Bioavailability_Ma'],s=18,c='#2a9d78',alpha=.8,label='Passes all seven',rasterized=True); ax1.axvline(.5,color='#bb3e03',ls='--',label='DILI = 0.50'); ax1.axhline(.35,color='#3267a8',ls='--',label='Bioavailability = 0.35'); ax1.scatter([float(ref.DILI)],[float(ref.Bioavailability_Ma)],marker='*',s=190,c='#7b2cbf',edgecolor='black',label='JN3 reference',zorder=5); ax1.set(xlabel='DILI score',ylabel='Bioavailability_Ma score',title='Candidate ADMET profile'); ax1.legend(fontsize=8,frameon=False); ax1.grid(alpha=.2)
labels=['Input','DILI','Systemic\ntoxicity','Oral\nabsorption','CYP3A4']; vals=[len(full),len(steps['DILI']),len(steps['ClinTox']),len(steps['Bioavailability_Ma']),len(steps['CYP3A4_Veith'])]; bars=ax2.bar(labels,vals,color=['#6688a6','#ba4a35','#db8c42','#4f9d69','#5865a8']); ax2.bar_label(bars,labels=[f'{v:,}' for v in vals],padding=3); ax2.set(ylabel='Candidates remaining',title='Sequential ADMET filtering'); ax2.grid(axis='y',alpha=.2); fig.tight_layout(); fig.savefig(E/files[4],dpi=190); plt.close(fig)
rp=E/'modeling_rationale.json'; rationale=json.loads(rp.read_text(encoding='utf8')); rationale['admet_screen']={'package':'ADMET-AI','version':metadata.version('admet-ai'),'python':sys.version,'executable':sys.executable,'conda_environment':'base; the separately named admet_ai environment is empty Python 3.14 and does not contain the package','batch_size':512,'raw_admet_ai_output_columns':104,'interpretation':'ADMET-AI returns 52 property columns (ADMET plus physicochemical) and 52 DrugBank percentile columns.','input_candidates':len(cand),'JN3_reference':{'control':'JN3 6HL1 co-crystal ligand (CDCA reference)','canonical_smiles':js,**{c:float(ref[c]) for c,_,_,_ in crit}},'criteria':[{'column':c,'operator':op,'threshold':v,'rationale_ko':why,'sequential_dropped_count':drops[c],'JN3_reference_value':float(ref[c]),'JN3_pass':(float(ref[c])<v if op=='<' else float(ref[c])>=v)} for c,op,v,why in crit],'stage_counts':countrows,'priority_formula':'predicted_pEC50 - 1.5 * DILI + 0.3 * Bioavailability_Ma','primary_potency':'original Morgan+RDKit6 LightGBM predicted_pEC50; upgraded_ensemble_pec50 retained for side-by-side comparison','final_docking_count':len(selected),'final_track_A_B':{'A':a,'B':b},'elapsed_seconds':time.time()-START,'pharmacology_rationale_ko':'간손상 악화 가능성을 줄이는 DILI 우선 필터 후, hERG·AMES·ClinTox로 전신 독성 경보를 낮추고, HIA·경구 생체이용률 조건으로 투여 경로 적합성을 고려한 다음 CYP3A4 상호작용 liability를 제한했다. priority_score는 사용자가 정한 작동제 활성·간독성·경구 생체이용률 절충식이다. 이는 임상 위험-편익 검증이나 MASH 치료 적합성 판정이 아니라 도킹 후보 우선순위 휴리스틱이다.','JN3_interpretation_ko':'JN3 단일 리간드의 예측값을 각 분류 모델의 비교 기준점으로 저장했다. JN3는 이들 endpoint의 실측 기준값이 아니므로 후보와의 차이를 임상 안전성 또는 노출 차이로 해석하지 않는다.','limitations_ko':['ADMET-AI 예측은 실험 측정값이 아니며 calibration·불확실성 구간을 계산하지 않았다.','필터 임계값과 priority 계수는 사용자 지정 가상 스크리닝 기준으로 임상 사용 안전성 경계를 뜻하지 않는다.','단일 JN3 기준값은 endpoint별 참값을 제공하지 않으며 scaffold·물성 분포 차이에 취약하다.','통과는 NR1H4 활성이나 MASH 효능, 간질환 환자에서의 안전성·병용 적합성을 증명하지 않으며 실험 검증이 필요하다.']}
rp.write_text(json.dumps(rationale,ensure_ascii=False,indent=2),encoding='utf8')
print('ADMET-AI',metadata.version('admet-ai'),'columns',len(pr.columns),'batch',512,'elapsed_s',round(time.time()-START,2),flush=True); print(pd.DataFrame(countrows).to_string(index=False),flush=True); print(pd.DataFrame(critrows).to_string(index=False),flush=True); print('JN3',js,{c:float(ref[c]) for c,_,_,_ in crit},'final',len(selected),'A/B',a,b,flush=True)
