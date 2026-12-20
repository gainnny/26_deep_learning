import csv, json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

e=Path(__file__).resolve().parent
rows=list(csv.DictReader((e/'docking_results_200.csv').open(encoding='utf-8-sig')))
ok=[r for r in rows if r['gnina_status']=='ok']
def f(r,k):
    try:return float(r[k])
    except:return np.nan
red=json.loads((e/'redocking_validation.json').read_text(encoding='utf-8'))
cy=[f(r,'vina_affinity_kcal_mol') for r in ok if r['track']=='cyclic']
ac=[f(r,'vina_affinity_kcal_mol') for r in ok if r['track']=='acyclic']
fig,ax=plt.subplots(1,2,figsize=(13,5.4),constrained_layout=True)
ax[0].boxplot([cy,ac],labels=[f'Track A\nCyclic (n={len(cy)})',f'Track B\nAcyclic (n={len(ac)})'],showfliers=False,patch_artist=True,boxprops=dict(facecolor='#b9d9d2'),medianprops=dict(color='#173f5f',linewidth=2))
for i,v in enumerate([cy,ac],1):
    ax[0].scatter(np.random.default_rng(42+i).normal(i,.055,len(v)),v,s=12,alpha=.35,color=['#178f79','#d98437'][i-1],edgecolors='none')
ax[0].axhline(float(red['best_pose_properties']['minimizedAffinity']),color='#555',ls='--',label=f"JN3 redock {float(red['best_pose_properties']['minimizedAffinity']):.2f} kcal/mol")
ax[0].set_ylabel('GNINA minimized affinity (kcal/mol; lower is stronger)'); ax[0].set_title('Docking score by screening track'); ax[0].legend(frameon=False,fontsize=8); ax[0].grid(axis='y',alpha=.2)
for track,color,label in [('cyclic','#178f79','Track A · cyclic'),('acyclic','#d98437','Track B · acyclic')]:
    dat=[r for r in ok if r['track']==track]
    ax[1].scatter([f(r,'pred_pec50') for r in dat],[f(r,'vina_affinity_kcal_mol') for r in dat],s=30,alpha=.62,c=color,label=label,edgecolors='none')
top=sorted(ok,key=lambda r:int(r['final_rank']))[:5]
for r in top:
    x,y=f(r,'pred_pec50'),f(r,'vina_affinity_kcal_mol'); ax[1].scatter([x],[y],s=100,facecolors='none',edgecolors='#222',linewidths=1.3); ax[1].annotate(str(r['final_rank']),(x,y),xytext=(4,4),textcoords='offset points',fontsize=8,weight='bold')
ax[1].set_xlabel('Predicted pEC50'); ax[1].set_ylabel('GNINA minimized affinity (kcal/mol)'); ax[1].set_title('Activity prediction vs 3D docking'); ax[1].legend(frameon=False,fontsize=8); ax[1].grid(alpha=.2)
fig.suptitle(f'NR1H4 (PDB 6HL1) · {len(ok)} successfully docked candidates',fontsize=13); fig.savefig(e/'fig5_docking_analysis.png',dpi=220); plt.close(fig)

p=e/'modeling_rationale.json'; data=json.loads(p.read_text(encoding='utf-8'))
data['docking_2026_11_27']={
 'engine':'GNINA v1.3.3 (Docker image gnina/gnina:v1.3.3), CPU, 14 concurrent jobs, exhaustiveness 8, 5 poses, CNN rescoring; receptor PDBQT prepared with bundled Open Babel at pH 7.4.',
 'receptor_preparation':'Retained ATOM protein records from 6HL1; excluded HETATM records including crystallographic waters and co-crystal ligand.',
 'redocking':red,
 'screening_counts':{'input':200,'successfully_docked':len(ok),'failed_or_not_docked':200-len(ok),'failure':next((r['gnina_status'] for r in rows if r['gnina_status']!='ok'),None)},
 'track_comparison':{'Track A cyclic':{'n':len(cy),'mean_minimized_affinity_kcal_mol':float(np.mean(cy)),'best_minimized_affinity_kcal_mol':float(np.min(cy))},'Track B acyclic':{'n':len(ac),'mean_minimized_affinity_kcal_mol':float(np.mean(ac)),'best_minimized_affinity_kcal_mol':float(np.min(ac))}},
 'interpretation_ko':'이번 도킹 세트에서 Track A 고리형은 Track B 비고리형보다 평균 및 최고 GNINA affinity가 더 음수였다(평균 -7.54 대 -5.09 kcal/mol, 최고 -13.02 대 -8.27 kcal/mol). 고리 골격의 구조적 강직성이 포켓 상보성에 유리했던 일부 후보와 일치한다. 그러나 앞선 2D ADMET 통과 풀은 비고리형이 더 많았으므로(249 대 40), track별 후보 분포와 단계별 선택 편향을 고려해야 하며 도킹만으로 전체 계열의 효능을 결론내릴 수 없다.',
 'ranking_definition':'final_score = 0.40 × within-set pEC50 percentile + 0.20 × inverse DILI percentile + 0.40 × inverse GNINA minimized-affinity percentile. Descriptive ranking heuristic, not a calibrated probability or free energy.',
 'conformer_exception_ko':'CHEMBL2229479의 기본 chirality-enforced ETKDG embedding 실패 후, ETKDGv3 enforceChirality=False를 사용해 다중 seed를 시도하고 원래 SMILES의 세 CIP 입체중심과 모두 일치하는 seed 17 conformer를 선택한 뒤 MMFF94 최적화했다. 후보를 제외하지 않고 200/200 도킹했다.',
 'limitations_ko':'GNINA affinity는 경험적 scoring estimate이며 실험적 결합 자유에너지나 효능이 아니다. CNNscore/CNNaffinity는 학습 데이터와 표적 화학공간에 의존한다. 단일 정적 수용체 구조, 단백질 유연성·용매·결정 water 제외, protonation/tautomer 및 stereochemistry 오차, 제한된 conformer/탐색 횟수, 크기·전하·유연성 편향이 결과에 영향을 준다. JN3 재도킹은 이 프로토콜의 기하학적 재현성을 지지하지만 새로운 scaffold 예측력을 검증하지 않는다. 실험 및 대체 receptor/pose 재현성 확인이 필요하다.'}
p.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
entry='''\n\n| 2026-11-27 | NR1H4 6HL1 GNINA 도킹 최종 재개 | 첫 실행에서 기본 chirality-enforced ETKDG embedding이 실패한 CHEMBL2229479를 ETKDGv3 enforceChirality=False 다중 seed로 재생성하고 원래 CIP 입체화학과 일치하는 seed 17 conformer를 골라 MMFF94 최적화 후 도킹. 전체 14 CPU 병렬, exhaustiveness 8, 5 poses, CNN rescore. | 후보 200/200 성공. JN3 재도킹 RMSD 1.5785 Å (<2 Å), minimizedAffinity -12.4995 kcal/mol, CNNscore 0.9655, CNNaffinity 7.5935. | Track A cyclic n=34 평균/최고 affinity -7.565/-13.018 kcal/mol; Track B acyclic n=166 -5.093/-8.272 kcal/mol. 강직 고리형의 점수가 이 selected set에서 더 유리했지만 2D ADMET 통과수는 비고리형이 더 많음. 도킹 점수는 결합 자유에너지/효능 실험값이 아니며 static receptor, 용매·물 제거, protonation·tautomer, 유연성 및 scoring 편향 한계가 있음. | docking_results_200.csv, top_candidates_summary.csv, docking_run_summary.json, fig5_docking_analysis.png, redocking_validation.json 및 top_poses/ 상위 5 SDF. |'''
with (e/'attempt_log.md').open('a',encoding='utf-8',newline='') as f:f.write(entry)
print('finalized',len(ok),'figure_bytes',(e/'fig5_docking_analysis.png').stat().st_size)
