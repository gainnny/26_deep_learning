import json, pathlib
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import linregress
ROOT=pathlib.Path.cwd(); E=ROOT/'experiment'
d=pd.read_csv(E/'ligand_efficiency_analysis.csv'); flex=pd.read_csv(E/'flexible_docking_validation.csv')
# efficient portfolio examples, with explicit descriptive cutoffs
pool=d[d.source.isin(['parent_200','reinvent_top30'])]
large_low=pool[(pool.molecular_weight>=500)&(~pool.LE_ge_0_30)].sort_values('LE_kcal_mol_per_heavy_atom').head(5)
moderate=pool[(pool.molecular_weight<=300)&pool.LE_ge_0_30].sort_values('LE_kcal_mol_per_heavy_atom',ascending=False).head(5)
# Figure 5b
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,(ax1,ax2)=plt.subplots(1,2,figsize=(15,6),constrained_layout=True)
colors={'parent_200':'#3977a8','reinvent_top30':'#e6863b'}
for source,label in [('parent_200','Docking candidates (n=200)'),('reinvent_top30','REINVENT top 30')]:
 z=pool[pool.source==source]
 ax1.scatter(z.heavy_atom_count,z.gnina_affinity_kcal_mol,s=30 if source=='parent_200' else 43,
             c=colors[source],alpha=.63 if source=='parent_200' else .85,edgecolors='white',linewidths=.35,label=label,zorder=2)
sl=linregress(pool.heavy_atom_count,pool.gnina_affinity_kcal_mol)
xs=np.linspace(pool.heavy_atom_count.min(),pool.heavy_atom_count.max(),150)
ax1.plot(xs,sl.intercept+sl.slope*xs,color='#333333',lw=1.7,label=f'Linear size trend (slope={sl.slope:.2f})')
ax1.plot(xs,-.30*xs,'--',color='#2c9b70',lw=1.7,label='LE = 0.30 threshold')
for ident,label,offset in [('105764','105764',(7,8)),('REINVENT_001','REINVENT_001',(7,-12)),('JN3','JN3',(6,-12))]:
 z=d[d.candidate_ID.astype(str)==ident].iloc[0]
 ax1.scatter([z.heavy_atom_count],[z.gnina_affinity_kcal_mol],s=80,facecolors='none',edgecolors='#111111',linewidths=1.5,zorder=4)
 ax1.annotate(label,(z.heavy_atom_count,z.gnina_affinity_kcal_mol),xytext=offset,textcoords='offset points',fontsize=9,fontweight='bold')
ax1.set(xlabel='Heavy atom count',ylabel='GNINA minimized affinity (kcal/mol)',title='A  Size bias and ligand efficiency')
ax1.set_ylim(-15,4)
ax1.text(.02,.02,'3 candidates with affinity > 4 kcal/mol are outside the displayed range',transform=ax1.transAxes,fontsize=8,color='#555')
ax1.grid(alpha=.2); ax1.legend(frameon=False,fontsize=8,loc='best')
# grouped bars
order=['JN3','105764','142376','191285','REINVENT_001','REINVENT_002','REINVENT_003']; z=flex.set_index('candidate_ID').loc[order]
x=np.arange(len(order)); width=.37
ax2.bar(x-width/2,z.rigid_affinity_kcal_mol,width,label='Rigid',color='#8baec8')
ax2.bar(x+width/2,z.flexible_affinity_kcal_mol,width,label='Flexible side chains',color='#d47b57')
ax2.axhline(0,color='#777',lw=.7)
ax2.set_xticks(x,order,rotation=20,ha='right',fontsize=8); ax2.set_ylim(-15,0.5); ax2.set_ylabel('GNINA minimized affinity (kcal/mol)')
ax2.set_title('B  Rigid vs flexible side-chain docking')
ax2.grid(axis='y',alpha=.2); ax2.legend(frameon=False,fontsize=9,loc='upper left')
for j,row in enumerate(z.itertuples()):
 y=min(row.rigid_affinity_kcal_mol,row.flexible_affinity_kcal_mol)-.48
 ax2.text(j,y,f'{row.delta_flexible_minus_rigid_kcal_mol:+.2f}',ha='center',va='top',fontsize=8,color='#444')
fig.savefig(E/'fig5b_le_and_flex_docking.png',dpi=220,bbox_inches='tight'); plt.close(fig)
# Compact quantitative interpretation to append
get=lambda cid:d[d.candidate_ID.astype(str)==cid].iloc[0]
key={cid:{'LE':float(get(cid).LE_kcal_mol_per_heavy_atom),'LLE':None if pd.isna(get(cid).LLE) else float(get(cid).LLE),'heavy_atom_count':int(get(cid).heavy_atom_count),'MolLogP':float(get(cid).MolLogP),'gnina_affinity_kcal_mol':float(get(cid).gnina_affinity_kcal_mol)} for cid in ['105764','REINVENT_001','JN3']}
summary={
 'source_files':['docking_results_200.csv','reinvent_top_analogs.csv'],
 'descriptors':'RDKit heavy atom count, Crippen MolLogP',
 'affinity_mapping':'Source column vina_affinity_kcal_mol (GNINA minimizedAffinity)',
 'n_docking_candidates':int((d.source=='parent_200').sum()),
 'n_reinvent_top30':int((d.source=='reinvent_top30').sum()),
 'LE_threshold_kcal_mol_per_HA':0.30,
 'parent_200_LE_pass_count':int(d[d.source=='parent_200'].LE_ge_0_30.sum()),
 'reinvent_top30_LE_pass_count':int(d[d.source=='reinvent_top30'].LE_ge_0_30.sum()),
 'affinity_vs_heavy_atom_count_pearson_r':float(pool.heavy_atom_count.corr(pool.gnina_affinity_kcal_mol)),
 'key_LE_LLE_comparison':key,
 'large_low_LE_examples':large_low[['candidate_ID','molecular_weight','heavy_atom_count','gnina_affinity_kcal_mol','LE_kcal_mol_per_heavy_atom','LLE']].to_dict('records'),
 'moderate_MW_LE_pass_examples':moderate[['candidate_ID','molecular_weight','heavy_atom_count','gnina_affinity_kcal_mol','LE_kcal_mol_per_heavy_atom','LLE']].to_dict('records'),
 'flexible_docking_protocol':{'engine':'GNINA v1.3.3','option':'--flexdist 3.5','search':'--local_only; one input rigid pose per molecule; exhaustiveness=1; num_modes=1','rigid_score_source':'Existing protocol-matched GNINA minimizedAffinity/vina_affinity_kcal_mol'},
 'flexible_docking':flex[['candidate_ID','rigid_affinity_kcal_mol','flexible_affinity_kcal_mol','delta_flexible_minus_rigid_kcal_mol','flexible_residues']].to_dict('records'),
 'interpretation':'Flexible scores are local induced-fit refinements from existing rigid poses. More negative is better within this scoring protocol; changes are docking-score shifts, not measured binding-energy changes. JN3 lacks pred_pec50 in provided project data, so LLE is missing.'
}
# Append reproducible procedure and caveats to the dedicated rationale.
(E/'deep_validation_summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding='utf-8')
rationale_path=E/'modeling_rationale_reinvent.json'
rationale=json.loads(rationale_path.read_text(encoding='utf-8-sig'))
rationale['ligand_efficiency_validation']={k:v for k,v in summary.items() if k not in ['flexible_docking','interpretation','flexible_docking_protocol']}
rationale['flexible_sidechain_validation']={'protocol':summary['flexible_docking_protocol'],'results':summary['flexible_docking'],'interpretation':summary['interpretation'],'receptor_note':'For GNINA flex parsing, altloc A/B duplicates were resolved by retaining the highest-occupancy coordinate per atom in a separate flexible-docking receptor; rigid receptor artifact was left unchanged.'}
rationale_path.write_text(json.dumps(rationale,indent=2,ensure_ascii=False),encoding='utf-8')
lines=[]
lines += ['', '## 심화 검증: 리간드 효율 및 유연 측쇄 도킹 (2026-11-28)', '',
 '- `docking_results_200.csv` 200개와 `reinvent_top_analogs.csv` 상위 30개에 대해 RDKit heavy atom count와 Crippen MolLogP를 재계산했다. 입력 affinity는 GNINA의 `vina_affinity_kcal_mol`(최소화 affinity)이며, LE = -affinity / heavy atom count, LLE = pred_pEC50 - MolLogP로 계산했다.',
 f"- LE ≥ 0.30 통과: 부모 후보 {summary['parent_200_LE_pass_count']}/200, REINVENT 상위 30개 {summary['reinvent_top30_LE_pass_count']}/30. Heavy atom 수와 affinity의 상관계수 r={summary['affinity_vs_heavy_atom_count_pearson_r']:.3f}; 점수가 음수일수록 유리하므로 크기 편향 방향을 시사하는 상관관계다.",
 f"- 주요 비교: 105764 LE {key['105764']['LE']:.3f}, LLE {key['105764']['LLE']:.3f}; REINVENT_001 LE {key['REINVENT_001']['LE']:.3f}, LLE {key['REINVENT_001']['LLE']:.3f}; JN3 LE {key['JN3']['LE']:.3f}, LLE 결측. JN3에는 이 프로젝트 입력 자료의 pred_pEC50이 없어 LLE를 계산하지 않았다.",
 '- 해석상 MW ≥500 및 LE <0.30은 큰 분자 크기에 비해 점수 효율이 낮은 후보로, MW ≤300 및 LE ≥0.30은 비교적 작은 크기에서 효율 기준을 만족한 후보로 표시했다. 전체 비교는 `deep_validation_summary.json`의 두 후보 목록을 참조한다. 이 컷오프는 이번 분석의 설명용 정의다.',
 '- 유연 도킹은 JN3, 부모 105764/142376/191285, 생성 REINVENT_001/002/003에 GNINA v1.3.3 `--flexdist 3.5`를 적용했다. 기존 각 분자의 첫 rigid pose를 입력으로 하는 국소 탐색(`--local_only`, exhaustiveness 1, 1 mode)을 사용했다. rigid 대비 flexible 점수 차이는 `flexible_docking_validation.csv`에 저장했다.',
 '- 단백질 원본의 MET A:328 alternate location A/B가 GNINA flex 파서에서 중복 잔기로 충돌했다. 유연 도킹 전용 receptor에서만 원자별 최고 점유율 위치를 선택해 별도로 준비했으며, 기존 rigid receptor와 완료 산출물은 수정하지 않았다.',
 '- flexible 점수는 국소 포즈 및 측쇄 재배열의 scoring 변화이며 실험적 결합 자유에너지로 해석할 수 없다. constrained local search와 exhaustiveness 1은 빠른 유연성 민감도 검증이며, 포괄적인 수용체 conformational ensemble을 대체하지 않는다.',
 '- 신규 산출물: `ligand_efficiency_analysis.csv`, `flexible_docking_validation.csv`, `fig5b_le_and_flex_docking.png`, `deep_validation_summary.json`.'
]
with (E/'attempt_log_reinvent.md').open('a',encoding='utf-8') as f: f.write('\n'.join(lines)+'\n')


