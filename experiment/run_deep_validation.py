import csv, json, math, pathlib, subprocess, time
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen
ROOT=pathlib.Path.cwd(); E=ROOT/'experiment'; W=E/'flexible_docking_work'; W.mkdir(exist_ok=True)
rig=pd.read_csv(E/'docking_results_200.csv'); rein=pd.read_csv(E/'reinvent_top_analogs.csv')
rows=[]
for source,df,idcol in [('parent_200',rig,'ID'),('reinvent_top30',rein,'candidate_ID')]:
 for _,r in df.iterrows():
  m=Chem.MolFromSmiles(str(r.canonical_smiles))
  if m is None: raise ValueError(f'Invalid SMILES {source}:{r[idcol]}')
  ha=m.GetNumHeavyAtoms(); lp=Crippen.MolLogP(m); aff=float(r.vina_affinity_kcal_mol); pec=float(r.pred_pec50)
  rows.append({'source':source,'candidate_ID':str(r[idcol]),'canonical_smiles':r.canonical_smiles,'heavy_atom_count':ha,'MolLogP':lp,'gnina_affinity_kcal_mol':aff,'pred_pec50':pec,'LE_kcal_mol_per_heavy_atom':-aff/ha,'LE_ge_0_30':(-aff/ha)>=.30,'LLE':pec-lp,'molecular_weight':Descriptors.MolWt(m),'rdkit_MolLogP_input_column':r.get('logP')})
jn=Chem.SDMolSupplier(str(ROOT/'data/pdb/jn3.sdf'),removeHs=False)[0]
if jn is None: raise ValueError('Cannot parse JN3 SDF')
jn=Chem.RemoveHs(jn); js=Chem.MolToSmiles(jn,canonical=True); jha=jn.GetNumHeavyAtoms(); jlp=Crippen.MolLogP(jn)
jnrig=float(json.loads((E/'redocking_validation.json').read_text())['best_pose_properties']['minimizedAffinity'])
rows.append({'source':'control','candidate_ID':'JN3','canonical_smiles':js,'heavy_atom_count':jha,'MolLogP':jlp,'gnina_affinity_kcal_mol':jnrig,'pred_pec50':math.nan,'LE_kcal_mol_per_heavy_atom':-jnrig/jha,'LE_ge_0_30':(-jnrig/jha)>=.30,'LLE':math.nan,'molecular_weight':Descriptors.MolWt(jn),'rdkit_MolLogP_input_column':math.nan})
pd.DataFrame(rows).to_csv(E/'ligand_efficiency_analysis.csv',index=False,encoding='utf-8-sig')
selected=[]
for cid,path in [('JN3',E/'gnina_work/jn3_redocked.sdf'),('105764',E/'top_poses/rank_01_105764.sdf'),('142376',E/'top_poses/rank_02_142376.sdf'),('191285',E/'top_poses/rank_03_191285.sdf'),('REINVENT_001',E/'top_poses/reinvent_top1.sdf'),('REINVENT_002',E/'top_poses/reinvent_top2.sdf'),('REINVENT_003',E/'top_poses/reinvent_top3.sdf')]:
 mols=[m for m in Chem.SDMolSupplier(str(path),removeHs=False) if m]
 if not mols: raise ValueError(f'No ligand poses: {path}')
 single=W/f'{cid}_input.sdf'; w=Chem.SDWriter(str(single)); w.write(mols[0]); w.close(); selected.append((cid,single))
rigidmap={'JN3':jnrig}
for _,r in rig.iterrows(): rigidmap[str(r.ID)]=float(r.vina_affinity_kcal_mol)
for _,r in rein.iterrows(): rigidmap[str(r.candidate_ID)]=float(r.vina_affinity_kcal_mol)
records=[]; ctr=(11.313,-14.166,12.479)
for i,(cid,inp) in enumerate(selected):
 out=W/f'{cid}_flex.sdf'; log=W/f'{cid}_gnina.log'
 rel=inp.relative_to(ROOT).as_posix(); outrel=out.relative_to(ROOT).as_posix()
 cmd=['docker','exec','fxr_gnina_work','gnina','-r','/work/experiment/flexible_docking_work/receptor_flex.pdbqt','-l',f'/work/{rel}','-o',f'/work/{outrel}','--center_x',str(ctr[0]),'--center_y',str(ctr[1]),'--center_z',str(ctr[2]),'--size_x','24','--size_y','24','--size_z','24','--cpu','1','--seed',str(7300+i),'--exhaustiveness','1','--num_modes','1','--cnn_scoring','rescore','--no_gpu','--local_only','--flexdist','3.5','--flexdist_ligand',f'/work/{rel}']
 t=time.time(); p=subprocess.run(cmd,capture_output=True,text=True,timeout=3600); log.write_text(p.stdout+chr(10)+'--- STDERR ---'+chr(10)+p.stderr,encoding='utf-8')
 if p.returncode: raise RuntimeError(f'{cid} flexible GNINA failed ({p.returncode}): {(p.stderr+p.stdout)[-3000:]}')
 mols=[m for m in Chem.SDMolSupplier(str(out),removeHs=False) if m]
 if not mols: raise RuntimeError(f'{cid}: no output pose')
 props={k:mols[0].GetProp(k) for k in mols[0].GetPropNames()}; fa=float(props.get('minimizedAffinity',props.get('affinity','nan')))
 records.append({'candidate_ID':cid,'rigid_affinity_kcal_mol':rigidmap[cid],'flexible_affinity_kcal_mol':fa,'delta_flexible_minus_rigid_kcal_mol':fa-rigidmap[cid],'flexdist_A':3.5,'flexible_residues':next((line.split(':',1)[1].strip() for line in p.stdout.splitlines() if line.startswith('Flexible residues:')),''),'gnina_version':'v1.3.3','gnina_status':'ok','seed':7300+i,'exhaustiveness':1,'num_modes':1,'elapsed_seconds':round(time.time()-t,2),'gnina_properties':json.dumps(props,ensure_ascii=False)})
 pd.DataFrame(records).to_csv(E/'flexible_docking_validation.csv',index=False,encoding='utf-8-sig')
 print(f'{cid}: rigid={rigidmap[cid]:.3f}; flexible={fa:.3f}; delta={fa-rigidmap[cid]:+.3f}',flush=True)

