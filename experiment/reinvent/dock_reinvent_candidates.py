import concurrent.futures,csv,json,math,pathlib,subprocess,time
import numpy as np,pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

ROOT=pathlib.Path(__file__).resolve().parents[2]; E=ROOT/'experiment'; W=E/'reinvent'; TEMP=W/'gnina_work'; TEMP.mkdir(exist_ok=True); POSES=E/'top_poses'
ctr=(11.313,-14.166,12.479); box=(20,20,20); container='fxr_gnina_work'
passed=pd.read_csv(E/'reinvent_admet_pass.csv').sort_values('pred_pec50',ascending=False).head(30).reset_index(drop=True)
def docker(args,timeout=3600):return subprocess.run(['docker','exec',container,*map(str,args)],capture_output=True,text=True,timeout=timeout)
def make_lig(i,row):
    m0=Chem.MolFromSmiles(row['canonical_smiles'])
    if m0 is None:return {'i':i,'error':'invalid_smiles'}
    want={a.GetIdx():a.GetProp('_CIPCode') for a in m0.GetAtoms() if a.HasProp('_CIPCode')}
    m=Chem.AddHs(m0); params=AllChem.ETKDGv3(); params.randomSeed=41000+i; params.numThreads=1; params.maxIterations=100
    cid=AllChem.EmbedMolecule(m,params)
    if cid<0:
        # Some constrained ring systems require a different valid embedding; only accept a seed matching all input CIP labels.
        cid=-1
        for seed in range(51000+i,51040+i):
            m=Chem.AddHs(m0); p=AllChem.ETKDGv3(); p.randomSeed=seed; p.numThreads=1; p.maxIterations=100; p.enforceChirality=False
            if AllChem.EmbedMolecule(m,p)<0:continue
            Chem.AssignStereochemistryFrom3D(m)
            got={a.GetIdx():a.GetProp('_CIPCode') for a in m.GetAtoms() if a.HasProp('_CIPCode')}
            if got==want: cid=0; break
    if cid<0:return {'i':i,'error':'ETKDG_no_stereochemistry_consistent_conformer'}
    if AllChem.MMFFHasAllMoleculeParams(m):AllChem.MMFFOptimizeMolecule(m,mmffVariant='MMFF94',maxIters=500)
    f=TEMP/f'lig_{i:03d}.sdf'; w=Chem.SDWriter(str(f));w.write(m);w.close();return {'i':i,'file':f}
items=[make_lig(i,r) for i,r in passed.iterrows()]
def dock(item):
    i=item['i']
    if 'error' in item:return item
    inp=f'/work/experiment/reinvent/gnina_work/lig_{i:03d}.sdf'; out=f'/work/experiment/reinvent/gnina_work/pose_{i:03d}.sdf'
    cached=TEMP/f'pose_{i:03d}.sdf'
    if cached.exists() and cached.stat().st_size>100:
        ms=[m for m in Chem.SDMolSupplier(str(cached),removeHs=False) if m]
        if ms:return {'i':i,'props':{k:ms[0].GetProp(k) for k in ms[0].GetPropNames()},'pose':cached}
    args=['gnina','-r','/work/experiment/gnina_work/receptor.pdbqt','-l',inp,'-o',out,'--center_x',str(ctr[0]),'--center_y',str(ctr[1]),'--center_z',str(ctr[2]),'--size_x','20','--size_y','20','--size_z','20','--cpu','1','--seed',str(5100+i),'--exhaustiveness','8','--num_modes','5','--cnn_scoring','rescore','--no_gpu']
    r=docker(args)
    if r.returncode:return {'i':i,'error':(r.stderr+'\n'+r.stdout)[-2500:]}
    mols=[m for m in Chem.SDMolSupplier(str(TEMP/f'pose_{i:03d}.sdf'),removeHs=False) if m]
    if not mols:return {'i':i,'error':'no_pose'}
    m=mols[0];return {'i':i,'props':{k:m.GetProp(k) for k in m.GetPropNames()},'pose':TEMP/f'pose_{i:03d}.sdf'}
start=time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=14) as ex: results=list(ex.map(dock,items))
out=[]
for z in results:
    i=z['i']; row=passed.iloc[i].to_dict(); p=z.get('props',{})
    def val(names):
        for n in names:
            if n in p:
                try:return float(p[n])
                except:pass
        return np.nan
    out.append({**row,'vina_affinity_kcal_mol':val(['minimizedAffinity','affinity']),'cnnscore':val(['CNNscore']),'cnnaffinity_kcal_mol':val(['CNNaffinity']),'gnina_status':'ok' if p else z.get('error','failed'),'parent_105764_affinity_kcal_mol':-13.01826,'parent_142376_affinity_kcal_mol':-12.23412,'parent_191285_affinity_kcal_mol':-12.81461,'JN3_affinity_kcal_mol':-12.49946})
good=[r for r in out if r['gnina_status']=='ok']
def pct(vals,x,lower=False):return float(np.mean(np.asarray(vals)<=x) if not lower else np.mean(np.asarray(vals)>=x))
for r in out:
    if r['gnina_status']!='ok':r['final_score']=np.nan;continue
    r['final_score']=.4*pct([x['pred_pec50'] for x in good],r['pred_pec50'])+.2*pct([x['DILI'] for x in good],r['DILI'],True)+.4*pct([x['vina_affinity_kcal_mol'] for x in good],r['vina_affinity_kcal_mol'],True)
ranked=sorted(out,key=lambda x:x['final_score'] if math.isfinite(x['final_score']) else -1,reverse=True)
for rank,r in enumerate(ranked,1):r['final_rank']=rank; r['candidate_ID']=f'REINVENT_{rank:03d}'; r['affinity_delta_vs_parent105764_kcal_mol']=r['vina_affinity_kcal_mol']-(-13.01826)
for r in ranked[:3]:
    if r['gnina_status']=='ok':
        src=TEMP/f"pose_{passed.index[passed['InChIKey']==r['InChIKey']][0]:03d}.sdf"
        (POSES/f"reinvent_top{r['final_rank']}.sdf").write_bytes(src.read_bytes())
pd.DataFrame(ranked).to_csv(E/'reinvent_top_analogs.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(out).to_csv(W/'reinvent_gnina_top30_all.csv',index=False,encoding='utf-8-sig')
report={'input_admet_pass':int(len(passed)),'selected_for_docking':int(len(items)),'docked_successfully':len(good),'failed':len(items)-len(good),'engine':'GNINA v1.3.3, CPU, 14 workers, exhaustiveness 8, 5 poses, CNN rescore','parent_affinity_kcal_mol':{'105764':-13.01826,'142376':-12.23412,'191285':-12.81461,'JN3':-12.49946},'elapsed_seconds':round(time.time()-start,1),'dock_errors':[{'rank_input':z['i']+1,'error':z.get('error')} for z in results if 'error' in z]}
(W/'reinvent_gnina_summary.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report,indent=2),flush=True)
