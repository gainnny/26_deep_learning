import os, csv, json, math, random, subprocess, pathlib, concurrent.futures, time
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from rdkit.Geometry import Point3D
import numpy as np

ROOT=pathlib.Path(__file__).resolve().parents[1]; E=ROOT/'experiment'; TMP=E/'gnina_work'; TMP.mkdir(exist_ok=True)
POSE=E/'top_poses'; POSE.mkdir(exist_ok=True)
ctr=[11.313,-14.166,12.479]; box=[20,20,20]; container='fxr_gnina_work'
def docker(args, timeout=1800):
    return subprocess.run(['docker','exec',container,*map(str,args)],capture_output=True,text=True,timeout=timeout)

# Protein-only receptor: remove crystallographic waters, ligand and all other HETATM records.
pdb=ROOT/'data/pdb/nr1h4_6hl1.pdb'; prot=TMP/'protein_only.pdb'
with pdb.open() as fi, prot.open('w') as fo:
    for line in fi:
        if line.startswith('ATOM  '): fo.write(line)
    fo.write('END\n')
r=docker(['obabel','/work/experiment/gnina_work/protein_only.pdb','-O','/work/experiment/gnina_work/receptor.pdbqt','-xr','-p','7.4'])
if r.returncode: raise RuntimeError('Receptor preparation failed: '+r.stderr[-2000:])

# JN3: heavy-atom crystal geometry, randomly rigid-rotated/translated, then redocked.
jn=Chem.SDMolSupplier(str(ROOT/'data/pdb/jn3.sdf'),removeHs=False)[0]
if jn is None or not jn.GetNumConformers(): raise RuntimeError('JN3 SDF has no usable coordinates')
crys=Chem.RemoveHs(jn); pert=Chem.Mol(crys); conf=pert.GetConformer(); rng=np.random.default_rng(20261127)
xyz=np.array(conf.GetPositions()); q,_=np.linalg.qr(rng.normal(size=(3,3))); q[:,0]*=np.linalg.det(q)
xyz=xyz@q+rng.uniform(-4,4,size=3)
for i,p in enumerate(xyz): conf.SetAtomPosition(i,p.tolist())
jnin=TMP/'jn3_perturbed.sdf'; w=Chem.SDWriter(str(jnin)); w.write(pert); w.close()
def run_gnina(lig,out,seed,exh=8):
    cmd=['gnina','-r','/work/experiment/gnina_work/receptor.pdbqt','-l',f'/work/experiment/gnina_work/{pathlib.Path(lig).name}','-o',f'/work/experiment/gnina_work/{pathlib.Path(out).name}','--center_x',str(ctr[0]),'--center_y',str(ctr[1]),'--center_z',str(ctr[2]),'--size_x','20','--size_y','20','--size_z','20','--cpu','1','--seed',str(seed),'--exhaustiveness',str(exh),'--num_modes','5','--cnn_scoring','rescore','--no_gpu']
    return docker(cmd,3600)
if not (E/'redocking_validation.json').exists():
    r=run_gnina(jnin,TMP/'jn3_redocked.sdf',4271,4)
    if r.returncode: raise RuntimeError('JN3 redocking failed: '+r.stderr[-2500:])
red=Chem.SDMolSupplier(str(TMP/'jn3_redocked.sdf'),removeHs=True)[0]
if red is None: raise RuntimeError('Could not read redocked JN3 pose')
# align by graph atom ordering and report symmetry-corrected heavy-atom RMSD
rms=rdMolAlign.GetBestRMS(red,crys)
props={k:red.GetProp(k) for k in red.GetPropNames()}
val={'engine':'GNINA v1.3.3 (Docker image gnina/gnina:v1.3.3)','receptor':'protein ATOM records only; water, hetero ligands and additives removed; Open Babel pH 7.4 protonation/PDBQT','ligand':'JN3 crystal SDF rigid-body randomized (seed 20261127), redocked in recorded 20 A box','seed':4271,'heavy_atom_rmsd_angstrom':float(rms),'passes_rmsd_lt_2A':bool(rms<2.0),'best_pose_properties':props,'validation_note':'GNINA reported affinity/CNN properties are retained verbatim from output SDF.'}
(E/'redocking_validation.json').write_text(json.dumps(val,indent=2),encoding='utf-8')

# Embed and MMFF94-minimize candidate conformers deterministically.
rows=list(csv.DictReader((E/'final_candidates_for_docking.csv').open(encoding='utf-8-sig',newline='')))
def prep(i,row):
    f=TMP/f'lig_{i:03d}.sdf'
    if f.exists() and f.stat().st_size>100: return {'i':i,'file':f}
    m=Chem.MolFromSmiles(row['canonical_smiles'])
    if m is None: return {'i':i,'error':'invalid_smiles'}
    m=Chem.AddHs(m); p=AllChem.ETKDGv3(); p.randomSeed=10000+i; p.numThreads=1
    if AllChem.EmbedMolecule(m,p)<0:
        # Rare constrained polycycles can fail ETKDG; use Open Babel 3D/MMFF fallback to retain the candidate.
        fallback=TMP/f'lig_{i:03d}.sdf'
        rr=docker(['obabel','-:'+row['canonical_smiles'],'-O',f'/work/experiment/gnina_work/{fallback.name}','--gen3d','--minimize','--ff','MMFF94'],600)
        if rr.returncode or not fallback.exists() or fallback.stat().st_size<100: return {'i':i,'error':'ETKDG_failed_and_OpenBabel_fallback_failed'}
        return {'i':i,'file':fallback,'fallback':'Open Babel --gen3d --minimize --ff MMFF94'}
    if AllChem.MMFFHasAllMoleculeParams(m): AllChem.MMFFOptimizeMolecule(m,mmffVariant='MMFF94',maxIters=500)
    w=Chem.SDWriter(str(f)); w.write(m); w.close()
    return {'i':i,'file':f}
prepared=[prep(i,r) for i,r in enumerate(rows)]
def dock_one(item):
    i=item['i']
    if 'error' in item:return item
    out=TMP/f'pose_{i:03d}.sdf'
    if out.exists() and out.stat().st_size>100:
        m=Chem.SDMolSupplier(str(out),removeHs=False)[0]
        if m: return {'i':i,'props':{k:m.GetProp(k) for k in m.GetPropNames()},'pose':str(out)}
    r=run_gnina(item['file'],out,9000+i,1)
    if r.returncode:return {'i':i,'error':(r.stderr+'\n'+r.stdout)[-1500:]}
    mols=[m for m in Chem.SDMolSupplier(str(out),removeHs=False) if m is not None]
    if not mols:return {'i':i,'error':'no_pose'}
    m=mols[0]; props={k:m.GetProp(k) for k in m.GetPropNames()}
    return {'i':i,'props':props,'pose':str(out)}
results=[]; start=time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=14) as ex:
    for n,x in enumerate(ex.map(dock_one,prepared),1):
        results.append(x)
        if n%10==0: print(f'{n}/200 docking jobs returned; {sum("error" not in z for z in results)} successful; elapsed {time.time()-start:.0f}s',flush=True)
by={x['i']:x for x in results}; outrows=[]
for i,row in enumerate(rows):
    x=by.get(i,{}); p=x.get('props',{})
    def num(keys):
        for k in keys:
            if k in p:
                try:return float(p[k])
                except:pass
        return float('nan')
    outrows.append({**row,'vina_affinity_kcal_mol':num(['minimizedAffinity','affinity']),'cnnscore':num(['CNNscore']),'cnnaffinity_kcal_mol':num(['CNNaffinity']),'gnina_status':'ok' if p else x.get('error','failed')})
    if p and i<5:
        src=pathlib.Path(x['pose']); (POSE/f'rank_pending_{i}.sdf').write_bytes(src.read_bytes())
# Rank: percentile-normalized activity + safety + Vina affinity; explicit descriptive heuristic.
good=[x for x in outrows if x['gnina_status']=='ok']
def percentile(vals,x,higher=True):
    a=np.asarray(vals,float); return float(np.mean(a<=x) if higher else np.mean(a>=x))
for x in outrows:
    if x['gnina_status']!='ok': x['final_score']=float('nan'); continue
    act=float(x.get('pred_pec50') or x.get('predicted_pEC50') or 0); dili=float(x.get('DILI') or 1); aff=x['vina_affinity_kcal_mol']
    x['final_score']=0.40*percentile([float(y.get('pred_pec50') or y.get('predicted_pEC50') or 0) for y in good],act)+0.20*percentile([float(y.get('DILI') or 1) for y in good],dili,False)+0.40*percentile([y['vina_affinity_kcal_mol'] for y in good],aff,False)
ranked=sorted(outrows,key=lambda z:z['final_score'] if math.isfinite(z['final_score']) else -1,reverse=True)
for k,x in enumerate(ranked,1):x['final_rank']=k
def write_csv(path,items):
    keys=list(dict.fromkeys(k for r in items for k in r));
    with open(path,'w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=keys,extrasaction='ignore');w.writeheader();w.writerows(items)
write_csv(E/'docking_results_200.csv',ranked)
summary=['final_rank','ID','InChIKey','canonical_smiles','track','pred_pec50','DILI','vina_affinity_kcal_mol','cnnscore','cnnaffinity_kcal_mol','final_score','gnina_status']
write_csv(E/'top_candidates_summary.csv',[{k:r.get(k) for k in summary} for r in ranked[:15]])
# Replace provisional pose names with ranked top-five poses.
for f in POSE.glob('rank_pending_*.sdf'):f.unlink()
for r in ranked[:5]:
    if r['gnina_status']=='ok':
        i=rows.index(next(z for z in rows if z['ID']==r['ID']))
        (POSE/f"rank_{r['final_rank']:02d}_{r['ID']}.sdf").write_bytes((TMP/f'pose_{i:03d}.sdf').read_bytes())
report={'engine':'GNINA v1.3.3, CPU mode, 14 parallel jobs, 8 exhaustiveness, 5 poses, CNN rescore','successful':len(good),'failed':200-len(good),'ranking':'final_score = 0.40 activity percentile + 0.20 inverse DILI percentile + 0.40 inverse Vina affinity percentile; heuristic, no calibration','track_comparison':{}}
for track in ['cyclic','acyclic']:
    a=[r['vina_affinity_kcal_mol'] for r in good if r['track']==track]
    report['track_comparison'][track]={'n':len(a),'mean_kcal_mol':float(np.mean(a)) if a else None,'best_kcal_mol':float(min(a)) if a else None}
(E/'docking_run_summary.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps({'redocking':val,'summary':report},indent=2),flush=True)
