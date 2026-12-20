import csv,json,time
from pathlib import Path
import numpy as np,pandas as pd
from rdkit import Chem,DataStructs,rdBase
from rdkit.Chem import AllChem,Descriptors,Lipinski,rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog,FilterCatalogParams
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Contrib.SA_Score import sascorer
from sklearn.model_selection import GroupShuffleSplit
from lightgbm import LGBMRegressor

ROOT=Path(__file__).resolve().parents[2]; E=ROOT/'experiment'; W=E/'reinvent'; t0=time.time()
raw=pd.read_csv(W/'reinvent_sampling_raw.csv')
smcol=next(c for c in raw.columns if c.lower() in {'smiles','canonical_smiles'})
inputcol=next((c for c in raw.columns if c.lower()=='input_smiles'),None)
nllcol=next((c for c in raw.columns if c.lower()=='nll'),None)
parents=pd.read_csv(E/'top_candidates_summary.csv')
parents=parents[parents.ID.astype(str).isin(['105764','142376','191285'])].copy()
parent_ids=parents.ID.astype(str).tolist(); parent_smiles=parents.canonical_smiles.tolist()
parent_mols=[Chem.MolFromSmiles(s) for s in parent_smiles]
parent_fps=[AllChem.GetMorganFingerprintAsBitVect(m,2,nBits=2048) for m in parent_mols]
catalog_params=FilterCatalogParams(); catalog_params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS_A); catalog_params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS_B); catalog_params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS_C)
catalog=FilterCatalog(catalog_params)
def feature(m):
    fp=AllChem.GetMorganFingerprintAsBitVect(m,2,nBits=2048); a=np.zeros(2048,dtype=np.uint8); DataStructs.ConvertToNumpyArray(fp,a)
    return np.r_[a,[Descriptors.MolWt(m),Descriptors.MolLogP(m),rdMolDescriptors.CalcTPSA(m),Lipinski.NumHDonors(m),Lipinski.NumHAcceptors(m),Lipinski.NumRotatableBonds(m)]].astype('float32')

# Reproduce the recorded scaffold split/model settings, then retain its 2D regressor in memory.
d=pd.read_csv(ROOT/'data/chembl_nr1h4_agonist_ec50.csv')
d['pchembl_median']=pd.to_numeric(d.pchembl_median,errors='coerce'); d=d[d.pchembl_median.notna()].copy().reset_index(drop=True)
xs=[]; ids=[]; groups=[]
for i,s in enumerate(d.canonical_smiles):
    m=Chem.MolFromSmiles(s)
    if m is None: continue
    xs.append(feature(m)); ids.append(i); groups.append(MurckoScaffold.MurckoScaffoldSmiles(mol=m))
d=d.iloc[ids].reset_index(drop=True); X=np.asarray(xs,dtype=np.float32); y=d.pchembl_median.to_numpy(float); g=np.asarray(groups)
tr,te=next(GroupShuffleSplit(n_splits=1,test_size=.2,random_state=42).split(X,y,g))
model=LGBMRegressor(n_jobs=14,random_state=42,verbosity=-1,n_estimators=600,learning_rate=.04,num_leaves=31).fit(X[tr],y[tr])

# Build exact-novelty set from ChEMBL and the frozen representative pool InChIKeys.
known=set()
pool=pd.read_csv(E/'selected_representatives.csv',usecols=['InChIKey'],dtype=str)
known.update(pool['InChIKey'].dropna().astype(str)); del pool
for s in pd.read_csv(ROOT/'data/chembl_nr1h4_agonist_ec50.csv',usecols=['canonical_smiles']).canonical_smiles.dropna():
    m=Chem.MolFromSmiles(s)
    if m is not None: known.add(Chem.MolToInchiKey(m))

valid=[]; seen=set(); duplicate=0; invalid=0; pains_reject=0; sa_reject=0; similarity_reject=0; known_reject=0
for ix,r in raw.iterrows():
    s=str(r[smcol]); m=Chem.MolFromSmiles(s)
    if m is None: invalid+=1; continue
    can=Chem.MolToSmiles(m,canonical=True,isomericSmiles=True); ik=Chem.MolToInchiKey(m)
    if can in seen: duplicate+=1; continue
    seen.add(can)
    pains=bool(catalog.HasMatch(m)); sa=float(sascorer.calculateScore(m)); fp=AllChem.GetMorganFingerprintAsBitVect(m,2,nBits=2048)
    sims=DataStructs.BulkTanimotoSimilarity(fp,parent_fps); sim=float(max(sims)); parent_index=int(np.argmax(sims))
    if pains: pains_reject+=1; continue
    if sa>4.5: sa_reject+=1; continue
    if not (0.4<=sim<=0.85): similarity_reject+=1; continue
    if ik in known: known_reject+=1; continue
    f=feature(m); pred=float(model.predict(f.reshape(1,-1))[0])
    raw_seed=str(r[inputcol]) if inputcol and pd.notna(r[inputcol]) else ''
    if raw_seed:
        sm=Chem.MolToSmiles(Chem.MolFromSmiles(raw_seed),canonical=True) if Chem.MolFromSmiles(raw_seed) else ''
        seed_id=parent_ids[parent_smiles.index(sm)] if sm in parent_smiles else parent_ids[parent_index]
    else: seed_id=parent_ids[parent_index]
    valid.append({'seed_parent_ID':seed_id,'input_smiles':parent_smiles[parent_ids.index(seed_id)],'generated_smiles':s,'canonical_smiles':can,'InChIKey':ik,'NLL':float(r[nllcol]) if nllcol and pd.notna(r[nllcol]) else np.nan,'SA_score':sa,'PAINS':pains,'max_seed_tanimoto':sim,'closest_parent_ID':parent_ids[parent_index],'pred_pec50':pred})

out=pd.DataFrame(valid)
if len(out): out=out.sort_values(['pred_pec50','max_seed_tanimoto'],ascending=[False,False]).reset_index(drop=True)
out.to_csv(E/'reinvent_generated_all.csv',index=False,encoding='utf-8-sig')
top=out.head(200).copy(); top.to_csv(E/'reinvent_active_top200.csv',index=False,encoding='utf-8-sig')
counts={'raw_generated':int(len(raw)),'valid_smiles':int(len(raw)-invalid),'invalid_smiles':int(invalid),'unique_canonical_valid':int(len(seen)),'duplicate_valid':int(duplicate),'PAINS_rejected':pains_reject,'SA_gt_4_5_rejected':sa_reject,'outside_seed_similarity_range_rejected':similarity_reject,'known_InChIKey_rejected':known_reject,'quality_similarity_novel_unique':int(len(out)),'validity_rate':float((len(raw)-invalid)/len(raw)) if len(raw) else 0,'uniqueness_rate_valid':float(len(seen)/(len(raw)-invalid)) if len(raw)>invalid else 0,'novelty_rate_after_all_filters':1.0,'novelty_definition':'exact InChIKey absent from data/chembl_nr1h4_agonist_ec50.csv and frozen experiment/selected_representatives.csv','active_top200':int(len(top)),'source_top3':parent_ids,'seed_similarity_range':[0.4,0.85],'model':'Morgan2048+RDKit6 LightGBM; reconstructed from recorded split/settings; no serialized model weights found','model_fit_n':int(len(tr)),'rdkit':rdBase.rdkitVersion,'elapsed_seconds':round(time.time()-t0,2)}
(W/'reinvent_generation_qc.json').write_text(json.dumps(counts,indent=2),encoding='utf-8')
print(json.dumps(counts,indent=2),flush=True)
