import os,sys,json,time
from pathlib import Path
import numpy as np,pandas as pd
from rdkit import Chem,DataStructs,rdBase
from rdkit.Chem import AllChem,Descriptors,Lipinski,rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.model_selection import GroupShuffleSplit
from sklearn.metrics import mean_absolute_error,mean_squared_error,r2_score,roc_auc_score,average_precision_score,f1_score
from lightgbm import LGBMRegressor,LGBMClassifier
import lightgbm,sklearn,torch,transformers,matplotlib.pyplot as plt
from transformers import AutoTokenizer,AutoModel
R=Path(__file__).resolve().parents[1]; E=R/'experiment'; names=['activity_model_metrics.csv','activity_model_info.json','active_candidates_for_admet.csv','counts_activity.csv','fig3_activity_distribution.png']
for n in names:
 if (E/n).exists(): raise FileExistsError(E/n)
t0=time.time(); jobs=14
def feat(s):
 m=Chem.MolFromSmiles(s)
 if m is None:return None,None
 fp=AllChem.GetMorganFingerprintAsBitVect(m,2,nBits=2048); a=np.zeros(2048,dtype=np.uint8); DataStructs.ConvertToNumpyArray(fp,a)
 return np.r_[a,[Descriptors.MolWt(m),Descriptors.MolLogP(m),rdMolDescriptors.CalcTPSA(m),Lipinski.NumHDonors(m),Lipinski.NumHAcceptors(m),Lipinski.NumRotatableBonds(m)]],m
def scaff(s):
 m=Chem.MolFromSmiles(s); return MurckoScaffold.MurckoScaffoldSmiles(mol=m) if m else ''
def bert(ss):
 mid=os.getenv('CHEMBERTA_MODEL','seyonec/ChemBERTa-zinc-base-v1'); tok=AutoTokenizer.from_pretrained(mid); mod=AutoModel.from_pretrained(mid); mod.eval(); dev='cuda' if torch.cuda.is_available() else 'cpu'; mod.to(dev); out=[]
 with torch.no_grad():
  for i in range(0,len(ss),128):
   b=tok(ss[i:i+128],padding=True,truncation=True,max_length=256,return_tensors='pt').to(dev); h=mod(**b).last_hidden_state; mask=b['attention_mask'].unsqueeze(-1); out.append(((h*mask).sum(1)/mask.sum(1).clamp(min=1)).cpu().numpy().astype('float32'))
 return np.vstack(out),mid,dev
d=pd.read_csv(R/'data/chembl_nr1h4_agonist_ec50.csv'); d['pchembl_median']=pd.to_numeric(d.pchembl_median,errors='coerce'); d=d[d.pchembl_median.notna()].copy().reset_index(drop=True)
xx=[]; ix=[]
for i,s in enumerate(d.canonical_smiles):
 x,_=feat(s)
 if x is not None:xx.append(x);ix.append(i)
d=d.iloc[ix].reset_index(drop=True); X=np.asarray(xx,dtype='float32'); y=d.pchembl_median.to_numpy(float); c=(y>=6).astype(int); g=np.array([scaff(s) for s in d.canonical_smiles]); tr,te=next(GroupShuffleSplit(n_splits=1,test_size=.2,random_state=42).split(X,y,g)); overlap=set(g[tr])&set(g[te]); assert not overlap
if len(set(c[tr]))<2 or len(set(c[te]))<2:raise ValueError('Both classes must appear in train and test')
r1=LGBMRegressor(n_jobs=jobs,random_state=42,verbosity=-1,n_estimators=600,learning_rate=.04,num_leaves=31).fit(X[tr],y[tr]); c1=LGBMClassifier(n_jobs=jobs,random_state=42,verbosity=-1,n_estimators=600,learning_rate=.04,num_leaves=31).fit(X[tr],c[tr]); p1=r1.predict(X[te]); q1=c1.predict_proba(X[te])[:,1]
emb,mid,dev=bert(d.canonical_smiles.tolist()); H=np.column_stack((emb,X[:,2048:])); r2=LGBMRegressor(n_jobs=jobs,random_state=42,verbosity=-1,n_estimators=500,learning_rate=.04,num_leaves=31).fit(H[tr],y[tr]); c2=LGBMClassifier(n_jobs=jobs,random_state=42,verbosity=-1,n_estimators=500,learning_rate=.04,num_leaves=31).fit(H[tr],c[tr]); p2=r2.predict(H[te]); q2=c2.predict_proba(H[te])[:,1]
rows=[]
for name,p,q in [('Morgan2048+RDKit6+LightGBM',p1,q1),('ChemBERTa+RDKit6+LightGBM',p2,q2)]:rows.append(dict(model=name,MAE=mean_absolute_error(y[te],p),RMSE=mean_squared_error(y[te],p)**.5,R2=r2_score(y[te],p),ROC_AUC=roc_auc_score(c[te],q),PR_AUC=average_precision_score(c[te],q),F1=f1_score(c[te],q>=.5)))
mol=Chem.SDMolSupplier(str(R/'data/pdb/jn3.sdf'),removeHs=True)[0]; js=Chem.MolToSmiles(mol); jx,_=feat(js); je,_,_=bert([js]); j1=float(r1.predict(jx.reshape(1,-1))[0]); j2=float(r2.predict(np.column_stack((je,jx[2048:].reshape(1,-1))))[0]);
for row in rows:row['JN3_predicted_pEC50']=j1 if row['model'].startswith('Morgan') else j2
pd.DataFrame(rows).to_csv(E/names[0],index=False)
# full candidate predictions via bounded CSV chunks; 14-core LightGBM prediction
stage=E/'activity_predictions_staging.csv';
if stage.exists():raise FileExistsError(stage)
for ch in pd.read_csv(E/'selected_representatives.csv',chunksize=20000):
 fs=[]; valid=[]
 for s in ch.canonical_smiles:
  f,_=feat(s); valid.append(f is not None); fs.append(f if f is not None else np.zeros(2054,dtype='float32'))
 xx=np.asarray(fs,dtype='float32'); ch['predicted_pEC50']=r1.predict(xx); ch['predicted_active_probability']=c1.predict_proba(xx)[:,1]; ch['valid_smiles']=valid; ch.to_csv(stage,index=False,mode='a',header=not stage.exists())
z=pd.read_csv(stage); elig=z[(z.predicted_pEC50>=6)&z.valid_smiles]; top=elig.nlargest(10000,'predicted_pEC50').copy(); top['selection_reason']='global_top'; ac=elig[elig.track.astype(str).str.contains('acyclic|track.?b',case=False,regex=True)]; quota=ac.nlargest(500,'predicted_pEC50'); add=quota[~quota.ID.isin(top.ID)].copy(); add['selection_reason']='track_b_quota'; sel=pd.concat([top,add],ignore_index=True)
e2,_,_=bert(sel.canonical_smiles.tolist()); px=[]
for s in sel.canonical_smiles:px.append(feat(s)[0][2048:])
sel['chemberta_predicted_pEC50']=r2.predict(np.column_stack((e2,np.asarray(px,dtype='float32')))); sel['ensemble_mean_pEC50']=(sel.predicted_pEC50+sel.chemberta_predicted_pEC50)/2; sel.to_csv(E/names[2],index=False)
pd.DataFrame([['representatives_input',len(z)],['valid_smiles_scored',int(z.valid_smiles.sum())],['pEC50_ge_6',len(elig)],['global_top_selected',len(top)],['track_b_quota_added',len(add)],['admet_pool_final',len(sel)]],columns=['stage','count']).to_csv(E/names[3],index=False)
mae=rows[0]['MAE']; plt.figure(figsize=(10,6)); plt.hist(z.predicted_pEC50,bins=80,color='#417a8b'); plt.axvline(6,color='crimson',label='pEC50 = 6'); plt.axvspan(6-mae,6+mae,color='grey',alpha=.25,label=f'+/- MAE {mae:.2f}'); plt.xlabel('Predicted pEC50'); plt.ylabel('Count'); plt.legend(); plt.tight_layout(); plt.savefig(E/names[4],dpi=180); plt.close()
info=dict(pchembl_valid_rows=len(d),train_n=len(tr),test_n=len(te),scaffolds=len(set(g)),train_scaffolds=len(set(g[tr])),test_scaffolds=len(set(g[te])),test_scaffold_overlap=len(overlap),seed=42,split='Bemis-Murcko group 80/20',pEC50_range=[float(y.min()),float(y.max())],model1='Morgan radius 2 2048-bit + MW,cLogP,TPSA,HBD,HBA,RotBonds; LightGBM n_jobs=14',model2=mid+' mean pooled embeddings + RDKit6; LightGBM',batch_size=128,device=dev,versions=dict(python=sys.version,rdkit=rdBase.rdkitVersion,lightgbm=lightgbm.__version__,torch=torch.__version__,transformers=transformers.__version__,sklearn=sklearn.__version__),JN3_smiles=js,JN3_model1_pEC50=j1,JN3_model2_pEC50=j2,limitations='Assay-specific small dataset; scaffold extrapolation and candidate domain shift limit calibration; not experimental potency.',elapsed_seconds=time.time()-t0,all_candidate_count=len(z),eligible_count=len(elig),admet_count=len(sel),metrics=rows)
(E/names[1]).write_text(json.dumps(info,indent=2),encoding='utf8'); stage.unlink(); print(json.dumps(info,indent=2)); print(pd.DataFrame(rows).to_string(index=False)); print('ADMET pass:',len(sel),'eligible:',len(elig),'Track B additions:',len(add))
