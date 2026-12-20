import os,sys,json,time,math,warnings,shutil
from pathlib import Path
import numpy as np,pandas as pd
from rdkit import Chem,DataStructs,rdBase
from rdkit.Chem import AllChem,Descriptors,Lipinski,rdMolDescriptors,MACCSkeys
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.model_selection import GroupShuffleSplit,GroupKFold
from sklearn.metrics import mean_absolute_error,mean_squared_error,r2_score,roc_auc_score,average_precision_score,f1_score
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LinearRegression
from scipy.optimize import minimize
from lightgbm import LGBMRegressor
from catboost import CatBoostRegressor
from xgboost import XGBRegressor
import lightgbm,catboost,xgboost,optuna,sklearn,torch,transformers
from transformers import AutoTokenizer,AutoModel
from torch.utils.data import DataLoader,TensorDataset
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore'); optuna.logging.set_verbosity(optuna.logging.WARNING)
ROOT=Path(__file__).resolve().parents[1]; E=ROOT/'experiment'; T0=time.time(); SEED=42; THREADS=14
morgan_gen=AllChem.GetMorganGenerator(radius=2,fpSize=2048)
for nm in ['activity_model_comparison_full.csv','fig3b_model_comparison.png','fig3c_ensemble_distribution.png','modeling_rationale.json']:
 if (E/nm).exists(): raise FileExistsError(f'Preserving existing file: {E/nm}')
src=pd.read_csv(ROOT/'data/chembl_nr1h4_agonist_ec50.csv'); src['pchembl_median']=pd.to_numeric(src.pchembl_median,errors='coerce'); src=src[src.pchembl_median.notna()].copy().reset_index(drop=True)
def molfor(s):
 try:return Chem.MolFromSmiles(s)
 except:return None
mols=[molfor(s) for s in src.canonical_smiles]; ok=[i for i,m in enumerate(mols) if m is not None]; src=src.iloc[ok].reset_index(drop=True); mols=[mols[i] for i in ok]; y=src.pchembl_median.to_numpy(float); active=(y>=6).astype(int)
base=[]; expanded=[]; scaff=[]; desc_names=[n for n,_ in Descriptors.descList]; desc_fns=[f for _,f in Descriptors.descList]
for s,m in zip(src.canonical_smiles,mols):
 fp=morgan_gen.GetFingerprint(m); a=np.zeros(2048,dtype=np.float32); DataStructs.ConvertToNumpyArray(fp,a)
 core=np.array([Descriptors.MolWt(m),Descriptors.MolLogP(m),rdMolDescriptors.CalcTPSA(m),Lipinski.NumHDonors(m),Lipinski.NumHAcceptors(m),Lipinski.NumRotatableBonds(m)],dtype=np.float32); base.append(np.r_[a,core])
 mac=MACCSkeys.GenMACCSKeys(m); ma=np.zeros(167,dtype=np.float32); DataStructs.ConvertToNumpyArray(mac,ma); ma=ma[1:]
 vals=[]
 for fn in desc_fns:
  try: vals.append(fn(m))
  except Exception: vals.append(np.nan)
 expanded.append(np.r_[a,ma,np.asarray(vals,dtype=np.float64)]); scaff.append(MurckoScaffold.MurckoScaffoldSmiles(mol=m))
Xb=np.asarray(base,dtype=np.float32); Xe=np.asarray(expanded,dtype=np.float64); groups=np.asarray(scaff)
tr,te=next(GroupShuffleSplit(n_splits=1,test_size=.2,random_state=SEED).split(Xb,y,groups)); overlap=set(groups[tr])&set(groups[te]); assert len(overlap)==0 and len(set(groups[te]))==240
if len(src)!=2937: print('NOTE valid labeled rows',len(src),'(source has 2,993 structures including unlabeled records)')

# train-only winsorization and median imputation, independently refit in each inner fold.
class Prep:
 def fit(self,x):
  z=np.asarray(x,dtype=float); z[~np.isfinite(z)]=np.nan
  with warnings.catch_warnings():
   warnings.simplefilter('ignore'); self.lo=np.nanpercentile(z,0.5,axis=0); self.hi=np.nanpercentile(z,99.5,axis=0)
  self.lo=np.where(np.isfinite(self.lo),self.lo,-1e6); self.hi=np.where(np.isfinite(self.hi),self.hi,1e6); self.hi=np.maximum(self.hi,self.lo)
  z=np.clip(z,self.lo,self.hi); med=np.nanmedian(z,axis=0); self.med=np.where(np.isfinite(med),med,0.0); return self
 def transform(self,x):
  z=np.asarray(x,dtype=float).copy(); z[~np.isfinite(z)]=np.nan; z=np.clip(z,self.lo,self.hi); bad=np.isnan(z); z[bad]=np.broadcast_to(self.med,z.shape)[bad]; return np.nan_to_num(z,nan=0,posinf=1e6,neginf=-1e6).astype(np.float32)

def build_model(kind,trial=None,params=None):
 if params is None:
  if kind=='lgb':
   params=dict(n_estimators=trial.suggest_int('n_estimators',250,850),learning_rate=trial.suggest_float('learning_rate',.015,.12,log=True),num_leaves=trial.suggest_int('num_leaves',15,63),max_depth=trial.suggest_int('max_depth',4,10),min_child_samples=trial.suggest_int('min_child_samples',10,60),subsample=trial.suggest_float('subsample',.65,1),colsample_bytree=trial.suggest_float('colsample_bytree',.65,1),reg_lambda=trial.suggest_float('reg_lambda',1e-4,20,log=True))
   return LGBMRegressor(**params,n_jobs=THREADS,random_state=SEED,verbosity=-1,subsample_freq=1)
  if kind=='cat':
   params=dict(iterations=trial.suggest_int('iterations',250,850),depth=trial.suggest_int('depth',4,8),learning_rate=trial.suggest_float('learning_rate',.015,.12,log=True),l2_leaf_reg=trial.suggest_float('l2_leaf_reg',.05,20,log=True),random_strength=trial.suggest_float('random_strength',.1,2))
   return CatBoostRegressor(**params,thread_count=THREADS,random_seed=SEED,verbose=False,allow_writing_files=False,loss_function='MAE')
  params=dict(n_estimators=trial.suggest_int('n_estimators',250,850),max_depth=trial.suggest_int('max_depth',3,9),learning_rate=trial.suggest_float('learning_rate',.015,.12,log=True),subsample=trial.suggest_float('subsample',.65,1),colsample_bytree=trial.suggest_float('colsample_bytree',.65,1),reg_lambda=trial.suggest_float('reg_lambda',.01,20,log=True),reg_alpha=trial.suggest_float('reg_alpha',1e-5,10,log=True),min_child_weight=trial.suggest_float('min_child_weight',1,10))
  return XGBRegressor(**params,n_jobs=THREADS,random_state=SEED,verbosity=0,objective='reg:absoluteerror',tree_method='hist')
 if kind=='lgb':return LGBMRegressor(**params,n_jobs=THREADS,random_state=SEED,verbosity=-1,subsample_freq=1)
 if kind=='cat':return CatBoostRegressor(**params,thread_count=THREADS,random_seed=SEED,verbose=False,allow_writing_files=False,loss_function='MAE')
 return XGBRegressor(**params,n_jobs=THREADS,random_state=SEED,verbosity=0,objective='reg:absoluteerror',tree_method='hist')

# Existing baseline models retrained on the exact historical split, for parity points.
baseprep=Prep().fit(Xb[tr]); Xtrb=baseprep.transform(Xb[tr]); Xteb=baseprep.transform(Xb[te])
bl=LGBMRegressor(n_jobs=THREADS,random_state=SEED,verbosity=-1,n_estimators=600,learning_rate=.04,num_leaves=31).fit(Xtrb,y[tr]); pred_bl=bl.predict(Xteb)
# Baseline 2: cached ChemBERTa embeddings + RDKit6 LightGBM, matching previous representation.
MODEL_ID='seyonec/ChemBERTa-zinc-base-v1'; tokenizer=AutoTokenizer.from_pretrained(MODEL_ID); encoder=AutoModel.from_pretrained(MODEL_ID); encoder.eval(); device='cuda' if torch.cuda.is_available() else 'cpu'; encoder.to(device); torch.set_num_threads(THREADS)
def embed(smiles,batch=128,model=encoder,tok=tokenizer):
 out=[]; model.eval()
 with torch.no_grad():
  for j in range(0,len(smiles),batch):
   b=tok(smiles[j:j+batch],padding=True,truncation=True,max_length=256,return_tensors='pt').to(device); h=model(**b).last_hidden_state; mask=b['attention_mask'].unsqueeze(-1); out.append(((h*mask).sum(1)/mask.sum(1).clamp(min=1)).cpu().numpy().astype(np.float32))
 return np.vstack(out)
emb=embed(src.canonical_smiles.tolist()); Xbhy=np.column_stack((emb,Xb[:,2048:])); bp=Prep().fit(Xbhy[tr]); Xbhytr=bp.transform(Xbhy[tr]); Xbhyte=bp.transform(Xbhy[te]); bl2=LGBMRegressor(n_jobs=THREADS,random_state=SEED,verbosity=-1,n_estimators=500,learning_rate=.04,num_leaves=31).fit(Xbhytr,y[tr]); pred_bl2=bl2.predict(Xbhyte)

# Experiment A: expanded descriptors, fixed screening LightGBM.
ap=Prep().fit(Xe[tr]); Xtr=ap.transform(Xe[tr]); Xte=ap.transform(Xe[te]); modelA=LGBMRegressor(n_jobs=THREADS,random_state=SEED,verbosity=-1,n_estimators=600,learning_rate=.04,num_leaves=31).fit(Xtr,y[tr]); predA=modelA.predict(Xte)

# 5-fold scaffold CV, Optuna 20 trials per learner; all preprocessing refit inside fold.
inner=GroupKFold(n_splits=5); foldlist=list(inner.split(Xe[tr],y[tr],groups[tr])); best={}; studies={}
def objective(kind,trial):
 build_model(kind,trial); pars=dict(trial.params); scores=[]
 for ii,vv in foldlist:
  prep=Prep().fit(Xe[tr][ii]); xi=prep.transform(Xe[tr][ii]); xv=prep.transform(Xe[tr][vv]); mdl=build_model(kind,params=pars); mdl.fit(xi,y[tr][ii]); scores.append(mean_absolute_error(y[tr][vv],mdl.predict(xv)))
 return float(np.mean(scores))
for kind in ['lgb','cat','xgb']:
 st=optuna.create_study(direction='minimize',sampler=optuna.samplers.TPESampler(seed=SEED)); st.optimize(lambda t:objective(kind,t),n_trials=20,show_progress_bar=False); studies[kind]=st; best[kind]=st.best_params; print('TUNED',kind,round(st.best_value,5),flush=True)
# Refit CV predictions with selected settings, fit convex nonnegative blend weights, then train full-train models.
oof=np.zeros((len(tr),3),dtype=float); final_models=[]
for k,kind in enumerate(['lgb','cat','xgb']):
 for ii,vv in foldlist:
  pp=Prep().fit(Xe[tr][ii]); mdl=build_model(kind,params=best[kind]); mdl.fit(pp.transform(Xe[tr][ii]),y[tr][ii]); oof[vv,k]=mdl.predict(pp.transform(Xe[tr][vv]))
 pp=Prep().fit(Xe[tr]); mdl=build_model(kind,params=best[kind]); mdl.fit(pp.transform(Xe[tr]),y[tr]); final_models.append((mdl,pp))
def blend_loss(w):return mean_absolute_error(y[tr],oof@w)
opt=minimize(blend_loss,np.ones(3)/3,bounds=[(0,1)]*3,constraints=[{'type':'eq','fun':lambda w:np.sum(w)-1}],method='SLSQP'); weights=np.maximum(opt.x,0); weights=weights/weights.sum()
test_tree=np.column_stack([mdl.predict(pp.transform(Xe[te])) for mdl,pp in final_models]); predB=test_tree@weights

# Experiment C: fine-tune only last ChemBERTa encoder block and a regression head for 4 epochs.
for p in encoder.parameters():p.requires_grad=False
enc_layers=encoder.encoder.layer
for p in enc_layers[-1].parameters():p.requires_grad=True
class Regressor(torch.nn.Module):
 def __init__(self,base):
  super().__init__(); self.base=base; self.head=torch.nn.Sequential(torch.nn.Dropout(.1),torch.nn.Linear(base.config.hidden_size,1))
 def forward(self,input_ids,attention_mask):
  o=self.base(input_ids=input_ids,attention_mask=attention_mask).last_hidden_state; mask=attention_mask.unsqueeze(-1); pooled=(o*mask).sum(1)/mask.sum(1).clamp(min=1); return self.head(pooled).squeeze(-1)
finetune=Regressor(encoder).to(device); enc=tokenizer(src.canonical_smiles.tolist(),padding=True,truncation=True,max_length=256,return_tensors='pt'); ids=enc['input_ids']; masks=enc['attention_mask']; torch.manual_seed(SEED)
train_ds=TensorDataset(ids[tr],masks[tr],torch.tensor(y[tr],dtype=torch.float32)); loader=DataLoader(train_ds,batch_size=32,shuffle=True,generator=torch.Generator().manual_seed(SEED)); optC=torch.optim.AdamW([p for p in finetune.parameters() if p.requires_grad],lr=2e-5,weight_decay=.01); lossfn=torch.nn.MSELoss(); finetune.train(); epoch_losses=[]
for ep in range(4):
 losses=[]
 for bi,bm,by in loader:
  bi=bi.to(device); bm=bm.to(device); by=by.to(device); optC.zero_grad(set_to_none=True); pr=finetune(bi,bm); loss=lossfn(pr,by); loss.backward(); torch.nn.utils.clip_grad_norm_([p for p in finetune.parameters() if p.requires_grad],1.0); optC.step(); losses.append(float(loss.detach().cpu()))
 epoch_losses.append(float(np.mean(losses))); print('FINETUNE_EPOCH',ep+1,round(epoch_losses[-1],5),flush=True)
def predict_finetuned(idx):
 finetune.eval(); out=[]
 with torch.no_grad():
  for j in range(0,len(idx),32):
   ix=idx[j:j+32]; out.extend(finetune(ids[ix].to(device),masks[ix].to(device)).cpu().numpy().tolist())
 return np.asarray(out)
predC=predict_finetuned(te); predHybrid=(predB+predC)/2

def class_metrics(yt,yp):
 lab=(yt>=6).astype(int); return dict(ROC_AUC=roc_auc_score(lab,yp),PR_AUC=average_precision_score(lab,yp),F1=f1_score(lab,yp>=6))
def metrics(name,yp):
 dct=dict(model=name,MAE=mean_absolute_error(y[te],yp),RMSE=mean_squared_error(y[te],yp)**.5,R2=r2_score(y[te],yp)); dct.update(class_metrics(y[te],yp)); return dct
# Preserve historical baseline metric rows as published, adding values from the same split for new models.
old=pd.read_csv(E/'activity_model_metrics.csv'); baseline=[]
for row in old.to_dict('records'):
 baseline.append(dict(model=row['model'],MAE=row['MAE'],RMSE=row['RMSE'],R2=row['R2'],ROC_AUC=row['ROC_AUC'],PR_AUC=row['PR_AUC'],F1=row['F1'],JN3_predicted_pEC50=row['JN3_predicted_pEC50'],evaluation='historical dedicated regression/classifier heads; same scaffold split'))
jn3=Chem.SDMolSupplier(str(ROOT/'data/pdb/jn3.sdf'),removeHs=True)[0]; js=Chem.MolToSmiles(jn3); jfp=morgan_gen.GetFingerprint(jn3); ja=np.zeros(2048,dtype=np.float32); DataStructs.ConvertToNumpyArray(jfp,ja); jcore=np.array([Descriptors.MolWt(jn3),Descriptors.MolLogP(jn3),rdMolDescriptors.CalcTPSA(jn3),Lipinski.NumHDonors(jn3),Lipinski.NumHAcceptors(jn3),Lipinski.NumRotatableBonds(jn3)],dtype=np.float32); jmacc=MACCSkeys.GenMACCSKeys(jn3); jma=np.zeros(167,dtype=np.float32); DataStructs.ConvertToNumpyArray(jmacc,jma); jdesc=[]
for fn in desc_fns:
 try:jdesc.append(fn(jn3))
 except:jdesc.append(np.nan)
jXe=np.r_[ja,jma[1:],jdesc].reshape(1,-1); jn3A=float(modelA.predict(ap.transform(jXe))[0]); jn3B=float(sum(w*mdl.predict(pp.transform(jXe))[0] for w,(mdl,pp) in zip(weights,final_models)))
je=embed([js]); jhy=bp.transform(np.column_stack((je,jcore.reshape(1,-1)))); jn3base2=float(bl2.predict(jhy)[0]); jids=tokenizer([js],padding=True,truncation=True,max_length=256,return_tensors='pt'); finetune.eval()
with torch.no_grad():jn3C=float(finetune(jids['input_ids'].to(device),jids['attention_mask'].to(device)).cpu().item())
jn3H=(jn3B+jn3C)/2
newpreds={'Expanded LightGBM':predA,'Optuna Tree Ensemble':predB,'Fine-tuned ChemBERTa':predC,'Final Hybrid Ensemble (B+C)':predHybrid}
newjn3={'Expanded LightGBM':jn3A,'Optuna Tree Ensemble':jn3B,'Fine-tuned ChemBERTa':jn3C,'Final Hybrid Ensemble (B+C)':jn3H}
allrows=baseline
for name,p in newpreds.items():
 row=metrics(name,p); row['JN3_predicted_pEC50']=newjn3[name]; row['evaluation']='same 722 held-out compounds; 240 held-out Bemis-Murcko scaffolds; regression score threshold 6 for classification'; allrows.append(row)
comp=pd.DataFrame(allrows); comp.to_csv(E/'activity_model_comparison_full.csv',index=False)

# Candidate prediction of final tree ensemble, tuned ChemBERTa and 50:50 hybrid; back up was made before this script.
candpath=E/'active_candidates_for_admet.csv'; cand=pd.read_csv(candpath); csm=cand.canonical_smiles.tolist(); cX=[]; cc=[]; cdesc=[]
for s in csm:
 m=molfor(s); fp=morgan_gen.GetFingerprint(m); a=np.zeros(2048,dtype=np.float32); DataStructs.ConvertToNumpyArray(fp,a); ma=MACCSkeys.GenMACCSKeys(m); marr=np.zeros(167,dtype=np.float32); DataStructs.ConvertToNumpyArray(ma,marr); vals=[]
 for fn in desc_fns:
  try:vals.append(fn(m))
  except:vals.append(np.nan)
 cX.append(np.r_[a,marr[1:],vals]); cc.append([Descriptors.MolWt(m),Descriptors.MolLogP(m),rdMolDescriptors.CalcTPSA(m),Lipinski.NumHDonors(m),Lipinski.NumHAcceptors(m),Lipinski.NumRotatableBonds(m)])
cX=np.asarray(cX,dtype=np.float64); cc=np.asarray(cc,dtype=np.float32); cand_tree=np.column_stack([mdl.predict(pp.transform(cX)) for mdl,pp in final_models])@weights
cemb=embed(csm,batch=128); cand_tok=tokenizer(csm,padding=True,truncation=True,max_length=256,return_tensors='pt'); candC=[]; finetune.eval()
with torch.no_grad():
 for i in range(0,len(csm),32):candC.extend(finetune(cand_tok['input_ids'][i:i+32].to(device),cand_tok['attention_mask'][i:i+32].to(device)).cpu().numpy().tolist())
candC=np.asarray(candC); candH=(cand_tree+candC)/2
if 'upgraded_ensemble_pec50' in cand.columns:raise ValueError('upgraded_ensemble_pec50 already exists in candidate input')
cand['tree_ensemble_pec50']=cand_tree; cand['finetuned_chemberta_pec50']=candC; cand['upgraded_ensemble_pec50']=candH
tmp=candpath.with_suffix('.upgrade.tmp'); cand.to_csv(tmp,index=False); os.replace(tmp,candpath)

# Figure 3b: requested metric comparison and parity panels.
fig,(ax,par)=plt.subplots(1,2,figsize=(15,6.2)); names=['Morgan2048+RDKit6+LightGBM','ChemBERTa+RDKit6+LightGBM','Expanded LightGBM','Optuna Tree Ensemble','Fine-tuned ChemBERTa','Final Hybrid Ensemble (B+C)']; dd=comp.set_index('model').loc[names]; groups_bar=['Baseline','Baseline','Feature expansion','Tree ensemble','Fine-tuning','Final hybrid']; colors=['#8496a8','#8496a8','#49a078','#e5a33c','#9567b0','#d65f59']; x=np.arange(len(names)); w=.37; ax.bar(x-w/2,dd.R2,w,label='R²',color=colors,edgecolor='white'); ax.bar(x+w/2,dd.ROC_AUC,w,label='ROC-AUC',color=colors,alpha=.55,hatch='//',edgecolor='white'); ax.set_xticks(x); ax.set_xticklabels(['Baseline\nMorgan','Baseline\nChemBERTa','Expanded\nfeatures','Tree\nensemble','Fine-tuned\nChemBERTa','Hybrid\nensemble'],rotation=0); ax.set_ylim(0,1); ax.set_ylabel('Score'); ax.set_title('Held-out scaffold performance'); ax.legend(frameon=False); ax.grid(axis='y',alpha=.2)
pal=[('Baseline LightGBM',pred_bl,'#507c9b'),('Final hybrid',predHybrid,'#d65f59'),('Fine-tuned ChemBERTa',predC,'#9567b0')]
for label,p,col in pal:par.scatter(y[te],p,s=20,alpha=.52,label=label,c=col,edgecolors='none')
lo=min(float(y[te].min()),float(min(p.min() for _,p,_ in pal)))-.3; hi=max(float(y[te].max()),float(max(p.max() for _,p,_ in pal)))+.3; grid=np.linspace(lo,hi,100); par.plot(grid,grid,'k-',lw=1.5,label='y = x'); par.fill_between(grid,grid-.5,grid+.5,color='grey',alpha=.13,label='±0.5 pEC50'); par.set(xlim=(lo,hi),ylim=(lo,hi),xlabel='Observed pEC50',ylabel='Predicted pEC50',title='Parity plot: held-out compounds'); par.legend(frameon=False,fontsize=8); par.grid(alpha=.2); fig.tight_layout(); fig.savefig(E/'fig3b_model_comparison.png',dpi=200); plt.close(fig)
# Figure 3c distribution overlay for actual enriched candidates.
fig,ax=plt.subplots(figsize=(9,5.5)); ax.hist(cand_tree,bins=55,density=True,alpha=.52,label='Optuna tree ensemble',color='#e5a33c'); ax.hist(candC,bins=55,density=True,alpha=.48,label='Fine-tuned ChemBERTa',color='#9567b0'); ax.hist(candH,bins=55,density=True,histtype='step',linewidth=2,label='50:50 upgraded hybrid',color='#d65f59'); ax.axvline(6,color='black',linestyle='--',label='pEC50 = 6'); ax.set(xlabel='Predicted pEC50',ylabel='Density',title=f'Upgraded predictions for {len(cand):,} ADMET candidates'); ax.legend(frameon=False); ax.grid(axis='y',alpha=.2); fig.tight_layout(); fig.savefig(E/'fig3c_ensemble_distribution.png',dpi=200); plt.close(fig)

def improvement(model,metric):
 b=float(comp.loc[comp.model=='Morgan2048+RDKit6+LightGBM',metric].iloc[0]); v=float(comp.loc[comp.model==model,metric].iloc[0]); return v-b
rationale={
 'dataset':{'source':'data/chembl_nr1h4_agonist_ec50.csv','rows_total_unique_structures':2993,'rows_with_numeric_pChEMBL_and_valid_SMILES':len(src),'train_compounds':len(tr),'test_compounds':len(te),'train_scaffolds':len(set(groups[tr])),'test_scaffolds':len(set(groups[te])),'overlap':len(overlap),'split':'GroupShuffleSplit by Bemis-Murcko scaffold, test_size=0.2, random_state=42; exactly reproduces historical 240 test scaffolds'},
 'features':{'baseline':'Morgan radius 2 2048 bits + six RDKit properties','expanded':'Morgan 2048 + MACCS keys 166 (key indices 1–166) + all RDKit Descriptors.descList 2D descriptors','expanded_dimension':int(Xe.shape[1]),'descriptor_count':len(desc_names),'cleaning':'nonfinite values mapped to missing; 0.5th/99.5th percentile clipping and median imputation; clipping limits and medians fit on training fold only; outer test transformed from training statistics'},
 'why':{'feature_expansion':'MACCS 키는 방향족성·헤테로원자·작용기 패턴을 사람이 해석 가능한 구조 키로 보완하고, RDKit 2D 전체 기술자는 크기·전자·위상·수소결합·유연성 등 Morgan 국소 환경에 덜 직접적인 전역 분자 특성을 추가해 작용기 인식과 화학공간 요약을 넓힌다. 단, 설명자 중복과 고차원성은 소규모 QSAR에서 과적합 위험을 높일 수 있다.','tree_ensemble':'LightGBM·CatBoost·XGBoost는 분할, 부스팅 및 정규화 특성이 달라 개별 트리 편향과 분산을 상쇄할 수 있다. 학습 데이터 안의 5-fold scaffold CV와 Optuna로 하이퍼파라미터를 고르고, 같은 CV의 OOF 예측으로 비음수 합 1 가중치를 정해 테스트 누수를 피한다. 다만 작은 데이터에서 튜닝 자체가 CV 잡음을 추적할 수 있다.','chemberta_finetuning':'사전학습 SMILES 표현을 NR1H4 EC50 라벨에 직접 적응시키면 일반 화학 문법 표현을 타깃 관련 결합·작용기 문맥에 조정할 가능성이 있다. 업데이트 범위를 마지막 인코더 블록과 회귀 헤드로 제한해 2,215개 학습 표본에서 전층 미세조정보다 과적합·망각을 억제한다. 타깃 assay가 적어 파인튜닝이 불안정하거나 기존 표현보다 성능이 낮을 수 있다.'},
 'tuning':{'framework':'Optuna TPE','trials_each':20,'inner_validation':'5-fold GroupKFold over Bemis-Murcko scaffolds within outer training set','objective':'mean validation MAE','best_params':best,'best_cv_mae':{k:float(studies[k].best_value) for k in studies},'tree_weights':weights.tolist(),'tree_oof_mae':float(blend_loss(weights)),'hybrid_rule':'50:50 arithmetic mean of tuned tree ensemble and fine-tuned ChemBERTa; fixed before test evaluation'},
 'finetuning':{'model':MODEL_ID,'trainable':'last encoder layer and regression head; earlier encoder layers frozen','epochs':4,'batch_size':32,'optimizer':'AdamW lr 2e-5, weight_decay 0.01','epoch_train_mse':epoch_losses,'device':device},
 'metrics':allrows,'performance_change_vs_historical_lightgbm':{name:{m:float(improvement(name,m)) for m in ['MAE','RMSE','R2','ROC_AUC','PR_AUC','F1']} for name in newpreds},
 'jn3':{'SMILES':js,'expanded_LightGBM_pEC50':jn3A,'tree_ensemble_pEC50':jn3B,'finetuned_ChemBERTa_pEC50':jn3C,'hybrid_pEC50':jn3H},
 'candidates':{'count':len(cand),'columns_added':['tree_ensemble_pec50','finetuned_chemberta_pec50','upgraded_ensemble_pec50'],'ensemble_formula':'mean(tree_ensemble_pec50, finetuned_chemberta_pec50)','backup':'experiment/active_candidates_for_admet_pre_upgrade_20261127.csv'},
 'limitations':['활성 pChEMBL 표본은 고유 구조 2,993개 중 수치 라벨·유효 SMILES 2,937개이며 외부 화학공간에 비해 작다.','scaffold split은 골격 단위 외삽을 평가하지만 표적 결합 친화도나 agonist 효능 인과성을 보장하지 않는다.','Optuna의 20회 탐색은 제한된 탐색이며 선택된 CV 최고 성능에는 선택 편향이 남는다.','JN3는 학습 분포 밖일 수 있고 예측값은 실측 EC50의 대체값이 아니다.','후보 재점수화와 모델 비교는 학습 중 pChEMBL label 정의 및 평균 결합 가정에 의존한다.'],
 'runtime_seconds':time.time()-T0,'versions':{'python':sys.version,'rdkit':rdBase.rdkitVersion,'lightgbm':lightgbm.__version__,'catboost':catboost.__version__,'xgboost':xgboost.__version__,'optuna':optuna.__version__,'torch':torch.__version__,'transformers':transformers.__version__,'sklearn':sklearn.__version__}}
(E/'modeling_rationale.json').write_text(json.dumps(rationale,ensure_ascii=False,indent=2),encoding='utf8')
print('RESULTS'); print(comp.to_string(index=False)); print('RUNTIME_SECONDS',round(time.time()-T0,2)); print('CANDIDATES',len(cand),'HYBRID_MEAN',float(np.mean(candH)),flush=True)
