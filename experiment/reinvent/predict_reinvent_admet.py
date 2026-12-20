import importlib.metadata as metadata
from pathlib import Path
import pandas as pd
import admet_ai.admet_model as am
from admet_ai import ADMETModel
from chemprop.data.dataloader import build_dataloader as original_build_dataloader

E=Path(__file__).resolve().parents[1]
cand=pd.read_csv(E/'reinvent_active_top200.csv')
if len(cand)==0: raise RuntimeError('No novel candidates available for ADMET prediction')
def batch_loader(dataset,num_workers=0,shuffle=False,**kwargs):
    return original_build_dataloader(dataset=dataset,batch_size=128,num_workers=num_workers,shuffle=shuffle,**kwargs)
am.build_dataloader=batch_loader
model=ADMETModel(include_physchem=True,num_workers=0)
pred=model.predict(cand.canonical_smiles.astype(str).tolist())
if not isinstance(pred,pd.DataFrame): pred=pd.DataFrame(pred)
pred=pred.reset_index(drop=True)
if len(pred)!=len(cand) or len(pred.columns)!=104:
    raise RuntimeError(f'ADMET output shape unexpected: {pred.shape}')
full=pd.concat([cand.reset_index(drop=True),pred.rename(columns={'QED':'ADMET_QED'})],axis=1)
for name,op,limit in [('DILI','lt',.50),('hERG','lt',.50),('AMES','lt',.50),('ClinTox','lt',.50),('HIA_Hou','ge',.70),('Bioavailability_Ma','ge',.35),('CYP3A4_Veith','lt',.70)]:
    if name not in full: raise KeyError(f'Missing required ADMET endpoint {name}')
    full[name]=pd.to_numeric(full[name],errors='coerce')
    if full[name].isna().any(): raise ValueError(f'Missing {name} predictions')
full.to_csv(E/'reinvent_admet_predictions_top200.csv',index=False,encoding='utf-8-sig')
mask=(full.DILI<.5)&(full.hERG<.5)&(full.AMES<.5)&(full.ClinTox<.5)&(full.HIA_Hou>=.7)&(full.Bioavailability_Ma>=.35)&(full.CYP3A4_Veith<.7)
passed=full.loc[mask].copy().sort_values('pred_pec50',ascending=False)
passed.to_csv(E/'reinvent_admet_pass.csv',index=False,encoding='utf-8-sig')
print('ADMET-AI',metadata.version('admet-ai'),'n',len(full),'7-filter pass',len(passed),flush=True)
