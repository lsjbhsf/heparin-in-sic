__version__ = "2.1.0"
import sys
from pathlib import Path
import numpy as np,pandas as pd
from sklearn.metrics import balanced_accuracy_score,roc_auc_score
src,base,labels,cap,pfile,out=map(Path,sys.argv[1:7]);sys.path.insert(0,str(src.resolve()))
import rebuild_baseline_trajectory_model as m
ds={n:m.prepare_cohort(n,dict(wide=base/cfg['wide'].name,labels=labels/cfg['labels'].name)) for n,cfg in m.COHORTS.items()}
features=[c for c in m.CANDIDATE_FEATURES if max(t[c].isna().mean() for t in ds.values())<=.95]
a=ds['MIMIC-IV'];mask=a.observed_class.isin(m.CLASSES);x=a.loc[mask,features].reset_index(drop=True);y=a.loc[mask,'observed_class'].astype(int).to_numpy()
model=m.make_estimator().set_params(n_jobs=1,estimator__model__n_jobs=4).fit(x,y)
a=ds['eICU'];c=pd.read_csv(cap/'eicu_capture_all.csv');c.index=m.normalize_id(c.stay_id)
p=pd.read_csv(pfile);p=p[p.cohort=='eICU'];p.index=m.normalize_id(p.stay_id)
v=a.observed_class.notna();y=a.observed_class[v].astype(int)
z=a[features].copy()
for raw,name in [('rc_vent','vent_use_baseline'),('inf_vaso','vaso_use_baseline')]:
 flag=c[raw].astype(str).isin(['t','1','True']).astype(int);assert a.stay_key.isin(flag.index).all()
 z[name]=np.maximum(z[name],a.stay_key.map(flag))
result=[]
for rule,fields in [('original',a[features]),('expanded',z)]:
 pred=m.align_proba(model,fields)
 if rule=='original':
  assert np.allclose(pred,p.loc[a.stay_key,['prob_class_1','prob_class_2','prob_class_3']].to_numpy())
  old=pred.argmax(1)
 result.append(dict(rule=rule,n=int(v.sum()),changed=int((pred[v].argmax(1)!=old[v]).sum()),macro_auc=roc_auc_score(y,pred[v],multi_class='ovr'),balanced=balanced_accuracy_score(y,1+pred[v].argmax(1))))
pd.DataFrame(result).to_csv(out/'support.csv',index=False)
