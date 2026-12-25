__version__ = "2.1.0"
from pathlib import Path
import sys
from dataclasses import replace
import numpy as np,pandas as pd
from sklearn.metrics import balanced_accuracy_score,accuracy_score,f1_score,confusion_matrix,adjusted_rand_score
from sklearn.model_selection import StratifiedKFold
from threadpoolctl import threadpool_limits
ccdir,data,cap,pfile,out=map(Path,sys.argv[1:6]);sys.path.insert(0,str(ccdir.resolve()))
import revised_ccw as cc
out.mkdir(parents=True,exist_ok=True)
pred=pd.read_csv(pfile,low_memory=False)
pred=pred[pred.cohort.isin(cc.prefix)].reset_index(drop=True)
cols=['prob_class_'+str(i) for i in (1,2,3)]
m=pred.cohort.eq('MIMIC-IV')&pred.observed_class.notna()
def prior(y):return np.bincount(y.astype(int),minlength=4)[1:]/len(y)
sc=pred[cols].to_numpy()/prior(pred.loc[m,'observed_class'])
idx=np.flatnonzero(m)
for tr,va in StratifiedKFold(5,shuffle=True,random_state=20260819).split(idx,pred.loc[m,'observed_class']):
 sc[idx[va]]=pred.iloc[idx[va]][cols].to_numpy()/prior(pred.iloc[idx[tr]].observed_class)
pred['equal']=sc.argmax(1)+1
metrics=[];events=[];effects=[];timing=[];tests=[]
with threadpool_limits(1):
 for n,k in cc.prefix.items():
  g=pred[pred.cohort==n].copy();v=g[g.observed_class.notna()]
  for s in ['predicted_class','equal']:
   y=v.observed_class.to_numpy(int);z=v[s].to_numpy(int)
   mat=confusion_matrix(y,z)
   metrics.append(dict(cohort=n,rule=s,n=len(y),accuracy=accuracy_score(y,z),balanced=balanced_accuracy_score(y,z),macro_F1=f1_score(y,z,average='macro'),**{'sens'+str(i+1):r for i,r in enumerate(mat.diagonal()/mat.sum(1))}))
  w,l=cc.core.load_cohort(n,dict(wide=data/(k+'_wide.csv'),long=data/(k+'_mortality.csv')),pred)
  w=w[w.eligible_clean==1].copy();l=l[l.stay_key.isin(w.stay_key)].copy()
  w,l=cc.add_events(w,l,'mortality')
  g.index=cc.core.normalize_id(g.stay_id)
  assert w.stay_key.isin(g.index).all()
  d=pd.read_csv(cap/('eicu_capture_all.csv' if k=='eicu' else 'mimic_capture.csv'))
  d.index=cc.core.normalize_id(d.stay_id);d=d.loc[w.stay_key].copy()
  assert d.sic_hours.notna().all() and d.available_hours.notna().all()
  if k=='eicu':
   sepsis=pd.read_csv(cap/'sepsis.csv');sepsis.index=cc.core.normalize_id(sepsis.stay_id);d['sepsis_hours']=sepsis.sepsis_onset_offset/60
   assert np.allclose(d.sic_hours,d.t0/60) and np.allclose(d.available_hours,((d.t0-d.hospitaladmitoffset)/60).clip(0,24))
  for rule in ['predicted_class','equal']:
   for p in [1,2,3]:
    j=w[w.stay_key.map(g[rule])==p]
    events.append(dict(cohort=n,rule=rule,pattern=p,n=len(j),death=int(j.observed.sum()),early=int((j.init_day<5).sum())))
  groups={'all':d.sic_hours.notna(),'ICU_0_24':d.sic_hours.between(0,24),'history_24':d.available_hours.ge(24)}
  groups['clock_adjusted']=groups['all']
  if k=='eicu':groups['expanded']=groups['all']
  for group,ok in groups.items():
   sub=d[ok];a=l[l.stay_key.isin(sub.index)].copy();u=w[w.stay_key.isin(sub.index)]
   if group=='expanded':
    for v1,v2 in [('rc_vent','vent_use_baseline'),('inf_vaso','vaso_use_baseline')]:
     flag=d[v1].astype(str).isin(['t','1','True']).astype(int);a[v2]=np.maximum(a[v2],a.stay_key.map(flag))
   if group not in ('expanded','clock_adjusted'):
    timing.append(dict(cohort=n,group=group,n=len(sub),deaths=int(u.observed.sum()),sic_h=sub.sic_hours.median(),available_h=sub.available_hours.median(),pre=int((sub.sic_hours<0).sum()),full=int((sub.available_hours==24).sum()),sepsis_h=sub.sepsis_hours.median()))
   scheme=cc.core.SCHEMES[1]
   if group=='clock_adjusted':
    t=a.stay_key.map(d.sic_hours)
    a['elapsed_signed_log']=np.sign(t)*np.log1p(np.abs(t))
    a['potential_hours']=a.stay_key.map(d.available_hours)
    a['history_complete']=(a.potential_hours>=24).astype(int)
    scheme=replace(scheme,baseline=scheme.baseline+('elapsed_signed_log','potential_hours','history_complete'))
   x,used=cc.probabilities(a,scheme)
   if group=='clock_adjusted':assert set(scheme.baseline[-3:]).issubset(used)
   for grace,trim in ([(5,.05),(4,.01)] if group=='all' else [(5,.05)]):
    cl=cc.core.trim_weights(cc.clone(x,grace),trim,1-trim)[0]
    info=dict(cohort=n,group=group,grace=grace,trim=trim,n=len(sub),events_use=int(cl.loc[cl.strategy==1,'event'].sum()),events_nonuse=int(cl.loc[cl.strategy==0,'event'].sum()))
    effects.append(dict(**info,**cc.core.fit_effect(cl)))
    if group=='all' and grace==5:
     for rule in ['predicted_class','equal']:
      cl['predicted_class']=cl.stay_key.map(g[rule])
      cc.interaction(cl,dict(cohort=n,rule=rule))
     z=cc.design(cl)
     for i in (1,2):
      z['p'+str(i)]=cl.stay_key.map(g[cols[i-1]])
      z['int'+str(i)]=z['p'+str(i)]*cl.strategy
     b,V=cc.model(cl,z);tests.append(dict(cohort=n,global_p=cc.wald(b,V,[6,8])))
   print(group,effects[-1],flush=True)
for k,t in [('metrics',metrics),('events',events),('clocks',timing),('effects',effects),('continuous',tests),('interaction',cc.tables['interaction'])]:pd.DataFrame(t).to_csv(out/(k+'.csv'),index=False)
