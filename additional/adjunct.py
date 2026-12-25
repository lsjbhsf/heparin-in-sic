__version__ = "2.1.0"
from pathlib import Path
import sys
from sklearn.metrics import adjusted_rand_score
import pandas as pd,numpy as np
from sklearn.model_selection import StratifiedKFold
pfile,out=map(Path,sys.argv[1:3])
pred=pd.read_csv(pfile,low_memory=False)
pred=pred[pred.cohort.isin(['MIMIC-IV','eICU']) & pred.observed_class.notna()].reset_index(drop=True)
m=pred.cohort.eq('MIMIC-IV')
def prior(y):return np.bincount(y.astype(int),minlength=4)[1:]/len(y)
sc=pred[['prob_class_1','prob_class_2','prob_class_3']].to_numpy()
s=sc/prior(pred.loc[m,'observed_class']);idx=np.flatnonzero(m)
for tr,va in StratifiedKFold(5,shuffle=True,random_state=20260819).split(idx,pred.loc[m,'observed_class']):s[idx[va]]=sc[idx[va]]/prior(pred.iloc[idx[tr]].observed_class)
pred['equal']=s.argmax(1)+1
r=[];rng=np.random.default_rng(20261216)
for k,g in pred.groupby('cohort',sort=False):
 a=np.zeros((5000,2))
 for i,u in g.groupby('observed_class'):
  binary=u[['predicted_class','equal']].eq(i).to_numpy(int)
  bins=np.bincount(binary[:,0]*2+binary[:,1],minlength=4)
  a+=rng.multinomial(len(u),bins/len(u),size=len(a))@np.array([[0,0],[0,1],[1,0],[1,1]])/(3*len(u))
 lo,hi=np.quantile(a[:,1]-a[:,0],[.025,.975]);r.append(dict(cohort=k,delta_lo=lo,delta_hi=hi))
pd.DataFrame(r).to_csv(out/'paired.csv',index=False)
