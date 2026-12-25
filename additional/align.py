__version__ = "2.1.0"
from pathlib import Path
import pandas as pd,numpy as np,sys
def align(x,h):
 x=x[x.time_hours.between(0,h)].copy();x['bin']=x.time_hours//6
 x['value']=pd.to_numeric(x.value,errors='coerce');x.loc[x.variable_name=='PLT','value']*=-1
 y=x.groupby(['stay_id','bin','variable_name']).value.max().unstack()
 gr=pd.MultiIndex.from_product([y.index.unique(level=0),range(1+h//6)],names=['stay_id','bin'])
 lo=y.reset_index().groupby('stay_id').bin.max();z=y.reindex(gr)
 z=z.loc[z.index.get_level_values(1)<=lo.reindex(z.index.get_level_values(0)).to_numpy(),['PLT','INR','mSOFA']]
 z['PLT']*=-1
 for k in z:
  v=z[k].notna();grp=(v|(z.index.get_level_values(0)!=np.roll(z.index.get_level_values(0),1))).cumsum()
  gaps=(~v).groupby(grp).transform('sum')
  z[k]=z[k].groupby(level=0).ffill().where(v|gaps.le(2))
 z=z.dropna();z=z[z.groupby(level=0).PLT.transform('size')>=3].reset_index()
 z['SIC']=(z.PLT<100).astype(int)+(z.PLT<150)+(z.INR>1.4)+(z.INR>1.2)+(z.mSOFA>=2)+(z.mSOFA>=1)
 z['time_bin']=z.bin*6
 return z[['stay_id','time_bin','SIC']]
if __name__=='__main__':
 base,eicu,out=map(Path,sys.argv[1:4]);out.mkdir(exist_ok=True,parents=True)
 for k,f in [('eicu',eicu/'eicu_lab_level_enlarge.csv'),('mimic',base/'mimic_lab_level_all.csv')]:
  x=pd.read_csv(f,low_memory=False)
  for h in [72,96]:
   z=align(x,h);print(k,h,z.stay_id.nunique(),flush=True);z.to_csv(out/f'{k}{h}.csv',index=False)
