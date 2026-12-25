__version__ = "2.1.0"
from pathlib import Path
import sys
import numpy as np,pandas as pd
core,out=map(Path,sys.argv[1:3])
v=pd.read_csv(core/'effects.csv');a=pd.read_csv(out/'effects.csv');a=a[a.group=='all']
assert set(v.cohort)==set(a.cohort)=={'MIMIC-IV','eICU'}
d=v.query("family=='core' and scheme=='harmonized_primary' and outcome=='mortality' and pattern==0").merge(a,on=['cohort','grace','trim'],suffixes=['','_audit'],validate='1:1')
assert len(d)==4 and d.groupby('cohort').size().eq(2).all()
for key in ['n','hr','ci_low','ci_high','p']:np.testing.assert_allclose(d[key],d[key+'_audit'],rtol=1e-6,atol=1e-9)
s=v.query("family=='core' and scheme=='harmonized_primary' and outcome=='mortality' and pattern in (0,2) and ((grace==4 and trim==0.01) or (grace==5 and trim==0.05))")
s[['cohort','pattern','grace','trim','n','observed','hr','ci_low','ci_high','p']].to_csv(out/'specification.csv',index=False)
q=pd.read_csv(core/'pooled.csv').query("outcome=='mortality' and scheme=='harmonized_primary' and pattern==0 and ((grace==4 and trim==0.01) or (grace==5 and trim==0.05))")
assert len(q)==2 and q.k.eq(2).all()
q.to_csv(out/'pooled_comparison.csv',index=False)
