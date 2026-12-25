__version__ = "2.2.0"
from pathlib import Path
import sys
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parent/"ccw"))
from combine import meta

COHORTS = {"MIMIC-IV", "eICU"}

def combine(rows):
    x=rows.loc[rows.pattern.eq(0) & rows.cohort.isin(COHORTS)]
    if len(x) != 2 or set(x.cohort) != COHORTS:
        raise ValueError("Expected one overall estimate each for MIMIC-IV and eICU")
    r=meta(x)
    return [r[f] for f in ("hr","mhk_lo","mhk_hi","I2","tau2")]

if __name__=='__main__':
    base=Path(sys.argv[1])
    t=base/'timing'
    main=pd.read_csv(base/'primary.csv')
    later=main.loc[main.outcome.eq('bleeding')]
    paired=pd.concat([pd.read_csv(t/(c+'_bleeding_timing.csv')) for c in ('mimic','eicu')])
    print(pd.DataFrame([combine(later),combine(paired)],index=['later','paired'],columns=['HR','modified_low','modified_high','I2_percent','tau2']).to_string())
