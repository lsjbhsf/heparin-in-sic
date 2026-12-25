__version__ = "2.1.0"
from pathlib import Path
import sys
import pandas as pd
from sklearn.metrics import adjusted_rand_score

labels, models, out = map(Path, sys.argv[1:4])
out.mkdir(exist_ok=True, parents=True)
rows = []
for cohort in ["mimic", "eicu"]:
    name = cohort + "_SIC_Phenotypes_k3_3dots96h_all.csv"
    full = pd.read_csv(labels / name).set_index("stay_id", verify_integrity=True)
    short = pd.read_csv(models / (cohort + "_k3short.csv")).set_index("stay_id", verify_integrity=True)
    idx = short.index.intersection(full.index)
    x, y = short.loc[idx, "Final_Clinical_Class"], full.loc[idx, "Final_Clinical_Class"]
    assert x.notna().all() and y.notna().all() and len(idx) > 0
    rows.append(dict(cohort=cohort, fixed_n=len(idx), fixed_same=int(x.eq(y).sum()),
                     fixed_rate=x.eq(y).mean(), fixed_ARI=adjusted_rand_score(x, y)))
pd.DataFrame(rows).to_csv(out / "windows.csv", index=False)
