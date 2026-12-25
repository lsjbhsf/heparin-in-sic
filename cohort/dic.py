__version__ = "2.1.0"
from pathlib import Path
import pandas as pd, sys

root = Path(sys.argv[1])
rows = []
for n in ["mimic", "eicu"]:
    w = pd.read_csv(root / (n + "_wide.csv"), low_memory=False).query("eligible_clean==1")
    d = pd.read_csv(root / (n + "_mortality.csv"), low_memory=False)
    d = d[d.stay_id.isin(w.stay_id)]
    keys = ["daily_plt_min", "daily_d_dimer_max", "daily_fibrinogen_min", "daily_inr_max"]
    row = dict(cohort=n, n=len(w))
    for k in keys:
        row[k] = d.loc[d[k].notna(), "stay_id"].nunique() if k in d else None
    row["same_day_all_four_proxy"] = (
        d.loc[d[keys].notna().all(axis=1), "stay_id"].nunique() if set(keys) <= set(d) else None
    )
    rows.append(row)
pd.DataFrame(rows).to_csv("dic_coverage.csv", index=False)
