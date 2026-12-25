__version__ = "2.1.0"
import pandas as p, numpy as np, re
from pathlib import Path

P = Path("private")


def archive(name):
    yield from p.read_csv(P / ("source_" + name + ".csv"), chunksize=400000)


s = (
    p.concat(archive("sepsis"))
    .query("is_sepsis3==1")
    .rename(columns={"patientunitstayid": "stay_id"})
)
s.stay_id = s.stay_id.astype(int)
s.to_csv(P / "sepsis.csv", index=False)
a = p.concat(d[d.stay_id.isin(s.stay_id)] for d in archive("sofa"))
a.stay_id = a.stay_id.astype(int)
a["v"] = a.sofa_24hours - a.coag_score.fillna(0) - a.cns_score.fillna(0)
a[["stay_id", "event_offset", "sofa_24hours"]].query("event_offset<=1440").to_csv(
    P / "ref.csv", index=False
)
b = p.read_csv(P / "piv.csv").rename(
    columns=dict(patientunitstayid="stay_id", chartoffset="event_offset")
)
b = b[b.stay_id.isin(s.stay_id)]
q = p.concat([a[["stay_id", "event_offset", "v"]].assign(lab=0), b.assign(lab=1)]).sort_values(
    ["stay_id", "event_offset", "lab"]
)
for k in ["v", "platelets", "inr"]:
    t = q.event_offset.where(q[k].notna()).groupby(q.stay_id).ffill()
    q[k] = q.groupby("stay_id")[k].ffill().where(q.event_offset - t <= 1440)
q = q[q.lab == 1].dropna(subset=["v", "platelets", "inr"]).copy()
q["sub"] = (q.platelets < 150).astype(int) + (q.platelets < 100) + (q.inr > 1.2) + (q.inr > 1.4)
q = q[q["sub"] + q.v.clip(upper=2) >= 4]
w = q.drop_duplicates("stay_id").set_index("stay_id")
z = p.read_csv(P / "original_sic.csv").set_index("stay_id")
assert (
    set(w.index) == set(z.index)
    and w.event_offset.reindex(z.index).eq(z.sic_onset_offset).all()
    and w.v.reindex(z.index).eq(z.sofa_at_onset).all()
)
t = q[q["sub"] > 2].drop_duplicates("stay_id")
t[["stay_id", "event_offset", "v"]].to_csv(P / "strict_eicu_onsets.csv", index=False)
print(len(t))
