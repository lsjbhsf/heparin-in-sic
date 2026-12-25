__version__ = "2.1.0"
from effects import calc, wide, root, P, pd, threadpool_limits

rows = []
with threadpool_limits(1):
    for n in ["mimic", "eicu"]:
        w = wide(root / (n + "_wide.csv"))
        if n == "mimic":
            s = wide(P / "mimic_strict_onset.csv")
            d = (
                pd.to_datetime(s.strict_time.reindex(w.index), format="mixed")
                - pd.to_datetime(w.t0, format="mixed")
            ).dt.total_seconds() / 3600
        else:
            s = wide(P / "strict_eicu_onsets.csv")
            d = (s.event_offset.reindex(w.index) - w.t0) / 60
        for y in ["mortality", "bleeding"]:
            rows.append(
                calc(
                    n,
                    y,
                    "subtotal_at_original_entry",
                    root / (n + "_wide.csv"),
                    root / (n + "_" + y + ".csv"),
                    w.index[d.eq(0)],
                )
            )
pd.DataFrame(rows).to_csv("unchanged_origin.csv", index=False)
