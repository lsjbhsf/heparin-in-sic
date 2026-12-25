import argparse
import io
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

__version__ = "2.1.1"
HERE = Path(__file__).resolve().parent
LABS = {"plt_min": "plt", "inr_max": "inr"}


def extract(args, roster):
    entries = []
    for row in roster.itertuples():
        time = pd.Timestamp(row.t0)
        if pd.isna(time) or time.tzinfo is not None:
            raise ValueError("Invalid index time")
        entries.append(
            f"({int(row.stay_key)}, TIMESTAMP '{time.isoformat()}', "
            f"{pd.isna(row.plt_min)}, {pd.isna(row.inr_max)})"
        )
    sql = Path(__file__).with_suffix(".sql").read_text(encoding="utf-8").format(entries=",\n".join(entries))
    cmd = [args.psql, "-X", "-w", "--csv", "-v", "ON_ERROR_STOP=1",
           "-h", "localhost", "-p", str(args.port), "-d", args.database]
    if args.user:
        cmd.extend(["-U", args.user])
    env = dict(os.environ, PGOPTIONS="-c default_transaction_read_only=on -c enable_mergejoin=off")
    result = subprocess.run(cmd, input=sql.encode(), capture_output=True, env=env)
    if result.returncode:
        raise RuntimeError(f"Read-only laboratory query failed (psql exit {result.returncode})")
    labs = pd.read_csv(io.BytesIO(result.stdout), dtype={"stay_id": "string"}).set_index("stay_id")
    if not labs.index.is_unique or set(labs.index) != set(roster.stay_key):
        raise ValueError("Stay linkage failed")
    labs = labs.reindex(roster.stay_key)
    if labs[["sic_plt", "sic_inr"]].isna().any().any():
        raise ValueError("Missing qualifying laboratory measurement")
    for col, lab in LABS.items():
        if not np.allclose(roster[col], labs["primary_" + lab], equal_nan=True, rtol=0, atol=1e-8):
            raise ValueError(f"Primary values do not reproduce for {col}")
    return labs


def diagnostic_counts(labs):
    counts = {"stays": len(labs), "t0_before_admission": int(labs.before_admission.sum())}
    for col in labs.columns[labs.columns.get_loc("samples"):]:
        counts[col + "_rows"] = int(labs[col].sum())
        counts[col + "_stays"] = int(labs[col].gt(0).sum())
    counts["recovered_only_unlinked_stays"] = int(
        (labs.recovered.gt(0) & labs.recovered.eq(labs.recovered_unlinked)).sum()
    )
    for window in ("primary", "sic", "corroborated"):
        diff = []
        missing = []
        for lab in LABS.values():
            before, after = labs["primary_" + lab], labs[window + "_" + lab]
            changed = ~np.isclose(before, after, equal_nan=True, rtol=0, atol=1e-8)
            counts[f"{window}_{lab}_missing"] = int(after.isna().sum())
            counts[f"{window}_{lab}_changed"] = int(changed.sum())
            counts[f"{window}_{lab}_restored"] = int((before.isna() & after.notna()).sum())
            counts[f"{window}_{lab}_different_observed"] = int((changed & before.notna() & after.notna()).sum())
            diff.append(changed)
            missing.append(after.isna())
        counts[window + "_either_changed"] = int((diff[0] | diff[1]).sum())
        counts[window + "_either_missing"] = int((missing[0] | missing[1]).sum())
        counts[window + "_both_missing"] = int((missing[0] & missing[1]).sum())
    return counts


def panel(ccw, args, pred, outcome):
    cfg = {"wide": args.data / "mimic_wide.csv", "long": args.data / f"mimic_{outcome}.csv"}
    wide, daily = ccw.core.load_cohort("MIMIC-IV", cfg, pred)
    eligible = "eligible_clean" if outcome == "mortality" else "eligible_bleeding_clean"
    wide = wide[wide[eligible].eq(1)].copy()
    daily = daily[daily.stay_key.isin(wide.stay_key)].copy()
    if not wide.stay_key.is_unique or wide.predicted_class.isna().any():
        raise ValueError("Invalid cohort or predictions")
    wide, daily, _ = ccw.exposure.prepare_exposure(wide, daily, "daily_as_recorded")
    return ccw.add_events(wide, daily, outcome)


def fit(ccw, outcome, wide, daily, labs, window):
    if not set(wide.stay_key).issubset(labs.index):
        raise ValueError("Missing laboratory linkage")
    x = daily.copy()
    for col, lab in LABS.items():
        if not np.allclose(x[col], x.stay_key.map(labs["primary_" + lab]), equal_nan=True):
            raise ValueError("Baseline values differ between input panels")
        x[col] = x.stay_key.map(labs[window + "_" + lab])
    paths, base = ccw.probabilities(x, ccw.core.SCHEMES[1])
    if not set(LABS).issubset(base):
        raise ValueError("Incomplete adjustment")
    clones, _ = ccw.core.trim_weights(ccw.clone(paths, 5), 0.05, 0.95)
    effect = ccw.core.fit_effect(clones)
    beta, cov = ccw.model(clones, ccw.design(clones))
    check = ccw.normal(beta[1], np.sqrt(cov[1, 1]))
    for key in ("hr", "ci_low", "ci_high"):
        if not np.isclose(effect[key], check[key], atol=1e-7, rtol=0):
            raise ValueError("Model estimates did not agree")
    return dict(outcome=outcome, window=window, n=len(wide), observed=int(wide.observed.sum()),
                early=int(wide.init_day.lt(5).sum()), baseline_covariates=len(base),
                unique_retained=clones.loc[clones.event.eq(1), "stay_key"].nunique(), **effect)


def main():
    p = argparse.ArgumentParser(description="MIMIC-IV sensitivity to baseline platelet and INR ascertainment")
    p.add_argument("data", type=Path)
    p.add_argument("predictions", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--model", type=Path, default=HERE.parent / "ccw")
    p.add_argument("--psql", default="psql")
    p.add_argument("--database", default="postgres")
    p.add_argument("--port", type=int, default=int(os.getenv("PGPORT", "5432")))
    p.add_argument("--user")
    p.add_argument("--corroborated", action="store_true",
                   help="Also restrict samples to this hospital encounter or unlinked samples during its ED visit")
    args = p.parse_args()
    sys.path.insert(0, str(args.model.resolve()))
    import revised_ccw as ccw

    pred = ccw.core.read_csv(args.predictions)
    panels = {y: panel(ccw, args, pred, y) for y in ("mortality", "bleeding")}
    roster = pd.concat([w[["stay_key", "t0", *LABS]] for w, _ in panels.values()]).drop_duplicates()
    if not roster.stay_key.is_unique:
        raise ValueError("Inconsistent index time or baseline by endpoint")
    labs = extract(args, roster)
    windows = ["primary", "sic"] + (["corroborated"] if args.corroborated else [])
    with threadpool_limits(limits=1):
        results = [fit(ccw, y, w, d, labs, rule) for y, (w, d) in panels.items() for rule in windows]
    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([diagnostic_counts(labs)]).to_csv(args.out / "mimic_lab_audit.csv", index=False)
    pd.DataFrame(results).to_csv(args.out / "mimic_lab_effects.csv", index=False)


if __name__ == "__main__":
    main()
