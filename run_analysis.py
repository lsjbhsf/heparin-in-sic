from pathlib import Path
from importlib.metadata import version
import argparse
import os
import subprocess
import sys

__version__ = "2.2.0"
ROOT = Path(__file__).resolve().parent
RUNTIME = {"Python": "3.12.7", "R": "4.4.1", "PostgreSQL": "13"}
PACKAGES = {"numpy":"1.26.4", "pandas":"2.2.2", "scikit-learn":"1.5.1",
            "statsmodels":"0.14.2", "scipy":"1.13.1", "matplotlib":"3.9.2",
            "seaborn":"0.13.2", "Pillow":"10.4.0", "threadpoolctl":"3.5.0"}
PUBLIC_INPUTS = {
    "mimic": ("mimiciv_hosp", "mimiciv_icu", "mimiciv_derived"),
    "eicu": ("public.derived_sofa_dynamic", "public.pivoted_lab",
             "public.pivoted_treatment_vasopressor", "public.tte_master_dataset"),
}
COHORTS = ("MIMIC-IV", "eICU")


def run(script, *args):
    command = [sys.executable, "-s", "-B", "-X", "utf8", ROOT / script]
    subprocess.run([*command, *args], check=True)


def main():
    p = argparse.ArgumentParser(description="SIC trajectory prediction and target trial emulation in MIMIC-IV and eICU")
    p.add_argument("--version", action="version", version=__version__)
    p.add_argument("inputs", type=Path, help="Patient tables and six-hour laboratory inputs")
    p.add_argument("labels", type=Path, help="96-hour assignments from trajectory/update_models.R")
    p.add_argument("data", type=Path, help="Outcome-specific panels for MIMIC-IV and eICU")
    p.add_argument("output", type=Path, help="New analysis folder")
    p.add_argument("--capture", type=Path, help="Support, sepsis and timing tables")
    p.add_argument("--diagnostics", type=Path, help="Existing diagnostics for these same inputs and labels")
    p.add_argument("--figures", action="store_true")
    p.add_argument("--mimic-database", help="PostgreSQL database for MIMIC-IV laboratory and bleeding checks")
    p.add_argument("--eicu-database", help="PostgreSQL database for eICU bleeding checks")
    p.add_argument("--entry-sources",type=Path,nargs=3,metavar=("ICUSTAYS","ADMISSIONS","PATIENT"))
    a = p.parse_args()
    for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
        os.environ[key] = "1"
    print("Analysis", __version__, {name:version(name) for name in PACKAGES})
    out = a.output
    out.mkdir(exist_ok=False,parents=True)
    model = ROOT / "ccw"
    diag, private, results = out/"diagnostics", out/"private", out/"results"
    timing = results / "timing"
    timing.mkdir(parents=True)
    if a.diagnostics:
        diag = a.diagnostics
    else:
        run("ccw/prediction_diagnostics.py", a.inputs, a.labels, diag)
    pred = diag / "all_cohort_baseline_predictions.csv"
    panels = a.data
    parts = []
    for mode in ("full", "extras"):
        for cohort in COHORTS:
            folder = out / (cohort + "_" + mode)
            run("ccw/revised_ccw.py", panels, pred, folder, "--cohorts",cohort,
                "--" + mode,"--private",private)
            parts.append(folder)
    run("ccw/combine.py", results, *parts)
    run("ccw/verify.py", results)
    run("ccw/eligible_prediction.py", a.inputs, a.labels, panels, pred, results)
    run("additional/grace_time_sensitivity.py", panels, model, pred, results)
    if a.mimic_database:
        run("additional/mimic_lab_window.py", panels, pred, out/"checks",
            "--database", a.mimic_database, "--corroborated")
    for cohort, db in (("mimic", a.mimic_database), ("eicu", a.eicu_database)):
        if db:
            run("ccw/timing_code/paired_bleeding.py", cohort, db, panels, pred,
                ROOT/"endpoint", model, timing)
    if a.mimic_database and a.eicu_database:
        run("pool_timing.py", results)
    run("ccw/descriptive.py", private, results, panels, pred, out/"summaries")
    run("endpoint/check_cluster.py",panels,pred,out)
    if a.capture:
        extra = out/"checks"
        run("additional/sensitivity.py",model,panels,a.capture,pred,extra)
        run("additional/adjunct.py",pred,extra)
        run("additional/rescore.py",model/"source",a.inputs,a.labels,a.capture,pred,extra)
        run("additional/crosscheck.py",results,extra)
        if a.entry_sources:
            run("additional/entry_timing.py",model,panels,a.capture,*a.entry_sources,extra)
    if a.figures:
        run("plots/draw_all.py",results,diag,a.inputs,a.labels,out/"figures")


if __name__ == "__main__":
    main()
