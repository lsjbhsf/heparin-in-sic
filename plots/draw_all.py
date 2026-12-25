from pathlib import Path
import argparse
import os
import subprocess
import sys

__version__ = "2.1.0"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("results", type=Path, help="effects.csv, curves.csv and balance.csv")
    parser.add_argument("diagnostics", type=Path, help="Prediction diagnostic outputs")
    parser.add_argument("inputs", type=Path, help="Laboratory and patient tables")
    parser.add_argument("labels", type=Path, help="96-hour trajectory assignments")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    work = Path(__file__).resolve().parent
    programs = [
        ("plot_outcomes.py", args.results),
        ("plot_trajectories.py", args.inputs, args.labels),
        ("plot_performance.py", args.diagnostics),
        ("plot_indicators.py", args.inputs, args.labels),
        ("plot_calibration.py", args.diagnostics),
    ]
    environment = os.environ.copy()
    environment.update(MPLBACKEND="Agg", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for name, *paths in programs:
        print(name, flush=True)
        command = [sys.executable, "-B"]
        if sys.flags.no_user_site:
            command.append("-s")
        subprocess.run([*command, work / name, *paths, args.output], check=True, env=environment)


if __name__ == "__main__":
    main()

