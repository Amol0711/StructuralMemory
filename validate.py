"""Reproduce the computational results for Boolean populations under a common input."""

import argparse
import json
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent / "validation"
# Hash UTF-8 text with normalized line endings for cross-platform checkouts.
INPUTS = {
    "control/input.json": "0a14c246f4786e458126ca674c56a4f0ecd503260b8fbb30be3a028b09a786c3",
    "examples/matched_schedules.dat": "a84c743cc107440e68717aa5f59d82f9b9d621c2ba903bbbdd4d9b7c17e71bc4",
    "examples/switched_root.json": "89ddaf2bc5e10cc21a7d713e5e383749fd8f11a53dc45cbc6f98d18bbda58301",
    "examples/trajectories.dat": "0a5163ebe706a6f135301d43a1b0bc50d1ef6f84ef858971c439e4e67c259c21",
    "horizons/draws.csv": "c99073a6921bc095929995d395051e7f957d3e3362acffc7e496e1f5536b3eea",
    "optima/transients.dat": "d7c3b2f188aeff43a9bd4399111be9d6ebba06f54e35a4c996c0536ae6c58021",
    "structural/runs.csv": "a8213087861bb54b1ff31d2ba7463c729b068a31474f95add8c5d2f59ee22ce5",
}
STUDIES = (
    ("Root cell profiles and numerical ranks", "examples/root_network"),
    ("Two-step growth and the hidden coordinate", "examples/cascade"),
    ("Separate and joint selection", "examples/selection"),
    ("Graphical horizons and certificates", "structural/verify"),
    ("Selection delay", "examples/delay"),
    ("Rational draws and exterior spaces", "horizons/horizons sample"),
    ("Numerical horizons from word products", "horizons/horizons words"),
    ("Finite-history log rates", "examples/finite_history"),
    ("Admissible cycles and perturbation bounds", "control/verify"),
    ("Finite-horizon minima and phase costs", "optima/verify"),
    ("Cascade and quotient ranks", "examples/cascade_ranks"),
    ("Two-chain timing and growth", "examples/two_chains"),
    ("Ranks of the two-chain products", "examples/chain_ranks"),
    ("Cyclic counts and reversal classes", "examples/cyclic_counts"),
    ("Full-state masses at fixed counts", "examples/mass"),
    ("Root horizons and scheduling bounds", "examples/scheduling"),
    ("Rounding and bounds for the log rates", "examples/rates"),
    ("Independent cycle and trajectory calculations", "examples/figures"),
)
CHECKS = (
    ("Memory, scheduling and determinant bounds", "examples/memory"),
    ("Auxin pathway and alternative readouts", "examples/root_pathway"),
    ("Two-period growth with self-copy", "examples/perturbation"),
    ("Finite-window error with self-copy", "examples/self_copy"),
    ("Common random inputs", "examples/random_input"),
    ("Exact finite horizons and modular witnesses", "horizons/horizons validation"),
    ("Minimum reversal periods", "examples/periods"),
    ("Timing table from recorded observations", "structural/benchmark"),
)
TEXT_RESULTS = {
    "examples/cascade",
    "examples/selection",
    "examples/delay",
    "examples/finite_history",
}


def calculate(command):
    """Run each calculation in a fresh interpreter with assertions enabled."""
    module, *args = command.split()
    env = os.environ.copy()
    env.pop("PYTHONOPTIMIZE", None)
    for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        env[variable] = "1"
    proc = subprocess.run(
        [sys.executable, "-B", "-X", "utf8", str(ROOT / (module + ".py")), *args],
        cwd=ROOT,
        env=env,
        stdout=subprocess.PIPE,
        text=True,
        encoding="utf-8",
    )
    if proc.returncode or not proc.stdout.strip():
        raise SystemExit(f"Calculation failed for {module}.")
    if module in TEXT_RESULTS:
        return proc.stdout.splitlines()
    result = json.loads(proc.stdout)
    if not isinstance(result, dict) or not result or result.get("status", "passed") != "passed":
        raise SystemExit(f"Unexpected result from {module}.")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--report", type=Path, metavar="FILE", help="Save the computed results to a new JSON file."
    )
    args = parser.parse_args()
    if sys.version_info < (3, 11):
        parser.error("Use Python 3.11 or later.")
    if args.report and (args.report.exists() or not args.report.parent.is_dir()):
        parser.error("Choose a new filename in an existing directory.")
    try:
        import numpy
    except ImportError:
        parser.error("Install NumPy in this Python environment.")
    print(f"Python {sys.version.split()[0]} and NumPy {numpy.__version__}")
    for name, expected in INPUTS.items():
        path = ROOT / name
        if not path.is_file():
            raise SystemExit(f"Missing data file: {name}")
        data = path.read_text(encoding="utf-8").encode("utf-8")
        if sha256(data).hexdigest() != expected:
            raise SystemExit(f"Data differ from the study inputs: {name}")
    print(f"Verified {len(INPUTS)} data files.")
    results = {}
    for label, group in (("Studies", STUDIES), ("Additional checks", CHECKS)):
        print(f"\n{label}")
        for number, (title, command) in enumerate(group, 1):
            print(f"{number:2d}/{len(group)}  {title} ... ", end="", flush=True)
            results[title] = calculate(command)
            print("passed")
    if args.report:
        with args.report.open("x", encoding="utf-8") as out:
            json.dump(results, out, indent=2, allow_nan=False)
            out.write("\n")
    print(f"\nPassed {len(STUDIES)} studies and {len(CHECKS)} additional checks.")


if __name__ == "__main__":
    main()
