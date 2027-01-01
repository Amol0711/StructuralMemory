"""Run the twelve exact checks with Python 3.10+ and its standard library."""
from pathlib import Path
from subprocess import run
from sys import executable, version_info

if __name__ == "__main__":
    if version_info < (3, 10):
        raise SystemExit("Use Python 3.10 or later.")
    location = Path(__file__).resolve().parent
    tests = ("check_control", "check_cascade", "check_timing", "check_component",
             "check_windows", "check_wiring", "check_parameters", "check_separation",
             "check_certificates", "sharpness", "check_bounds", "check_cutoff")
    for name in tests:
        print("\nRunning", name, flush=True)
        run([executable, "-B", "-E", name+".py"], check=True, cwd=location)
    print("\nAll twelve checks passed.")
