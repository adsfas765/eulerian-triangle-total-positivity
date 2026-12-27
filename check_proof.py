"""Verify the finite assertions of the proof, with Python 3.10+ only.

python -I -B -S check_proof.py               (all 64 distinct layers)
python -I -B -S check_proof.py --quick       (geometry and analytic constants only)
python -I -B -S check_proof.py --jobs 2      (run two low-layer subprocesses)
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

BASE = Path(__file__).resolve().parent
SCALAR = ("A/angle.py", "Main/cusp.py", "Main/geometry.py", "A/e0.py",
          "B/explicit.py", "Main/right.py")


def run(rel, *args):
    f = BASE / rel
    return subprocess.run(
        [sys.executable, "-I", "-B", "-S", "-X", "utf8", str(f), *args],
        check=True, cwd=f.parent, stdout=subprocess.PIPE,
        encoding="utf-8").stdout.strip()


def one(d):
    return run("A/direct.py", str(d))


def main():
    if not __debug__ or sys.version_info < (3, 10):
        raise SystemExit("Enable assertions and use Python 3.10+.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--quick", action="store_true")
    a = p.parse_args()
    if a.jobs < 1:
        p.error("jobs must be positive")
    for f in SCALAR:
        print("====", f, "====", flush=True)
        print(run(f), flush=True)
    if a.quick:
        print("Scalar checks passed. --quick did NOT run layers 1..64.")
        return
    lines = (BASE/"A"/"direct_checks.txt").read_text(encoding="utf-8-sig").strip().splitlines()
    if len(lines) != 64:
        raise ValueError("Expected 64 reference lines")
    print("==== A/direct.py ====", flush=True)
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        for d, out in enumerate(pool.map(one, range(1, 65)), start=1):
            print(out, flush=True)
            if out != lines[d-1].strip() or not out.startswith("p "+str(d)+" "):
                raise ValueError("Output differs at layer "+str(d))
    print("Scalar bounds and all 64 layers passed. Output matched the reference.")


if __name__ == "__main__":
    main()
