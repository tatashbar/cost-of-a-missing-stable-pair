"""Compare the upper bounds of the two C++ programs at all 57 costs.

Reads results/all_cpp.out (output of all.cpp) and results/verify_cpp.log
(standard error of verify.cpp), and any further files given on the command
line (new outputs of either program). Only the bound at each cost is compared;
record counts, transition counts and times are ignored.
"""
from pathlib import Path
import sys

RESULTS = Path(__file__).resolve().parent.parent / "results"


def check(test, message):
    if not test:
        raise SystemExit(message)


def read(path):
    lines = Path(path).read_text().splitlines()
    first_program = lines[0] == "cost keys records attempts best"
    if first_program:
        check(lines[-1] == "maximum 268", f"{path}: incomplete run or different maximum")
        lines = lines[1:-1]
    check(len(lines) == 57, f"{path} has {len(lines)} rows")
    bounds = []
    for t, line in enumerate(lines):
        fields = line.split()
        check(len(fields) == 5 and int(fields[0]) == t, f"{path}: missing cost {t}")
        bounds.append(int(fields[4] if first_program else fields[1]))
    check(max(bounds[:56]) == 248 and bounds[56] == 268, f"{path}: bounds differ")
    return bounds


reference = read(RESULTS / "all_cpp.out")
for path in [RESULTS / "verify_cpp.log"] + sys.argv[1:]:
    check(read(path) == reference, f"different bound in {path}")
print("Agreed at all 57 costs. Through 55 changes: 248. At 56 changes: 268.")
