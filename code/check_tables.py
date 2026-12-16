"""Check the saved tables against each other and against the paper.

Checks that Table 4 of the paper (the bounds U_t) agrees with the saved outputs
of both C++ programs, that the full table of all.cpp appears in the saved
transcript of a complete run, that the bounds at costs 0, 8, ..., 56 equal the
counts J(W_k) of results/ideals.out, that the totals of records and transitions
printed in the paper agree with the saved outputs, and the thresholds used in
Theorem 1 and Corollary 18.
"""
import ast
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent.parent


def read(name):
    return (ROOT / name).read_text(encoding="utf-8")


def check(ok, msg):
    if not ok:
        raise SystemExit(msg)


upper = read("results/all_cpp.out")
check(upper.strip() in read("results/replay_transcript.txt"), "saved table differs from the transcript")
primary = [list(map(int, l.split())) for l in upper.splitlines()[1:-1]]
second = [list(map(int, l.split()[:4])) for l in read("results/verify_cpp.log").splitlines()]
tex = read("paper/cost_of_a_missing_stable_pair.tex")
table = tex.split(r"\label{tab:values}", 1)[1].split(r"\midrule", 1)[1].split(r"\bottomrule", 1)[0]
levels = []
for line in table.strip().splitlines():
    nums = [int(i) for i in re.findall("[0-9]+", line)]
    check(nums[0] == len(levels), "unexpected row label")
    levels.extend(nums[1:])
check(len(levels) == 57 and levels == [r[-1] for r in primary] == [r[1] for r in second],
      "table of the paper disagrees with the programs")
prefix = ast.literal_eval(read("results/ideals.out").splitlines()[0].split(":", 1)[1].strip())
check(prefix == levels[::8], "prefix counts differ")
for rows in (primary, second):
    for col in (2, 3):
        number = format(sum(r[col] for r in rows), ",")
        check(number in tex, "total missing in the paper: " + number)
check(max(levels[:54]) == 238 and levels[54:] == [248, 248, 268], "thresholds differ")
print("Table of the paper, totals of the searches and all eight prefix counts agree.")
