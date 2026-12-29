"""Focused rejection tests. No compiled helper or large calculation is required."""
from pathlib import Path
from runpy import run_path

base = Path(__file__).resolve().parent
checker = run_path(str(base/"verify.py"))
lines = (base/"certificate.tsv").read_text(encoding="ascii").splitlines()
rows = checker["read_rows"](lines)
d, h = checker["direct"](5)
verify = checker["verify"]
verify(5, d, h, rows[2])


def reject(label, function, *arguments):
    try:
        function(*arguments)
    except ValueError as exc:
        print(label, "rejected", exc)
    else:
        raise RuntimeError("accepted mutation " + label)


reject("truncation", checker["read_rows"], lines[:-1])
reject("missing order", checker["read_rows"], lines[:24]+lines[25:])
reject("sign reversal", verify, 5, [-x for x in d], h, rows[2])
reject("changed coefficient", verify, 5, d[:-1]+[d[-1]+1], h, rows[2])
for label, index, replacement in [
    ("wrong order", 0, "6"), ("wrong count", 3, "3"),
    ("shifted bracket", 5, str(int(rows[2][5])+1)),
]:
    row = rows[2].copy()
    row[index] = replacement
    reject(label, verify, 5, d, h, row)
