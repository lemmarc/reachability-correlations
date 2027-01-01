"""Check the printed Arb lower endpoints using exact rational arithmetic."""
from fractions import Fraction as Q
from pathlib import Path
import re, sys

def check(name, prefix, limits):
    rows = (results / (name + ".txt")).read_text().splitlines()
    row, = [r for r in rows if r.startswith(prefix)]
    matches = re.findall(r"\[([-+.0-9e]+) \+/- ([+.0-9e-]+)\]", row)
    # The last tail row also contains diagnostic balls.
    if name == "tail":
        matches = matches[-2:]
    if len(matches) != len(limits):
        raise ValueError((name, matches))
    for (m, r), bound in zip(matches, limits):
        if Q(r) < 0 or Q(m)-Q(r) <= Q(bound):
            raise ArithmeticError((name, m, r, bound))
    print(name, "strict lower checks", *limits)

if __name__ == "__main__":
    results = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/"results"
    check("negative", "0 ", [".4861987"])
    check("positive", "399 ", [".372074662"])
    check("ordinary", "Compact 128", ".8788 1.2405 9.3050 50.5010 1.1552 21.3296".split())
    check("lower", "Compact J 156", ["-18.322"])
    check("tail", "m, d,", ["20.2186", "-7.0651"])
