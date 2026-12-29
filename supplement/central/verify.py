"""Rebuild both integer verifiers in an empty directory and check full coverage."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
import tempfile

FILES = {
    "fixed.cpp": "1d169c8dd13af47dff285c6aea59164bccebd6e97c6806501658432b0e794f5b",
    "core.txt": "ee170e6fcb40ecdfbf8000526d7a724f831327412f4ee7fadfffee71fa1c0ae6",
    "upper.txt": "9321a5b7fa9e8718a6ff423a01769c3f84974c75545a89b350eb24af6e24a337",
}
# Input, number of slabs, least slope numerator, full stdout SHA-256.
GRIDS = (
    ("core.txt", 10, 28387309727, "56b6e43fb6df27d3581874010c70eaa58bb66c6e2712f3d9a0d86ef4cbe848b2"),
    ("upper.txt", 14, 140823988362, "26b5bc4b40b687b806eeb1f84d3f3258322c76a6130c28286955da8af51a7503"),
)


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def check_log(data, height, minimum, digest):
    lines = data.decode("ascii").splitlines()
    need(len(lines) == height + 2, "incomplete grid")
    need(lines[0] == f"minimum fb * 10^12 = {minimum}", "corner slope")
    need(lines[-1] == "complete S=140737488355328", "completion marker")
    previous = (0, 0, 0)
    for i, line in enumerate(lines[1:-1], 1):
        fields = line.split()
        cells, visits, accepted, outside = map(int, fields[:8:2])
        need(cells == i * (420 // height), "skipped cells")
        need(visits == 2 * (accepted + outside) - 16*cells, "tree coverage")
        need(visits > previous[0] and accepted > previous[1] and outside >= previous[2],
             "inconsistent counters")
        need(len(fields) == 15 and 0 <= int(fields[9]) <= 39 and min(map(int, fields[-3:])) > 0,
             "resolution or sign")
        previous = visits, accepted, outside
    need(sha256(data).hexdigest() == digest, "unexpected verification transcript")
    return cells, visits, accepted, outside


def verify():
    need(len(sys.argv) == 1 and __debug__, "use no arguments or optimization")
    root = Path(__file__).resolve().parent
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name, digest in FILES.items():
            path = root / name
            need(path.is_file() and not path.is_symlink(), name)
            data = path.read_bytes()
            need(sha256(data).hexdigest() == digest, name)
            (work / name).write_bytes(data)
        for index, (name, height, minimum, digest) in enumerate(GRIDS):
            binary = f"check-{index}"
            subprocess.run(["c++", "-std=c++20", "-O3", f"-DUPPER_GRID={index}",
                            "fixed.cpp", "-o", binary], cwd=work, check=True)
            result = subprocess.run(["./"+binary, name], cwd=work, check=True,
                                    stdout=subprocess.PIPE)
            results.append(check_log(result.stdout, height, minimum, digest))
    need(results == [(420, 318440, 162409, 171), (420, 357938, 182179, 150)],
         "both grids required")
    print("PASS central: 840 cells, 676378 visits, 344588 accepted, 321 outside")


if __name__ == "__main__":
    verify()
