"""Optional failure tests. All files are created in a temporary directory."""
import importlib.util
from pathlib import Path
from subprocess import run, PIPE
import sys
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("driver", root/"verify.py")
driver = importlib.util.module_from_spec(spec)
spec.loader.exec_module(driver)


def reject(args, directory, reason):
    proc = run(args, cwd=directory, stdout=PIPE, stderr=PIPE)
    if proc.returncode == 0 or reason not in proc.stderr:
        raise RuntimeError("fault went undetected or failed for a different reason")


with TemporaryDirectory() as folder:
    work = Path(folder)
    for name in ("verify.py", "fixed.cpp", "core.txt"):
        (work/name).write_bytes((root/name).read_bytes())
    command = [sys.executable, "-ISB", "verify.py"]
    reject(command, work, b"upper.txt")
    (work/"upper.txt").write_bytes((root/"core.txt").read_bytes())
    reject(command, work, b"upper.txt")
    (work/"upper.txt").write_bytes((root/"upper.txt").read_bytes())
    reject(command + ["core"], work, b"no arguments")
    for index, (name, height, minimum, digest) in enumerate(driver.GRIDS):
        run(["c++", "-std=c++20", "-O3", f"-DUPPER_GRID={index}",
             "fixed.cpp", "-o", "test"], cwd=work, check=True)
        data = (work/name).read_bytes()
        log = run(["./test", name], cwd=work, stdout=PIPE, check=True).stdout
        driver.check_log(log, height, minimum, digest)
        for fault in (b"", log.rsplit(b"complete", 1)[0],
                      log.replace(b" visits", b"0 visits", 1),
                      log.replace(b"scaled minima ", b"scaled minima -", 1)):
            try:
                driver.check_log(fault, height, minimum, digest)
            except ValueError:
                continue
            raise RuntimeError("accepted incomplete or invalid result")
        for fault, reason in ((data.replace(b" 75 ", b" 74 ", 1), b"mesh"),
                              (data.replace(b"-160", b"-159", 1), b"shift list"),
                              (data.rsplit(b"\n", 2)[0], b"integer input"),
                              (data + b"0\n", b"end of file")):
            (work/"bad.txt").write_bytes(fault)
            reject(["./test", "bad.txt"], work, reason)
print("PASS central failure tests 19")
