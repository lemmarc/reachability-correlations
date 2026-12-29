"""Full replay, including the arithmetic beyond the zero counts."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from resource import getrusage, RUSAGE_CHILDREN
from subprocess import run, PIPE
from time import monotonic
import os
import re
import sys

ROOT = Path(__file__).resolve().parent
# Exclude prose, this driver and the separately checked central component.
INPUTS = 'e13958ed15bfb2a64809362f8a783b7107f2b6738433ac294afb601393f81605'
CENTRAL = b'PASS central: 840 cells, 676378 visits, 344588 accepted, 321 outside\n'
JOBS = ('finite','grid','blocks','derivatives','profile','central')
SCALARS = ('constants optimized extension subcritical-check manuscript_check '
           'super-check slope-check symbolic comparison_replay effective-check eight')
EXPECTED = {
    'finite': ['polynomial/certificate.py 90','polynomial/half.py 90','dense/bracket.py 90 300']
              + ['constants/'+name+'.py' for name in SCALARS.split()],
    'grid': ['grid/verify.py'],
    'blocks': ['blocks/LOW/low.py 0 1 2 3','blocks/CRITICAL/cover.py 0 18',
               'blocks/CRITICAL/clocks.py 1001 1220 1550 5','blocks/CRITICAL/scaled.py',
               'blocks/PAIR/certificate.py 1001 1500','blocks/PAIR/certificate.py 1501 3000',
               'blocks/PAIR/certificate.py 3001 7000','blocks/HIGH/cover.py verify',
               'blocks/HIGH/cert.py verify','66 order ranges including the infinite tail, 16 projection fills',
               'blocks/tail.py','blocks/middle.py cert','263 closed rectangles through reciprocal order zero']
}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def inventory():
    records = []
    for directory, subdirs, filenames in os.walk(ROOT, onerror=raise_walk_error):
        base = Path(directory)
        for name in subdirs + filenames:
            require(not (base/name).is_symlink(), ('symbolic link',name))
        if base == ROOT:
            subdirs.remove('central')
        for name in filenames:
            path = base/name
            require(path.is_file(), ('file',name))
            key = path.relative_to(ROOT).as_posix()
            if key != 'checksums.sha256':
                records.append((key,sha256(path.read_bytes()).hexdigest()))
    def encode(pairs):
        return ''.join(f'{h}  {name}\n' for name,h in sorted(pairs)).encode('ascii')
    manifest = encode(records)
    require(manifest == (ROOT/'checksums.sha256').read_bytes(), 'supplement inventory')
    core = encode((k,h) for k,h in records if k != 'verify.py' and not k.endswith('.md'))
    require(sha256(core).hexdigest() == INPUTS, 'reviewed arithmetic files')
    return manifest


def raise_walk_error(error):
    raise error


def confirm(job, data):
    if job in EXPECTED:
        lines = data.decode('ascii').splitlines()
        expected = EXPECTED[job] + ['All finite order joins, including refined dense interval at 90',
                                    'Passed '+job]
        for line, target in zip(lines,expected,strict=True):
            if '.py' in target:
                require(re.fullmatch(re.escape(target)+r' OK [0-9]+(?:\.[0-9]+)? s, child peak so far [0-9]+',line),
                        ('missing or incomplete job',target))
            else:
                require(line == target, ('completion',target))
    elif job in ('derivatives','profile'):
        path, size, last = (('polynomial/derivative.txt',90,b'PASS derivatives 3 through 90')
                            if job == 'derivatives' else ('stationary/limiting.txt',9,b'PASS'))
        lines = data.splitlines()
        require(len(lines) == size and lines[-1] == last and data == (ROOT/path).read_bytes(), job)
    else:
        require(job == 'central' and data == CENTRAL, 'central completion')


def stage(job):
    ball = os.environ.get('BALL',sys.executable)
    if job in EXPECTED:
        args = [sys.executable,'-IB','replay.py',job]
    elif job == 'derivatives':
        args = [ball,'-EsB','polynomial/derivative.py']
    elif job == 'profile':
        args = [sys.executable,'-ISB','stationary/limiting.py']
    else:
        require(job == 'central', job)
        args = [sys.executable,'-ISB','central/verify.py']
    start = monotonic()
    result = run(args,cwd=ROOT,stdout=PIPE,check=True)
    confirm(job, result.stdout)
    elapsed = monotonic()-start
    if job in EXPECTED:
        print(result.stdout.decode('ascii'),end='',flush=True)
    print(job,'complete',round(elapsed,2),'s',flush=True)
    return job


def complete(done):
    require(tuple(done) == JOBS, 'stage coverage')


def main():
    require(__debug__ and len(sys.argv) == 1, 'no arguments, assertions enabled')
    ball = Path(os.environ.get('BALL',sys.executable))
    require(ball.is_absolute() and ball.is_file(), 'set BALL to an absolute Python executable')
    before = inventory()
    start = monotonic()
    with ThreadPoolExecutor(max_workers=3) as pool:
        complete(pool.map(stage,JOBS))
    require(inventory() == before, 'changed during verification')
    print('Elapsed seconds', round(monotonic()-start,2),'child peak',getrusage(RUSAGE_CHILDREN).ru_maxrss)
    print('PASS', *JOBS)


if __name__ == '__main__':
    main()
