"""Reuse the same equations with the enclosed decimal implementation."""
from pathlib import Path
import subprocess,sys,tempfile
root=Path(__file__).resolve().parent
if not __debug__:raise ValueError('Enable assertions')
with tempfile.TemporaryDirectory() as folder:
    path=Path(folder)
    for file in ('interval.py','HIGH/cert.py','HIGH/cover.py','HIGH/envelope.py','PAIR/certificate.py'):
        src=(root/file).read_text()
        src=src.replace('from flint import arb as R,','from interval import R,')
        if 'from flint' in src:raise ValueError(file)
        (path/Path(file).name).write_text(src)
    tasks={'wald':['cert.py verify'],'high':['cover.py verify'],
           'pair':['certificate.py 1001 1500','certificate.py 1501 3000','certificate.py 3001 7000']}
    for group in sys.argv[1:] or tasks:
        for job in tasks[group]:
            print(job,flush=True)
            subprocess.run([sys.executable,'-E','-s','-B',*job.split()],cwd=path,check=True)
