"""Focused failures of the actual domain validators. No input is rewritten."""
import runpy
from pathlib import Path
d=runpy.run_path(str(Path(__file__).with_name('replay.py')))
tile,finite,read=map(d.get,['tile','finite','read'])
z=read('blocks/middle.tsv')
a=read('polynomial/certificate.tsv')
b=read('grid/certificate.txt')
finite(a,b)
tile(z)
def reject(name,fn,*args):
    try:fn(*args)
    except ValueError as error:print('Rejected',name,error)
    else:raise ArithmeticError(name)
reject('missing last rectangle',tile,z.rsplit('\n',2)[0])
reject('missing reciprocal origin',tile,z.replace('0 1 1001','1 2 2002',1))
reject('wrong slope',tile,z.replace('down','above',1))
reject('negative residual',tile,z.replace('1001 864','1001 -864',1))
reject('gap in c',tile,z.replace('1121/320','112099/32000',1))
reject('wrong root count',finite,a.replace('3\t6\t3\t0','3\t6\t3\t1',1),b)
reject('wrong graph order',finite,a,b.replace('91 205','92 205',1))
reject('shifted interval',finite,a,b.replace('91 205','91 204',1))
reject('truncated grid',finite,a,b.rsplit('\n',3)[0])
