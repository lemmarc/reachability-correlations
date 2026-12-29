"""All endpoints exact, all tests strict, 2026-12-23 UTC."""
from envelope import row
from fractions import Fraction as F
from time import monotonic
import sys

# n lower, c lower, c upper, tau, alpha, row width, c cell width, reciprocal divisions
table=[
(15001,'1.5','1.55','.04','.82','.02','.001',1),
(7001,'1.55','1.6','.046','.82','.02','.001',1),
(5001,'1.6','1.64','.05','.82','.02','.001',1),
(3001,'1.64','1.7','.055','.8','.02','.001',1),
(2001,'1.7','1.77','.06','.78','.02','.001',1),
(1501,'1.77','1.88','.065','.77','.01','.001',2),
(1001,'1.88','1.95','.07','.765','.01','.001',2),
(1001,'1.95','2.05','.08','.72','.025','.001',1),
(1001,'2.05','2.3','.09','.68','.05','.002',1),
(1001,'2.3','2.5','.09','.62','.1','.002',1),
(1001,'2.5','2.7','.09','.57','.1','.002',1),
(1001,'2.7','3','.09','.50','.1','.002',1),
(1001,'3','3.25','.09','.5','.25','.002',1),
(1001,'3.25','3.4','.09','.45','.15','.002',1),
(1001,'3.4','3.5','.09','.4','.1','.001',1),
(1001,'3.5','3.55','.09','.35','.05','.0005',2),
]

if not __debug__:raise ArithmeticError('assertions required')
start=monotonic()
lost=[]
for N,a,b,tau,alpha,w,d,s in table:
    c=F(a)
    if sys.argv[1]=='benchmark': N=501
    while c<F(b):
        nxt=min(F(b),c+F(w))
        if not row(N,c,nxt,tau,alpha,d,s,c>=F('3.5')):
            lost.append((N,c,nxt))
        c=nxt
print('coverage failures',len(lost),lost,'seconds',monotonic()-start)
if sys.argv[1]=='verify' and lost:raise ArithmeticError('incomplete')
