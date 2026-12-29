"""Exact endpoint tests for the projection extension, 2026-12-23 UTC."""
from fractions import Fraction as F
from math import factorial


def need(label,x):
    if x<=0:
        raise ArithmeticError((label,x))
    print(label,'strict margin times 10^12 rounded down:',x*10**12//1)


def upper(v,j=24):
    return 1/sum(v**i/factorial(i) for i in range(j+1))


def lower(v):
    return sum((-v)**i/factorial(i) for i in range(20))


n=10**7
L=1000
y=1-F('1.55')/n
need('normalization',y*(1-F(4,n))**2-F('.999'))
need('upper exponent',F('1e-6')-(1/y-1)*F('1.55'))
need('upper cap tail',F('1e-8')-upper(F(500)))
need('marking factor',F('.001')-F(2*L,n-2))
need('tree log residual',1+F('1.55')-F('1.55')**2/y)
need('tree cutoff',F('.25')-F(L,n-L))
need('log 1.25 below .224',1-F('1.25')*upper(F('.224')))
need('tree tail',F('1e-8')-upper(F(26),60)/(1-upper(F('.026'))))
need('lower concentration',F('1e-8')-n*upper(F(80),60))
rows=[(1250,1350,320,510,530),(1350,1400,400,560,488),
      (1400,1470,450,610,437),(1470,1500,520,610,417),(1500,1550,555,630,386)]
for values in rows:
    a,b,g,R,z=map(lambda k:F(k,1000),values)
    print('interval',a,b)
    need('upper exponent gap',R-1+lower(b*R)-F('.006'))
    need('quadratic bound',((R+F('.002'))**2-(R+F('.001'))**2)/4-F('1e-8'))
    need('smaller root',min(lower(b*(1-z))-z,1-b*z))
    d=b*z*z/(1-b*z)
    u=F('.989')*a-1
    v=2*u/(1+F('1.5')*u)
    need('offspring range',min(u,F(2,3)-u))
    for t in [F('.00999'),g]:
        need('discovery gap',F('.9998')*(1-upper(a*t))-t-F('.002'))
    eps=F('1e-8')
    need('marking losses',F('.999')*(d-eps)*(v-eps)*(g-F('1e-6'))-F('.995')*d*v*g)
    need('final sign',F('.999')*(4*F('.995')*d*v*g)**2-(R+F('.002'))**2)
