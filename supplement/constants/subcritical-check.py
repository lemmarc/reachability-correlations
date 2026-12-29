"""Effective subcritical constants from the proof, 2026-12-23 UTC."""
from fractions import Fraction as Q
from math import factorial

def test(name, a,b):
    if not a<b:
        raise ArithmeticError((name,a,b))
    print(name,'strict margin',b-a)


test('tree factor',Q('.91'),1-Q(8,100)-Q(160,30000))
test('n normalization',Q('.99'),(1-Q(4,6400))**5)
test('tree criterion',1,Q('.99')*Q('.91')**2*Q(3,4)**2/(Q(3,2)*Q(1,4)))
n=3000
u=Q('8.1')
test('log n',n,sum(u**j/factorial(j) for j in range(20)))
test('run ratio',(10*u+Q('3.5'))*27/n,Q('.8'))
test('long path',6*(20*u+2)/n**4,Q('.001'))
for c in (Q(1,3),Q(3,4)):
    r=c/(1-c)
    v=27*r+75*r*r+60*r**3
    test('concavity at '+str(c),Q('.18'), Q('.999')-(2-c)*(1-c)**3-(6*c+v)/n)
