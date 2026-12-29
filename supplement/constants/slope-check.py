"""Exact jet and forward-difference replay of the slope certificate, 2026-12-23."""
from fractions import Fraction as Q
from math import factorial


class Jet:
    # Coefficients correspond to z^j in F(c exp(z)), so D means d/dz at zero.
    def __init__(self, u):
        if isinstance(u,Jet):
            self.x=u.x
        elif isinstance(u,list):
            self.x=u
        else:
            self.x=[Q(u),Q(0),Q(0),Q(0)]

    def __add__(self,b):
        return Jet([x+y for x,y in zip(self.x,Jet(b).x)])

    __radd__=__add__
    def __neg__(self):
        return Jet([-x for x in self.x])

    def __sub__(self,b):
        return self+(-b)

    def __rsub__(self,b):
        return (-self)+b

    def __mul__(self,b):
        y=Jet(b).x
        return Jet([sum(self.x[i]*y[j-i] for i in range(j+1)) for j in range(4)])

    __rmul__=__mul__
    def __truediv__(self,b):
        y=Jet(b).x
        t=[]
        for j in range(4):
            t.append((self.x[j]-sum(t[i]*y[j-i] for i in range(j)))/y[0])
        return Jet(t)

    def __pow__(self,j):
        return self*self**(j-1) if j else Jet(1)

    def diff(self):
        return Jet([self.x[1],2*self.x[2],3*self.x[3],Q(0)])


def eval_pairs(v):
    z=(Q(1,6)+Q(23,100)*v)/(1+v)
    c=Jet([z/factorial(i) for i in range(4)])
    y=1-c
    a=c**3/y**5
    b=(2-c)*c**3/y**2
    r=c/y
    U=a*(1+2*r**3/(90*(1-r**3)))
    W=b+(r**5/(1-r**3)+r**4/(1-4*r**3))/90
    def V(t):
        return t.diff().diff()-t.diff()
    def low(t):
        return t*(Q(93,90))-(1+4*r)*V(t)/180
    q=low(a.diff()-a)
    positive=(1-c/90)*q-(2+c/(90-c))*U-2*r*(1+r)*V(U)/90
    negative=W.diff()-2*W-low(b)
    A=1-z
    B=A**3-z**3
    C=A**3-4*z**3
    d=A**4*(1+v)**4
    D=(90-z)*A**4*B**3*C**2*(1+v)**24
    return (d*((q/a).x[0]), d, D*(((positive-negative)/a).x[0]-Q(1,100)), D)


def powers(values):
    a=list(values)
    result=[Q(0)]*len(a)
    p=[Q(1)]
    for j in range(len(result)):
        for i,r in enumerate(p):
            result[i]+=r*a[0]
        a=[t-s for s,t in zip(a,a[1:])]
        p=[(s-j*t)/(j+1) for s,t in zip([Q(0)]+p,p+[Q(0)])]
    return result


rows=[eval_pairs(j) for j in range(27)]
for d,values in zip([4,4,24,24],zip(*rows),strict=True):
    a=powers(values)
    if any(a[d+1:]) or min(a[:d+1])<=0:
        raise ArithmeticError(d)
    print('degree',d,'strictly positive coefficients',d+1,'minimum',min(a[:d+1]))
