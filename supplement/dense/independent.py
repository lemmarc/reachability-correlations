"""Rational interval calculation by homogeneous EGF products. Uses no external arithmetic."""
from fractions import Fraction as Q
from math import comb
from sys import argv
if not __debug__: raise ValueError('assertions required')
choose=[[comb(n,j) for j in range(n+1)] for n in range(405)]
def a(n):return Q(3,8)*Q(8,9)**(n-1)
def probe(n,u):
    p=Q(1,2)-a(n)-u*n*a(n)**2
    assert Q(48,100)<p<Q(1,2)
    q=1-p
    y=1-p/2
    b=(13*n)//10+80
    unit=1<<b
    w=b+n+52
    def powers(v):
        z=1<<w
        t=[z]
        r=(v.numerator<<w)//v.denominator
        while t[-1]:
            t.append((t[-1]*r)>>w)
        return t
    Y=powers(y)
    P=powers(q)
    one=(unit,0)
    A=[one]*(n+1)
    B=[one]
    D=[None]
    S=[None]
    E=[None,None]
    C=[]
    U=[None,None,None]
    def conv(i,X,j,Z,k,powtab=Y):
        # i,j marked labels, k additional. Mantissa midpoint and absolute error.
        total=k+i+j
        # beyond the table power all terms together have absolute mass < one unit
        s=r=0
        co=choose[k]
        stop=0
        while stop<=k and (i+stop)*(k+j-stop)<len(powtab):stop+=1
        beg=k+1
        while beg>stop and (i+beg-1)*(k+j-beg+1)<len(powtab):beg-=1
        for l in (*range(stop),*range(beg,k+1)):
            z=i+l
            exponent=z*(total-z)
            m,e=X[z];v,d=Z[total-z]
            t=powtab[exponent]
            # floor errors < 2 per step, so upper error <= 2*exponent (including rounding of v)
            h=co[l]
            s+=m*v*t*h
            r+=((abs(m)*d+abs(v)*e+e*d)*t+2*exponent*(abs(m)+e)*(abs(v)+d))*h
        mid=s>>(b+w)
        rad=(r>>(b+w))+3
        assert abs(mid)+rad<1024*unit
        return mid,rad
    for j in range(n+1):
        if j<=n-3:C.append(conv(0,A,0,A,j))
        if j==0:continue
        if j<=n-1:
            B.append((0,0))
            u1,r1=conv(0,A,0,B,j)
            B[j]=-u1,r1
            S.append((0,0))
            u2,r2=conv(1,S,0,B,j-1,P)
            S[j]=u1-u2,r1+r2
            D.append(conv(1,A,0,B,j-1))
        if 2<=j<n:E.append(conv(2,D,0,B,j-2))
        if j>=3:U.append(conv(1,S,2,E,j-3,P))
    # D also needed through n; construct D[n-1],D[n] by connected component recursion.
    for j in (n,):
        D.append((0,0))
        m,e=conv(1,D,0,A,j-1)
        D[j]=unit-m,e
    t,rt=conv(2,D,0,A,n-2)
    z,rz=conv(3,D,0,A,n-3)
    l,rl=conv(3,U,0,C,n-3)
    f=unit-t
    g=3*f-2*unit+2*z+l
    err=3*rt+2*rz+rl
    diff=g*unit-f*f
    radius=err*unit+rt*(2*abs(f)+rt)
    den=Q(y**(2*n-3)*unit**2*n*a(n)**2)
    return (diff-radius)/den,(diff+radius)/den
if __name__=='__main__':
    for n in range(90,301):
        assert probe(n,Q(65,100))[0]>0>probe(n,Q(71,100))[1],n
    print("422 signs at orders 90 to 300")
