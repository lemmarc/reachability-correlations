"""Arb enclosure of ordinary marginal constants. See Appendix B."""
from flint import arb as A, arb_poly, fmpq as Q, ctx
import os
ctx.prec=int(os.getenv("BITS","112"))
assert __debug__ and ctx.prec>=112
def I(l,h):
    return A(l).union(A(h))
def ball(x):
    return A(0,A(x).abs_upper())
pi=A.pi()
rt=(2*pi).sqrt()
def makepoly(n=1681):
    D=[A(1)]
    C=[A(0)]
    f=[1/rt,A(1)/4]
    for d in range(1,n):
        D.append(D[-1]*Q((6*d-1)*(6*d-5),24*d))
        C.append(D[-1]-sum((C[j]*D[d-j]*j for j in range(1,d)),A(0))/d)
        assert C[-1]>0
        f.append(C[-1]/(A(2)**(3*d)).sqrt()/(A(3*d)/2).gamma())
    return arb_poly(f)
def nodes():
    rule=[A.legendre_p_root(48,i,weight=True) for i in range(48)]
    f=makepoly()
    for j in range(72):
        for x,w in rule:
            r=(2*j+1+x)/32
            t=r*r
            yield t, (w/16)*f(r*t)*(-t**3/24).exp()
def tay(data,a):
    N=13
    mat=[[A(0)]*5 for _ in range(N)]
    for t,w in data:
        u=t/2-a
        q=t*u
        v=w*(-q*u/2).exp()
        b=A(0)
        for k in range(N):
            row=mat[k]
            z=v
            for j in range(5):
                row[j]+=z
                z*=t
            b,v=v,(q*v-t*b)/(k+1)
    return [arb_poly([mat[k][j]+ball("1e-14") for k in range(N)]) for j in range(5)]
def compact():
    data=list(nodes())
    gap=[A(1e10)]*6
    for i in range(128):
        a=A(2*i+1)/32
        m,u,S,w,T=tay(data,a)
        l=arb_poly([a,1])
        d=S*Q(1,2)-l*u
        V=T*Q(1,4)-l*w+l*l*S
        R=T-8*l*l*S+16*l**4*m
        O=T*Q(1,2)-l*w-2*m*d
        p=[4*l*l+3-m, A(41)/5*l+3-d, 9*l**3+20-V,160*l**3+100-R,d-7*l,O]
        for j,v in enumerate(p):
            if (j==4 and i<32) or (j==5 and i<50):
                continue
            b=v(ball(A(1)/32))-ball("0.002")
            assert b>(18 if j==5 else 0),(i,j,b)
            gap[j]=min(gap[j],b.lower())
        if i==0:
            assert m(-a)+ball("0.000001") < 2
    print('Compact 128 cells. Lower bounds',gap)
if __name__=='__main__':
    compact()
