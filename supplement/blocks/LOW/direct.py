"""Separate direct rational replay of block bounds without coefficient accumulation."""
from math import factorial,comb,prod
from fractions import Fraction as F
from time import monotonic
import sys

def negloss(u,N,U,m):
    # j runs of combined length L. The m-length cap leaves m-L-1 free slot choices.
    h,d=u.numerator,u.denominator
    yloop=[d**j for j in range(m+1)]
    xloop=[h**j for j in range(m+1)]
    out=(u/(1-u))**2-u**2+(u/(1-u))**4/N
    den=d**(2*m)
    for j in range(1,m//2+1):
        a=[0]*j
        a.append(xloop[j])
        for t in range(j+1,m):
            a.append(d*a[-1]+comb(t,j)*xloop[t])
        # For pivot away from s at least one additional block is needed.
        s=F(0)
        for L in range(j,m-j):
            t=m-1-L
            f=a[t]
            g=sum(comb(k,j+1)*xloop[k]*yloop[t-k] for k in range(j+1,t+1))
            s+=F(comb(L-1,j-1)*xloop[L+2]*yloop[L]*(N*f*f+(j+1)**2*g*g),L+1)
        out+=factorial(j)*s/(N**(j+1)*den)
    return out + 2*U*u**(m+2)*((m+1)-m*u)/(1-u)**2

def posloss(lo,hi,N):
    hit=hi/(N-hi*(N+1))
    p=0
    for M in range(3,26):
        free=F(prod(range(N-M+1,N-2)),N**(M-3))
        p+=comb(M+1,4)*lo**M*free*(1-hit)**(2*M*(M-1))
    return p*(1-hi/N)
def run(lo,hi,m,k):
    least=10000
    for j in range(100,k):
        a,b=F(j,300),F(j+1,300)
        gap=posloss(a,b,lo)-negloss(b,lo,hi,m)
        if type(gap) is not F: raise ArithmeticError("rationality")
        if gap<=0:
            raise ArithmeticError((lo,j))
        least=min(gap,least)
    print(lo,hi,k-100,least*10**9//1,flush=True)
if __name__=='__main__':
    for args in [(501,1000,75,255),(1001,2000,100,264),(2001,10000,125,270),(10001,100000,160,270)]:
        start=monotonic()
        run(*args)
        print(args[0],monotonic()-start,file=sys.stderr,flush=True)
