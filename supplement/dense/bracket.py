"""2026-12-23. Outward-rounded Arb evaluation of the marked EGF."""
from flint import arb, ctx, fmpq
from math import comb
import sys
def test(n,u):
    a=fmpq(3,8)*fmpq(8,9)**(n-1)
    p=fmpq(1,2)-a-u*n*a*a
    y=1-arb(p)/2
    h=(1-arb(p))/y
    A=[y**(-comb(k,2)) for k in range(n+1)]
    B=[arb(1)]
    S=[arb(0)]
    R=[]
    E=[]
    C=[]
    for k in range(n+1):
        if k:
            B.append(-sum(binomial[k][i]*A[i]*B[k-i] for i in range(1,k+1)))
            S.append(-B[k]-sum(binomial[k-1][i-1]*S[i]*B[k-i]*h**(i*(k-i)) for i in range(1,k)))
        if k<n: R.append(sum(binomial[k][i]*A[i+1]*B[k-i] for i in range(k+1)))
        if k>=1: C.append(sum(binomial[k-1][i]*A[i]*A[k-1-i] for i in range(k)))
        if 1<=k<n: E.append(sum(binomial[k-1][i]*B[i]*R[k-i] for i in range(k)))
    f=[sum(binomial[k][i]*R[i]*A[k-i+1] for i in range(k+1)) for k in range(n-1)]
    g=sum(binomial[n-3][i]*R[i]*f[n-3-i] for i in range(n-2))
    for j in range(n-2):
        v=sum(binomial[j][i-1]*S[i]*E[j-i+1]*h**(i*(j+3-i)) for i in range(1,j+2))
        g+=binomial[n-3][j]*v*C[n-3-j]
    scaled=(g/A[n]-(f[-1]/A[n])**2)/(y**(2*n-3)*n*arb(a)**2)
    if not (scaled>0 if u==fmpq(65,100) else scaled<0):
        raise ArithmeticError(n,u,scaled)
    return scaled.str(10)

if __name__=="__main__":
    low,high=map(int,sys.argv[1:])
    ctx.prec=480
    binomial=[[comb(i,j) for j in range(i+1)] for i in range(high+1)]
    for n in range(low,high+1):
        print(n,test(n,fmpq(65,100)),test(n,fmpq(71,100)),flush=True)
