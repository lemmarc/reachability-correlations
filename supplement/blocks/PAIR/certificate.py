"""Closed blocks on P2. UTC 2026-12-23."""
from flint import arb as R,ctx
from math import comb
import sys
def require(test,*info):
    if not test:raise ArithmeticError(info)
def ref(N):
    ctx.prec=1700
    t=R(188)/(100*N)
    y=1-t
    free=[y**(-comb(i,2)) for i in range(101)]
    conn=[R(0),R(1)]
    out=[R(0),R(0)]
    for k in range(2,101):
        value=free[k]-sum(comb(k-1,i-1)*conn[i]*free[k-i] for i in range(1,k))
        conn.append(value)
        factor=value/free[k]/(t**(k-1)*k**(k-2))
        require(factor>0 and (k==2 or factor<1),N,k)
        out.append(factor.log()/(-y.log()))
    ctx.prec=120
    return out
def kl(a,b):
    return a*(a/b).log()+(1-a)*((1-a)/(1-b)).log()
def cell(N,V,a,b,C):
    U=R(1)/N
    pk=(-a).exp()
    z=a*pk
    A=R(0); nu=R(0);z0=R(0);z1=R(0)
    X=b/(1-b*U)-1
    for k in range(1,101):
        # tangent at 0 plus chord for greedy tree weight
        g=(b*k*k-k*(k-1)//2-a*a*k/2+b*b*k*k*U/2+a*C[k])
        g=max(R(0),g.upper())
        upper=pk*(g*U).exp()
        A+=N*(upper-pk)
        if k<=60:
            nu+=(k-1)*upper
            w=upper*((1+X*k*k)*U/2).exp()
            z0+=w;z1+=k*w
        pk*=z*(R(k+1)/k)**(k-1)
    # include k=61..100 in s lower tail, recompute by geometric majorant
    pk=(-a).exp()
    for k in range(1,61):pk*=z*(R(k+1)/k)**(k-1)
    Aupper=2*V*pk/(1-a*(1-a).exp())+z0*z0+X*z1*z1+2*nu/(1-U)
    medium=R(0); double=R(0)
    grid=3000
    for i in range(101*grid//V,grid//2):
        if i==0:continue
        l=R(i)/grid; r=R(i+1)/grid
        start=max(N,101*grid//(i+1))
        p=1-(-a*l).exp()
        require(p>r,i,p,r)
        cost=kl(r,p)
        if i>=840:
            u=(l-U)/(1-l)
            w=1-(-b*r/(1-b*U)).exp()
            if u>w: cost+=(1-r-U)*kl(u,w)
        require(start*cost>R('1.5'),a,b,i,start*cost)
        q=R(".4")*r/p*(R(start)/(l*(1-r))).sqrt()*(1+R(start)/grid)*(-start*cost).exp()
        if i<840:medium+=q
        else:double+=2*q
    T=(-b).exp()
    for i in range(55):T=(-b*(1-T)).exp()
    low=2*(1-T)*(A+medium)+double
    return low,Aupper,A,medium,double
if __name__=='__main__':
    N,V=map(int,sys.argv[1:])
    C=ref(N)
    for i in range(155,188):
        v=cell(N,V,R(i)/100,R(i+1)/100,C)
        if N>=1001: require(v[0]<7 and v[1]<3,i,v)
        print(i,*(z.str(8) for z in v),flush=True)
