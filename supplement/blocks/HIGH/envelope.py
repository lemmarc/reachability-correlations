"""Block lower-bound pilot and exact arithmetic, 2026-12-23 UTC."""
from flint import arb as R, ctx
from functools import lru_cache
from fractions import Fraction as F
from math import floor
from time import monotonic
import sys
ctx.prec=120

def q(n):
    n=F(n)
    return R(n.numerator)/n.denominator

def maxzero(x):
    if x>0: return x
    if x<0: return R(0)
    return abs(x)

@lru_cache(maxsize=50000)
def bare(K,a):
    c=q(a)
    p=(-c).exp()
    ans=[R(0),p]
    r=c*p
    for k in range(2,K+2):
        p*=((R(k)/(k-1))**(k-2))*r
        ans.append(p)
    return ans

@lru_cache(maxsize=500)
def exceptional(n,a,limit,tau,width):
    c=q(a)
    count=ceilq((limit-tau)/width)
    v=(limit-tau)/count
    total=R(0)
    for j in range(count):
        l=q(tau+j*v); r=q(tau+(j+1)*v)
        t=(-c*l).exp(); p=1-t
        if not p>r: return R(n)
        d=r*(r/p).log()+(1-r)*((1-r)/t).log()
        if not n*d>2: return R(n)
        total+=(-n*d).exp()/(l*(1-r)).sqrt()
    return total*R(n).sqrt()*(1+q(v)*n)

def ceilq(x):
    return -floor(-x)

def test(n,ca,cb,tau,alpha,bad,prev=None,upper=None,bonus=False):
    # For all n' >= n, all c in ca..cb.
    U=1/q(n)
    lo=1/q(upper) if upper else R(0)
    C=q(cb); c=q(ca); y=1-C*U; X=C/y-1
    T=q(tau)
    K=min(140,floor(n*tau))
    pi_hi,pi_lo=bare(K,ca),bare(K,cb)
    s=muL=nuL=R(0)
    sh=mu=mu2=nu=t0=t1=z0=z1=v3=R(0)
    for k in range(1,K+1):
        a=C*k*k-k*(k-1)//2-c*c*k/2+C*C*k*k*U/2
        d=(k-1)+c*k*(k-1)-k*(k-1)//2-C*(k-1)*(k-2)/2-(1+U)*C*C*k/(2*y)-U*k**3/(6*(1-T))
        ph=pi_hi[k]*(a*lo+maxzero(a)*(U-lo)).exp()
        pl=pi_lo[k]*(d*lo-maxzero(-d)*(U-lo)).exp()
        s+=pl;muL+=k*pl;nuL+=(k-1)*pl
        sh+=ph;mu+=k*ph;mu2+=k*k*ph;nu+=(k-1)*ph
        z=((1+X*k*k)*U/2).exp()
        z0+=ph*z;z1+=(k-1)*ph*z
        t0+=ph*z*z;t1+=k*ph*z*z
        v3+=(k-1)*(k-2)*ph
    for scale in [0,1,2]:
        rate=(C-R(1)/2+scale*X/2)*T
        ratio=c*(1-c+rate).exp()
        if not ratio<1: return R(-100)
        k=K+1
        mass=pi_hi[k]*(rate*k+T/2+scale*U/2).exp()/(1-ratio)
        first=mass*(k+ratio/(1-ratio))
        second=mass*(k*k+2*k*ratio/(1-ratio)+ratio*(1+ratio)/(1-ratio)**2)
        if scale==0:
            sh+=mass;mu+=first;mu2+=second;nu+=first;v3+=second
        if scale==1:
            z0+=mass;z1+=first
        if scale==2:
            t0+=mass;t1+=first
    if not (s>0 and sh<R(1)/2 and c*(1-4*T)>1):return R(-100)
    b2=s*s+(c-1)*muL**2-2*U*mu*(mu2-s)/(1-2*T)+nuL
    v=nu/(1-U)
    b3=3*(t0**3+X*t0*t1**2)+3*z1*z0/(1-2*U)+U*v3/((1-U)*(1-2*U))
    b4=6*s*s*(s*s+(c-1)*muL**2-4*U*mu*(mu2-s)/(1-4*T)+nuL)
    h=sh+(C-1)*mu+U/(1-T)*(nu+(C-1)*(mu2-muL))
    A=q(alpha)
    g=C*C/y**2+C*maxzero(A**2/(1-A)-A)
    a=2*s-s*s
    if not (b2>0 and b4>0 and a>U*(b2+v) and U*g<1):return R(-100)
    low=3*b2-2*b3-3*v+(2*a-U*(b2+v))*(b2+v)-h*(1-2*s)*2*sh*(1-sh)
    corr=b2-2*b3+b4
    low+=corr-U*g*maxzero(corr)-g*(sh*(1-sh))**2
    if bonus:
        assert A<=R(1)/2
        mass=(s*(1-s))**2-U*maxzero(-corr)-2*U*bad
        if mass>0 and (1-2*U)*mass.sqrt()>U:
            low+= c*c*(1-2*A)/(1-A)*mass*((1-2*U)*mass.sqrt()-U)
    return low-7*bad

def row(n,start,end,tau,alpha,step,split=1,bonus=False):
    a,b,tau,alpha,step=map(F,(start,end,tau,alpha,step))
    assert a<b and a>1 and tau>0 and tau<F(1,4) and 0<alpha<1
    bad=exceptional(n,a,max(F(501,1000),1-alpha/b),tau,F(1,1000))
    total=0; worst=None; valid=True
    while a<b:
        for j in range(1,split+1):
            low=test(F(n*split,j),a,min(b,a+step),tau,alpha,bad,upper=F(n*split,j-1) if j>1 else None,bonus=bonus)
            valid=valid and bool(low>0)
            if worst is None or low<worst[0]:worst=(low,a,j)
            total+=1
        a+=step
    print('row',n,start,end,tau,alpha,step,split,'bonus',bonus,'boxes',total,'n_bad',bad.str(6),'low',worst[0].str(10),'at',worst[1],worst[2],flush=True)
    return valid

if __name__=='__main__':
    N=int(sys.argv[1])
    started=monotonic()
    for a,b,t,alpha in [('1.7','1.8','.06','.79'),('1.8','1.9','.07','.75'),('1.9','2','.08','.72'),('2','2.1','.09','.70'),('2.1','2.3','.09','.66'),('2.3','2.5','.09','.62'),('2.5','2.7','.09','.57'),('2.7','3','.09','.5'),('3','3.25','.09','.5'),('3.25','3.4','.09','.45'),('3.4','3.5','.09','.40'),('3.5','3.55','.09','.35')]:
        row(N,a,b,t,alpha,'.003',1,False)
    print('elapsed',monotonic()-started)
