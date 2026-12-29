"""Directed decimal bounds for the survival and Taylor estimates."""
from decimal import Decimal as D, getcontext, localcontext, ROUND_FLOOR, ROUND_CEILING
from math import factorial
from pathlib import Path
from fractions import Fraction as Q
base=Path(__file__).resolve().parent
getcontext().prec=42
getcontext().rounding=ROUND_FLOOR
def up(fn):
    with localcontext() as c:
        c.rounding=ROUND_CEILING
        return fn()
def exp_low(x):return x.exp().next_minus()
def exp_hi(x):return x.exp().next_plus()
def log_low(x):return x.ln().next_minus()
one=D(1)
def pospow(x,k):
    assert x>=0 and k>=0
    if k==0:return one
    if k==1:return x
    y=pospow(x*x,k//2)
    return y*x if k%2 else y
def clock(n,i,j,scaled):
    a,b=[1+D(t)/10000 if scaled else D(t)/1000 for t in (i,j)]
    h=(Q(a)-1)/30 if scaled else Q(1,100)
    K=min(n//10,int(n*(Q(a)-1)/Q(a)),int(6/(Q(a)-1)**2)) if scaled else min(120,n//10)
    def real(q):return D(q.numerator)/q.denominator
    def zterms(w):
        assert w>0
        return [(up(lambda:real(w))*log_low(z),
                 log_low(z+(1-z)*exp_low(a*real(w)))) for z in map(D,('.75','.85','.93'))]
    rows=[]
    for r in range(1,(60 if scaled else 70)+1):
        w=r*h
        rows.append(((1-exp_hi((a*real(w)).copy_negate()))/up(lambda:real(w)),zterms(w),zterms(w-Q(1,n))))
    def integral(k):
        H=[]; prior=[]
        def logbound(t,w):
            assert 1-Q(k,n)-w>=0 and all(x>=0 for _,x in t)
            return [n*(v+real(1-Q(k,n)-w)*b0) for v,b0 in t]
        for r,(p,now,early) in enumerate(rows,1):
            gap=p*(n-k)/n-1
            v=0
            if gap>0:
                den=(n-k)*gap
                v=max(0,4*gap/up(lambda:2+3*gap)-up(lambda:2/den))
            t=logbound(now,r*h)
            H.append(max([v]+[s*(1-exp_hi(min(u,w).copy_negate())) for s,old in prior
                                for u,w in zip(t,old) if min(u,w)>0]))
            if r in (5,10):prior.append((v,logbound(early,r*h-Q(1,n))))
        index=-(-k*h.denominator//(n*h.numerator))-1
        if index>=len(H):return 0
        H=[max(H[j:]) for j in range(len(H))]
        return max(0,real(h)*sum(min(v,H[index]) for v in H)-up(lambda:one/n))
    e=exp_low(-b)
    mass=e; group=0; last=1; total=0
    for k in range(2,K+1):
        q=D(k)/(k-1)
        mass*=b*e*(pospow(q,k-2))
        group+=(k-1)*mass
        if not scaled or k-last>=max(1,k//50) or k==K:
            assert Q(k,n-k)<=Q(a)-1
            total+=2*group*(n-k)*integral(k)/n
            last=k;group=0
    left=(1-up(lambda:b/n))*pospow(1-up(lambda:D(4)/n),2)*pospow(total,2)
    U=up(lambda:real(Q(b)/(1-Q(b)/n)))
    l,r=D(0),D(1)
    for _ in range(40):
        mid=(l+r)/2
        if 1-mid<exp_low(up(lambda:U*mid).copy_negate()):r=mid
        else:l=mid
    beta=U*(2-U)/2+a*a*(3-U)*r/3+pospow(a,3)*(4-U)*r*r/8
    assert 1<U<2 and beta>0
    den=n*beta
    return left-up(lambda:(r*r/4+1/den)*pospow(D(n)/(n-1),2))
def tail():
    with localcontext() as ctx:
        ctx.rounding=ROUND_CEILING
        worst=0
        for i in range(350,800):
            c=D(i+2)/100
            e=exp_hi(-D(i-1)/100)
            sums=[0]*12
            for k in range(1,61):
                A=k*(k*c+D(k)/2+c*c)
                R=max(c,D(k))
                t=one; v=0
                for m in range(101):
                    if m>=15:v+=t
                    t*= (A+m*R)/(1001*(m+1))
                assert (A+101*R)/(1001*102)<D('.5') and A>=R
                v+=2*t
                for j in range(1,min(k,10)+1):
                    f=j*k**(k-j-1) if k>j else 1
                    x=1001*v*pospow(e,k)*pospow(c,k-j)*f/factorial(k-j)
                    sums[j-1]+=x
                    if j==1:
                        sums[10]+=x*(k-1)
                        sums[11]+=x*(k-1)*(k-2)
            worst=max(worst,*sums)
        assert worst<D('1e-10')
        print('Taylor value tail bound',worst,'derivative at most 100 times this')
if __name__=='__main__':
    if not __debug__:raise ValueError
    for f,shift,N in [('clocks1001',False,66),('scaled',True,24)]:
        rows=(base/'CRITICAL'/(f+'.tsv')).read_text().splitlines()[int(not shift):]
        values=[clock(*map(int,r.split()[:3]),shift) for r in rows]
        print(f,len(values),min(values),flush=True)
        assert len(values)==N and min(values)>0
    tail()

