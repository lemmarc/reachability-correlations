"""Directed path comparison by geometric discovery clocks, 2026-12-23 UTC.

No floating point. S is the scale. Integers in the survival part round down
except quantities explicitly using up(). The final comparison is exact.
"""
from fractions import Fraction as F
from math import factorial
import sys


S=10**12

def up(a,b):
    return -(-a//b)


def exp_pos(v):
    # v represents a nonnegative lower bound. Return a lower bound for exp(v).
    term=ans=S
    for i in range(1,22):
        term=term*v//(i*S)
        ans+=term
    return ans


def one_minus_exp_neg(v):
    return 0 if v<=0 else S-up(S*S,exp_pos(min(v,20*S)))


def log_hi_neg(z):
    # upper bound on -log(z), z scaled by S
    term=S-z
    a=0
    for j in range(1,24):
        a+=up(term,j)
        term=up(term*(S-z),S)
    return a+up(term*S,24*z)


def log_pos(v):
    # v>=1, scaled. Positive atanh series for log.
    w=(v-S)*S//(v+S)
    term=w
    ans=0
    for i in range(14):
        ans+=2*term//(2*i+1)
        term=term*w*w//(S*S)
    return ans


def clock_terms(N,a,w,z):
    # w is exact rational, z is an integer fixed-point value.
    t=a*w
    B=log_pos(z+(S-z)*exp_pos(S*t.numerator//t.denominator)//S)
    A=w*(-log_hi_neg(z))+(1-w)*B
    return (N*A).__floor__(),B


def table(N,a):
    grid=[F(i,100) for i in range(1,71)]
    rows=[]
    for w in grid:
        t=w*a
        f=one_minus_exp_neg(t.numerator*S//t.denominator)
        cols=[]
        for z in [75,85,93]:
            cols.append((clock_terms(N,a,w,S*z//100), clock_terms(N,a,w-F(1,N),S*z//100)))
        rows.append((f,w.numerator,w.denominator,cols))
    return rows


def integral(N,k,rows):
    H=[]
    checkpoints=[]
    for i,(p,b,d,cols) in enumerate(rows,1):
        r=(N-k)*p*d//(N*b)-S
        f=max(0,4*r*S//(2*S+3*r)-up(2*S*S,(N-k)*r)) if r>0 else 0
        g=f
        for s,ph in checkpoints:
            for j,(t,_) in enumerate(cols):
                v=min(ph[j],t[0]-k*t[1])
                if v>0:
                    g=max(g,s*one_minus_exp_neg(v)//S)
        if i in [5,10]:
            checkpoints.append((f,[t[0]-k*t[1] for _,t in cols]))
        H.append(g)
    for i in range(len(H)-2,-1,-1):
        H[i]=max(H[i],H[i+1])
    cap=H[up(100*k,N)-1]
    return max(0,sum(min(h,cap) for h in H)//100-up(S,N))


def variance(N,a,b):
    U=b/(1-b/N)
    L=F(0)
    R=F(1)
    for i in range(21):
        t=(L+R)/2
        z=U*t
        if sum((-z)**j/factorial(j) for j in range(20))>1-t:
            R=t
        else:
            L=t
    beta=U*(2-U)/2+a*a*(3-U)*R/3+a**3*(4-U)*R**2/8
    return (R**2/4+1/(N*beta))*F(N,N-1)**2


def compare(N,a,b):
    if not (N>=501 and F('1.14')<=a<=b<=F('1.55')):
        raise ArithmeticError('domain')
    rows=table(N,a)
    # reciprocal upper bound on exp(b) from alternating polynomial for exp(-b)
    v=sum((-b)**j/factorial(j) for j in range(20))
    e=(S*v).__floor__()
    ans=0
    for k in range(2,min(120,N//10)+1):
        w=integral(N,k,rows)
        pi=((k*b)**(k-1)*e**k//(factorial(k)*S**(k-1)))
        ans+=2*(k-1)*pi*(N-k)*w
    lower=F(ans,N*S*S)
    lhs=(1-b/N)*(1-F(4,N))**2*lower**2
    rhs=variance(N,a,b)
    return (10**9*(lhs-rhs)).__floor__()


def process(N,start,stop,step):
    print('N c_lo_thousandths c_hi_thousandths gap_times_1e9_floor')
    for i in range(start,stop,step):
        j=min(i+step,stop)
        score=compare(N,F(i,1000),F(j,1000))
        print(N,i,j,score,flush=True)


if __name__=='__main__':
    process(*map(int,sys.argv[1:]))
