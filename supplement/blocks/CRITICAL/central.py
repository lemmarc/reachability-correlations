"""2026-12-23 UTC. Joint tree classes, order blocks. Python FLINT auxiliary."""
from flint import fmpz_poly
from math import isqrt, factorial
from fractions import Fraction as F
from functools import cache
import sys

S=1<<52
def up(a,b): return -(-a//b)
def down(v): return (v*S).__floor__()

def exp_lb(v):
    if v< -30*S: return 0
    x=S+min(v,25*S)//32768
    for _ in range(15): x=(x*x)//S
    return x

def area(k): return (k-1)*max(0,1253*isqrt(k*S*S)//1000-3*S)//2

def cc(n,t,A,D,K):
    if t>=n: return -40*S
    p=up(S*n,42*(n-t))
    for z in [30,20,12,6]:
        p=up(S,z)+up(t*p,n)
    return (A*t*t+2*D*t+2*K)//(2*n)-up(t**3*p,n*n)

@cache
def coef(k): return ((k-1)*k**(k-1)*S)//factorial(k) if k>=2 else 0
def exp_minus(c):
    return sum((-c)**i/factorial(i) for i in range(16))


def tree_bins(a,b,V,g,m):
    # lower q=min(c exp(1-c)); lower e^-c and scaled b
    q=down(min(c*exp_minus(c-1) for c in (a,b)))
    if not 0<q<=S: raise ArithmeticError('q')
    # pi_k monotonic below/above optimum, so min of endpoints
    terms=[]
    for c in (a,b):
        z=down(exp_minus(c))
        h=down(c)
        p=z
        mass=[0,0]
        for k in range(2,101):
            p=p*pow(k,k-2)*h*z//(S*S*pow(k-1,k-2))
            mass.append((k-1)*p)
        terms.append(mass)
    # geometric q^g in fixed point
    A=down(a)
    Q=S
    r=q
    e=g
    while e:
        if e&1: Q=Q*r//S
        r=r*r//S
        e//=2
    ans=[]
    qpow=S
    for j in range(m):
        left=j*g+1
        stop=(j+1)*g
        qpow=qpow*Q//S
        val=sum(min(terms[0][i],terms[1][i]) for i in range(left,min(stop,100)+1))
        start=max(101,left)
        if start<=stop:
            integ=2*(isqrt((stop+1)*S*S)-isqrt(start*S*S)-1)
            val+=398*b.denominator*(12*start-13)*qpow*integ//(1000*b.numerator*12*start*S)
        ans.append(val*exp_lb(A*area(left)//(V*S))//S)
    return ans


def score(N,V,a,b,m=350):
    if not (501<=N<=V and F('.8')<=a<=b<=F('1.22')): raise ValueError('scope')
    # number of terms is a proof choice only.
    g=1
    while (m*g)**3<100*V*V and g<10**5:g+=1
    if V<1800:
        g=1
        m=min(V//2,700)
    elif V<10000:
        g=max(1,g//2)
        m=2*m
    m=min(m,(N-1)//g)
    D=down(F(1,2)+3*a/2-b*b/(2*(1-b/N)))
    K=down(6-2*b)
    A=down(a-1)
    arr=tree_bins(a,b,V,g,m)
    P=fmpz_poly(arr)**2
    total=0
    for j in range(min(P.length(),(N-1)//g-1)):
        lo=j*g+2
        hi=(j+2)*g
        v=min(cc(n,t,A,D,K) for n in (N,V) for t in (lo,hi))
        total+=int(P[j])*exp_lb(v)
    L=F(total,S**3)
    # Upper variance bound for numerator n²(P3−P2²).
    h=2*(b-1)*V/b-1
    K1=down(-b)
    first=S*S
    for j,q in enumerate(arr):
        lo=j*g+1
        hi=(j+1)*g
        v=min(cc(n,t,A,D,K1) for n in (N,V) for t in (lo,hi))
        first+=q*exp_lb(v)
    mu=max(F(first,S*S), h/2)
    upper=2*V/b+h*mu-mu**2
    if upper<=0: raise ArithmeticError('variance')
    upper*=F(N,N-1)**2
    if b<1:
        upper=min(upper,b*b*(3-2*b)/(1-b)**3*F(N*N,(N-1)*(N-2)))
    lhs=(1-b/N)*(1-F(4,N))**2*L**2
    return (10**6*(lhs/upper-1)).__floor__()

if __name__=='__main__':
    N,V=map(int,sys.argv[1:3])
    for i in range(800,1220,10):
        print(N,V,i,i+10,score(N,V,F(i,1000),F(i+10,1000)),flush=True)
