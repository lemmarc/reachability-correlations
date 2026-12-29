"""Independent CPython integer backend for the central inequalities.
UTC 2026-12-23. Uses longer log majorant, rational term endpoints and Kronecker square.
"""
from math import comb, factorial, isqrt
from fractions import Fraction as Q
from pathlib import Path
from functools import cache
import sys

C=Path(__file__).resolve().parent
S=2**90

def check(t,w):
    if not t:raise ArithmeticError(w)

def exp_low(a):
    x=S+(a>>27)
    if x<=0:return 0
    for i in range(27):x=(x*x)>>90
    return x

def lower(x):
    return sum(x**i/factorial(i) for i in range(22))

@cache
def weights(z):
    c=Q(z,10**5)
    e=lower(-c)
    check(e>0,'exp')
    # Direct Borel at the rational lower approximant.
    num=e.numerator;den=e.denominator
    p=c.numerator*num;q=c.denominator*den
    vec=[0]
    for i in range(1,101):
        vec.append(S*(i-1)*num*i**(i-1)//(den*factorial(i)))
        num*=p;den*=q
    return vec,(c*lower(1-c)*S)//1

def fixedpower(v,j):
    if j==0:return S
    h=fixedpower(v*v>>90,j//2)
    return h*v>>90 if j%2 else h

def score(n,v,x,y):
    a,b=Q(x,10**5),Q(y,10**5)
    E=(a-1)*S//2
    D=(1+3*a-b*b/(1-b/n))*S//2
    check(501<=n<=v and Q('.8')<=a<=b<=Q('1.22') and D>0,'rectangle')
    m=350;g=1
    while (m*g)**3<100*v*v:g+=1
    if v<1800:m,g=min(v//2,700),1
    elif v<10000:m,g=700,max(1,g//2)
    m=min(m,(n-1)//g)
    def cost(N,t):
        # 12 explicit terms plus a geometric majorant from index 12
        u=-(-S*t//N)
        d=-(-S*N//(15*14*(N-t)))
        for j in range(11,-1,-1):
            d=-(-S//((3+j)*(2+j)))-(-(u*d)>>90)
        return ((E*t+D)*t*N-d*t**3)//(N*N)
    def corner(i,j,k):
        return exp_low(min(cost(N,t)+(k*S//N) for N in (n,v) for t in (i,j)))

    left,qa=weights(x);right,qb=weights(y)
    decay=fixedpower(min(qa,qb),g)
    power=S;w=[]
    for s in range(m):
        i=s*g+1;j=i+g-1
        power=power*decay>>90
        value=sum(min(left[k],right[k]) for k in range(i,min(100,j)+1))
        first=max(i,101)
        if first<=j:
            diff=isqrt((j+1)*S*S)-isqrt(first*S*S)-1
            value+=796*(12*first-13)*power*diff*10**5//(1000*12*first*S*y)
        area=(i-1)*max(0,1253*isqrt(i*S*S)-3000*S)
        w.append(value*exp_low(x*area//(10**5*2000*v))>>90)
    width=(sum(w)**2).bit_length()
    check(width>0,'packing')
    raw=sum(e<<(width*i) for i,e in enumerate(w))**2
    count=min(2*m-1,(n-1)//g-1)
    mask=(1<<width)-1
    vec=[raw>>(width*i)&mask for i in range(2*m-1)]
    check(sum(vec)==sum(w)**2,'square')
    lhs=sum(vec[i]*corner(i*g+2,(i+2)*g,6-2*b) for i in range(count))
    mean=1+Q(sum(w[i]*corner(i*g+1,(i+1)*g,-b) for i in range(m)),S*S)
    h=2*v*(1-1/b)-1
    upper=(2*v/b+h*h/4-max(Q(0),mean-h/2)**2)*Q(n,n-1)**2
    if b<1:upper=min(upper,Q(n*n,(n-1)*(n-2))*b*b*(3-2*b)/(1-b)**3)
    check(upper>0,'variance')
    return ((Q(lhs,S**3)**2*(1-b/n)*(1-Q(4,n))**2/upper-1)*10**9)//1

if __name__=='__main__':
    rows=(C/'central.tsv').read_text().splitlines()
    check(len(rows)==602,'row count')
    margins=[score(*map(int,line.split()[:4])) for line in rows]
    check(min(margins)>0,'central')
    print('Lower bound in billionths',min(margins))
