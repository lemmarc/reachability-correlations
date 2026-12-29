"""2026-12-23 UTC. Closed n,c block test. Pure integer arithmetic."""
from math import comb, factorial, lcm
from fractions import Fraction as Q
import sys, time, resource
blocks=[(501,1000,75,85),(1001,2000,100,88),(2001,10000,125,90),(10001,100000,160,90)]

def require(ok,why):
    if not ok:
        raise ArithmeticError(why)

def correction(N,m):
    # Accumulate j>=1 terms, denominators N^(j+1)*(L+1).
    LCM=lcm(*range(1,m+1))
    J=m//2
    P=[0]*(2*m+1)
    choose=[[comb(i,j) for j in range(J+2)] for i in range(m+1)]
    for j in range(1,J+1):
        scaled=factorial(j)*N**(J-j)
        for L in range(j,m-j):
            a=scaled*comb(L-1,j-1)*(LCM//(L+1))
            for u in range(L+j+1,m+1):
                C=choose[u-1-L]
                for v in range(u,m+1):
                    B=choose[v-1-L]
                    mass=N*C[j]*B[j]+(j+1)**2*C[j+1]*B[j+1]
                    P[u+v-L]+=a*mass*(1+(u!=v))
    return P,N**(J+1)*LCM

def horner(P,z):
    t,w=z.numerator,z.denominator
    val=P[-1]
    b=1
    for i in range(len(P)-2,-1,-1):
        b*=w
        val=t*val+b*P[i]
    return Q(val,b)

def positive(N,a,b):
    Z=1-b/(N-(N+1)*b)
    require(0<Z<1,(N,a,b))
    # Use survival powers rounded downward to fixed-point integers.
    scale=10**18
    T=Z.numerator*scale//Z.denominator
    v=scale
    total=0
    fraction=Q(1)
    for M in range(3,26):
        if M>3: fraction*=Q(N-M+1,N)
        goal=2*M*(M-1)
        if M==3: prev=0
        for k in range(prev,goal):
            v=v*T//scale
        prev=goal
        total+=comb(M+1,4)*a**M*fraction*v
    return (1-b/N)*total/scale

def run(block):
    N,U,m,bmax=blocks[block]
    P,den=correction(N,m)
    step=Q(1,300)
    lo=Q(1,3)
    count=0
    gap=10**9
    while lo<Q(bmax,100):
        hi=lo+step
        r=hi/(1-hi)
        A=positive(N,lo,hi)
        B=r*r-hi*hi+r**4/N+horner(P,hi)/den
        C=2*U*r*r*hi**m*(1+m*(1-hi))
        if A<=B+C:
            raise ArithmeticError((N,lo,hi,float(A),float(B),float(C)))
        if A-B-C<gap:gap,where=A-B-C,lo
        count+=1
        lo=hi
    require(lo==Q(bmax,100),'end')
    print("PASS",N,U,"max_c",lo,"m",m,"cells",count,"gap times 10^9 rounded down",gap*10**9//1,"at",where,flush=True)

if __name__=='__main__':
    for b in map(int,sys.argv[1:]):
        begin=time.monotonic()
        run(b)
        r=resource.getrusage(resource.RUSAGE_SELF)
        print("resources",b,round(time.monotonic()-begin,6),r.ru_utime,r.ru_stime,r.ru_maxrss,flush=True,file=sys.stderr)
