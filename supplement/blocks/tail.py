"""2026-12-23 UTC. Pure integer upper bound on the shifted Taylor tail in middle.py."""
from math import factorial
from fractions import Fraction as Q
N=501
B=10000*N
scale=10**32
best=[0]*12
def require(ok,detail):
    if not ok: raise ArithmeticError(detail)

for z in range(350,800):
    # c real in [z/100,(z+1)/100]. Disk radius .01.
    C=z+2
    E=sum(Q(z-1,100)**i/factorial(i) for i in range(40))
    # 10^24/g <= exp((z-1)/100), hence (g/10^24)^k majorizes exp(-k*Re(c)).
    g=10**24*E.denominator//E.numerator+1
    sums=[0]*12
    for k in range(1,61):
        A=(100*k*C+5000*k+C*C)*k
        R=max(10000*k,100*C)
        require(A>=R and R<B,(z,k))
        # Initial product through term 15. Successive ratios decrease.
        t=1
        for i in range(15):
            t*=A+i*R
        d=B**15*factorial(15)
        f=0
        i=15
        while 10*(A+i*R)>4*(i+1)*B:
            f=(f+t)*(i+1)*B
            d*=(i+1)*B
            t*=A+i*R
            i+=1
        e=(i+1)*B
        r=e-A-i*R
        require(r>0 and i<400,(z,k,i))
        # f/d consists of terms 15 to i-1, t/d is term i.
        upper=N*(f*r+e*t)*g**k*scale
        den=d*r*10**(24*k)
        for j in range(1,min(k,10)+1):
            q=k-j
            mass=upper*C**q*(j*k**(q-1) if q else 1)
            denom=den*100**q*factorial(q)
            clipped=mass//denom+1
            sums[j-1]+=clipped
            if j==1:
                sums[10]+=clipped*(k-1)
                sums[11]+=clipped*(k-1)*(k-2)
    best=[max(x,y) for x,y in zip(sums,best)]
print("Integer upper numerators at scale",scale)
for i,v in enumerate(best):
    print(i+1,v)
require(max(best)<scale//10**10,max(best))
print("PASS. Uniform n times value tail < 10^-10 and derivative tail < 10^-8.")
