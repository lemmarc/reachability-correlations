"""J' on the compact interval. Use python-flint with BITS=128."""
from ordinary import A,I,rt
def upper(t):
    if t>=4:
        return t**3/2-2+48/t**3
    b=t.upper()
    return 1+A(63)/100*b*b.sqrt()+b**3/2

def small(L,r):
    t=L*r*r
    a=L*(1-r)*(1+r)
    q=-L*t*(1-r*r/2)
    m=4*a*a+3
    d=A(41)/5*a+3
    V=9*a**3+20
    N=V.sqrt()+(160*a**3+100+8*a*a*d).sqrt()
    h=q*m+(7*a if a>=2 else 0)
    W=V+q*q*m
    E=(-4*t*a*a).exp()
    sec=t
    if a>0:
        sec=sec.min((1-E)/(4*a*a))
    lower=(E*h-N*W.sqrt()*sec).max((h-(m*W).sqrt())/2).min(A(0))
    wt=2*L.sqrt()*upper(t)*(-t*(L*(1-r*r/2))**2/2).exp()/rt
    return (lower*wt).lower()

def large(L,p,neg):
    t=L*p
    b=L*(p-1)
    v=L*(p-2)/2
    w=L.sqrt()/p.sqrt()*(-t*v*v/2).exp()/rt
    if neg:
        B=A(2)
        if b>A(1)/4:
            B=B.min(1/b).min(1/(t+b)+2/b**4)
        return (t*v*B*w*upper(t)).lower()
    B=1/(t+b)-2/b/(t+b)**3
    return (t*v*B*w*(t**3/2-2-96/t**3)).lower().max(A(0))

def compact():
    n=512
    step=A(1)/n
    cells=[I(i,i+1)*step for i in range(3*n)]
    g=A(1000)
    for i in range(100,256):
        L=I(i,i+1)/32
        first=sum(small(L,r) for r in cells[:n])*step
        second=sum(large(L,p,j<2*n) for j,p in enumerate(cells[n:],n))*step
        g=min(g,(first+second).lower())
        if i%32==0 or i==100:
            print(i,first,second,flush=True)
        assert first+second>-21,(i,first,second)
    print("Compact J 156 cells minimum",g)
if __name__=='__main__':
    compact()
