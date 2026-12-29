from decimal import Decimal as D, Context, getcontext, Inexact, localcontext, ROUND_FLOOR, ROUND_CEILING, ROUND_DOWN
import math, sys, hashlib
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import factorial

def check(truth,detail):
    if not truth: raise ArithmeticError(detail)

def ceil(x):
    return x.to_integral_value(rounding=ROUND_CEILING)

def sin2(i,N,lo,hi):
    # Alternating half-cosine, starting at k=1
    L=U=D(0)
    sl=su=D('0.5')
    for k in range(1,10000):
        f=i*i
        g=16*N*N*(2*k)*(2*k-1)
        sl=lo.divide(lo.multiply(sl,f),g)
        su=hi.divide(hi.multiply(su,f),g)
        if k%2:
            L=lo.add(L,sl)
            U=hi.add(U,su)
        else:
            L=lo.subtract(L,su)
            if su.adjusted() < -lo.prec:
                return L,U
            U=hi.subtract(U,sl)
    raise ArithmeticError("cosine")

def inputs(i,N,n,R,eta,d):
    lo=Context(prec=d+600,rounding=ROUND_FLOOR)
    hi=Context(prec=d+600,rounding=ROUND_CEILING)
    p,q=sin2(i,N,lo,hi)
    check(0<p<=q<1,'p')
    Z=[]
    for c,P in [(lo,p),(hi,q)]:
        # y^-1 and h^-1 are increasing.
        other=hi if c is lo else lo
        Y=c.divide(2,other.subtract(2,P))
        H=c.add(1,c.divide(P,other.multiply(2,other.subtract(1,P))))
        u=v=a=t=D(1)
        A,T=[a],[t]
        for k in range(1,n+1):
            a=c.divide(c.multiply(c.multiply(a,R),u),k)
            t=c.multiply(c.multiply(t,eta),v)
            u=c.multiply(u,Y)
            v=c.multiply(v,H)
            A.append(a)
            T.append(t)
        Z.append((A,T,[other.divide(1,x) for x in T]))
    return Z

def convolution(a,b,n):
    # Each factor is shifted by a constant to remove negative digits.
    m=1+max(max(a).copy_abs().adjusted(),min(a).copy_abs().adjusted(),
            max(b).copy_abs().adjusted(),min(b).copy_abs().adjusted())
    m=max(1,m)
    U=D(10)**m
    width=2*m+5
    def pack(xs):
        digits=''.join(str(z+U).zfill(width) for z in xs[::-1])
        check(digits.isdigit() and len(digits)==width*len(xs), 'packing')
        return D(digits)
    check((len(a)+len(b))*width <= getcontext().prec, "packing size")
    prod=pack(a)*pack(b)
    digits=str(prod)
    check(digits.isdigit(), "product packing")
    tail=digits[-n*width:].zfill(n*width)
    out=[]
    s=D(0)
    for k in range(n):
        if k<len(a): s+=a[k]
        if k>=len(b): s-=a[k-len(b)]
        if k<len(b): s+=b[k]
        if k>=len(a): s-=b[k-len(a)]
        s+=U*(min(k+1,len(a),len(b),len(a)+len(b)-1-k)-min(k,len(a),len(b),len(a)+len(b)-k))
        out.append(D(tail[(n-k-1)*width:(n-k)*width])-U*s)
    return out

def evaluate(i,N,ns,d):
    n=ns[-1]
    x=math.sin(i/(8*N))**2/2
    c=x*n
    ratio=min(1,0.33+0.19*c)
    R=D(round(1e6*ratio*math.exp(math.lgamma(n+1)/n)*(1-x)**((n-1)/2)))/10**6
    eta=D(round(1e6*((1-2*x)/(1-x))**((n-1)/2)))/10**6
    check(R>0 and eta>0 and n<=1000 and 0<i<8*N,'scales')
    H=D(10)**d
    unit=D("1e-"+str(d))
    def down(v): return v.to_integral_value(rounding=ROUND_DOWN)
    low,high=inputs(i,N,n,R,eta,d)
    def interval(a,b):
        X=[down(z*H) for z in a]
        check(all(0<=v<=r*H<=s*H<=v+2 for v,r,s in zip(X,a,b,strict=True)),'interval')
        return X
    A0=interval(low[0],high[0])
    T=interval(low[1],high[1])
    V=interval(high[2],low[2])
    def product(a,b,k):
        return [down(v*unit) for v in convolution(a,b,k)]
    class Ball:
        def __init__(self,a,e):
            self.a,self.e=a,e
            self.norm=sum(map(abs,a))
        def inv(self):
            check(self.a[0]==H,'constant')
            ell=len(self.a)
            b=[H]
            while len(b)<ell:
                k=min(ell,len(b)*2)
                # Newton on the half-length high residual.
                r=product(self.a[:k],b,k)
                r[0]-=H
                corr=product(r,b,k)
                b=[(b[j] if j<len(b) else D(0))-corr[j] for j in range(k)]
            res=convolution(self.a,b,ell)
            res[0]-=H*H
            norm=sum(map(abs,b))
            err=sum(map(abs,res))+self.e*norm
            check(2*err<H*H,('Neumann',i,N,err.adjusted()-2*d))
            return Ball(b,ceil(2*norm*err*unit*unit))
        def __mul__(self,o):
            k=len(self.a)+len(o.a)-(n+1)
            e=ceil(unit*(self.norm*o.e+o.norm*self.e+self.e*o.e))+k
            return Ball(product(self.a,o.a,k),e)
        def __add__(self,o):
            return Ball([a+b for a,b in zip(self.a,o.a,strict=True)],self.e+o.e)
        def derivative(self,sign=1):
            return Ball([sign*k*x for k,x in enumerate(self.a) if k],self.e*(len(self.a)-1))
        def trans(self,P):
            t=P[n+1-len(self.a):]
            e=ceil(unit*(self.e*max(t)+2*(self.e+self.norm)))+len(self.a)
            return Ball([down(x*y*unit) for x,y in zip(self.a,t,strict=True)],e)
    A=Ball(A0,2*(n+1))
    B=A.inv()
    J=A.derivative()*B
    F=J*A.derivative()
    E=B.trans(T)
    U=E.inv()
    core=E.derivative(-1)*U
    K=(J.derivative()*B).trans(T)
    W=(core*K).trans(V)
    G=J*F+(A*A)*W
    vals=[]
    for k in ns:
        # f and g are ratios. Use positivity of n(n-1)A[k].
        m=k*(k-1)
        al=m*A0[k]
        ah=m*(A0[k]+2)
        fl,fh=F.a[k-2]-F.e,F.a[k-2]+F.e
        gl,gh=G.a[k-3]-G.e,G.a[k-3]+G.e
        check(min(al,fl,gl)>0,('insufficient',i,N,k,D(G.e).adjusted()-al.adjusted()))
        # Covariance bounds over a common denominator.
        a=(gl*al**2 - (k-2)*fh**2*ah)*ah
        b=(gh*ah**2 - (k-2)*fl**2*al)*al
        den=(k-2)*al**2*ah**2
        v=(a*(1<<110))//den
        if v*den>a*(1<<110): v-=1
        check(v*den<=a*(1<<110)<=b*(1<<110)<(v+1)*den,('sample',i,N,k,D(G.e).adjusted()-al.adjusted()))
        vals.append(int(v))
    return vals

def run(i,N,ns,d):
    ctx=Context(prec=30000000,Emax=99999999,Emin=-99999999)
    ctx.traps[Inexact]=True
    with localcontext(ctx):
        return evaluate(i,N,ns,d)

def worker(params):
    i,N,ns=params
    n=ns[-1]
    c=math.sin(i/(8*N))**2*n/2
    d=int(88+n*max(.50,.97-.19*c,.106*c))
    for precision in [d,d+200,d+500]:
        try:
            return run(i,N,ns,precision)
        except ArithmeticError:
            if precision==d+500:
                raise

def limits(n,N):
    def floor(a):
        k=int(8*N*math.asin(math.sqrt(a)))
        def s(j,m):
            x=Fraction(j,8*N)
            return sum((-1)**r*x**(2*r+1)/factorial(2*r+1) for r in range(m))
        check(31<k<k+32<8*N and s(k,7)**2<a<s(k+1,8)**2,'sine')
        return k
    return floor(Fraction(2,3*n))-31,floor(Fraction(16,n))+32

def main(workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for lo,N in [(501,1000),(301,500),(91,300)]:
            spans={n:limits(n,N) for n in range(lo,N+1)}
            js=range(min(a for a,b in spans.values()),max(b for a,b in spans.values())+1)
            tasks=[(j,N,[n for n,(a,b) in spans.items() if a<=j<=b]) for j in js]
            data={n:[] for n in spans}
            for step,((i,_,ns),values) in enumerate(zip(tasks,pool.map(worker,tasks),strict=True)):
                if step%100==0:
                    print(N,step,len(tasks),file=sys.stderr,flush=True)
                for n,v in zip(ns,values,strict=True):
                    check(spans[n][0]+len(data[n])==i,'index')
                    data[n].append(v)
            for n,(a,b) in spans.items():
                check(len(data[n])==b-a+1,'length')
                print(n,a+31,b-31,hashlib.sha256(' '.join(map(str,data[n])).encode('ascii')).hexdigest())
            sys.stdout.flush()

if __name__=='__main__':
    main(int(sys.argv[1]))
