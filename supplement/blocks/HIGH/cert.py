"""Arb certificate for Wald dual, Dec 23 2026."""
from flint import arb as R,ctx
from time import monotonic
import sys
ctx.prec=112
def q(a,b=1):return R(a)/b
def hull(a,b):return R(a).union(R(b))
def check(x,s):
    if not x:raise ArithmeticError(s)
zero=R(0)
one=R(1)
def e1plus(v):
    if v.is_zero():return R(1)
    return v.expm1()/v
def e2plus(v):
    if v.is_zero():return q(1,2)
    return (v.expm1()-v)/(v*v)
def Ei(v):
    if abs(v)<q(1,10**8): return R(1,q(1,10**7))
    return e1plus(v.lower()).union(e1plus(v.upper()))
def Eij(v):
    def both(v):
        if abs(v)<q(1,10**8):return R(1,q(1,10**7)),R(q(1,2),q(1,10**7))
        a=v.expm1()/v
        return a,(a-1)/v
    l,m=both(v.lower()); h,k=both(v.upper())
    return l.union(h),m.union(k)

def root(c):
    a,b=zero,q(45,100)
    for _ in range(75):
        a=(-c*(1-a)).exp()
        b=(-c*(1-b)).exp()
    return hull(a,b)
class Proof:
    def __init__(self,ca,cb,N,M,slack):
        self.N=N; self.M=M
        self.ca=ca; self.cb=cb; c=self.c=hull(ca,cb)
        t=self.t=hull(root(cb),root(ca));r=self.r=1-t
        self.r3=r**3; self.const=1+2*r*r
        a1=c-1/t; a2=c*c/2-c/t; a3=c**3/6-c*c/(2*t)
        B=self.B=r*(1-c*t*t)/a1
        C=(2+t*(-1-c*(1-2*r)+c*c*r*t/2)-B*a2)/a1**2
        D=(t*(c+c*c/2*(1-2*r)-c**3/6*r*t)-B*a3-2*C*a1*a2)/a1**3
        self.C=C*q(93,100); self.D=D*q(85,100)
        self.eta=q(133,10)*(9-6*c).exp()
        self.setu(zero)
        self.level=self.large(zero)[1].lower()-slack
        self.setu(hull(1/R(M),1/R(N)))
    def setu(self,u):
        self.u=u; c=self.c
        self.psi1=c*c/2+hull(0,c**3*u/(3*(1-c*u)))
        self.h1=3*c*c/2+hull(0,3*c**3*u/(1-2*c*u))
        self.psi=c+self.psi1*u
        self.Bu=self.B+self.eta*u
        self.i=1/(1-u); self.j=1/(1-2*u); self.k=1/(1-3*u)
    def factors(self,z):
        u=self.u; ez=(self.psi*z).exp()
        w=(1-z)*ez*self.i
        e=-w*(z-u)*ez*self.i*self.j
        f=2*u*w*ez*ez*(u-z)*(u+1-2*z)*self.i**2*self.j*self.k
        return w,e,f
    def small(self,k):
        u=self.u;z=k*u;w,e,f=self.factors(z)
        A=((1-z)*self.psi*k*Ei(z*self.psi)+1-k)*self.i
        X=(k-1)*self.i
        return X*(2*(k-2)*u*self.j-self.const)-self.Bu*A-self.C*(u*A*A+e)-self.D*(u*u*A**3+3*u*A*e+f)
    def raw(self,z):
        u=self.u;w,e,f=self.factors(z)
        t=w-1
        return self.r3+(z-u)*self.i*(2*(z-2*u)*self.j-self.const)-self.Bu*t-self.C*(t*t+u*e)-self.D*(t**3+u*(3*t*e+f))-u*self.level
    def large(self,d):
        c=self.c;u=self.u;t=self.t;r=self.r;z=r+d
        v=c*d
        E1,E2=Eij(v); J1,J2=Eij(-v)
        A=c*E1-v.exp()/t
        A2=c*c*E2-c*E1/t
        Q=2+t*(r*t*c*c*J2-(1-2*r)*c*J1-(-v).exp())-self.B*A2-self.C*A*A-self.D*d*A**3
        a0=d*A
        x1=(z-1)*self.i
        X=z+u*x1
        j1=2*(z-1)*self.j
        Y=z+u*j1
        w,e,f=self.factors(z)
        ap=(1+a0)*self.i*(1+z*self.psi1*Ei(z*u*self.psi1))
        a=a0+u*ap
        lam=c*(1-z)
        pen=c*lam*lam/(1-lam)
        d2=-z*self.h1
        gp=x1*(2*Y-self.const)+2*z*j1+(1-z)*self.j*t*(-v).exp()*(x1+2*z+X*(d2*Ei(u*d2)-(u*d2).exp()*pen))
        T=gp-self.B*ap-self.eta*a-self.C*(ap*(a+a0)+e)-self.D*(ap*(a*a+a*a0+a0*a0)+3*a*e+f)
        return Q,T
    def tree(self,K):
        c=self.c;u=self.u
        pi=(-c).exp()
        coeff=c*pi
        p=self.level
        y=1-c*u
        for k in range(1,K+1):
            L=k*(k+3)//2-1
            h=c*L-k*self.psi1-k*(k-1)//2-u*(k-1)*k*(2*k-1)/(12*(1-k*u))
            d=self.small(k)-self.level
            check(self.r3+u*d>0,('small residual',k,self.r3+u*d))
            p+=pi*(d+h*(self.r3+u*d))
            pi*=coeff*(1+one/k)**(k-1)
        return p-self.r3*self.M*pi/(1-coeff*one.exp())
    def loss(self,z0,z1,steps):
        # bound any negative residual off the giant by a binomial point estimate
        p=0
        N=self.N
        for i in range(steps):
            a=z0+(z1-z0)*i/steps;b=z0+(z1-z0)*(i+1)/steps
            R0=self.raw(hull(a,b))
            if R0>0: continue
            T=(-self.ca*a).exp()
            d=b*(b/(1-T)).log()+(1-b)*((1-b)/T).log()
            check(1-T>b and d*N>2,('entropy',i,d,a,b))
            p+=q(2,5)*abs(R0)*b/(1-T)*(-N*d).exp()/(a*(1-b)).sqrt()
        return p*R(N).sqrt()*(1+(z1-z0)*N/steps)
    def giant(self,z1,depth=14):
        todo=[(z1-self.r.upper(),1-self.r.lower(),0)]
        count=0
        while todo:
            l,h,j=todo.pop()
            if l>h:continue
            v=hull(l,h);count+=1
            if self.c*(1-self.r-v)<1:
                Q,T=self.large(v)
                if v*v*Q+self.u*(T-self.level)>0:continue
                if Q>0 and T>self.level:continue
            if j>=depth:return False,(l,h,Q,T,self.level)
            m=(l+h)/2
            todo.extend([(l,m,j+1),(m,h,j+1)])
        return True,count

def runblock(N,M,lo,hi,density,slack,K,cost,steps):
    sec=monotonic()
    count=0; unknown=[]; net=10**9; tree_min=10**9; loss_max=0; leaves=0
    for a in range(lo*density,hi*density):
        left=q(a,1000*density);right=q(a+1,1000*density)
        P=Proof(left,right,N,M,q(slack,1000))
        z1=1-q(975,1000)/right
        try:
            tree=P.tree(K)
            loss=P.loss(zero,z1,steps)
            margin=tree-loss-q(cost,1000)
            verdict,result=P.giant(z1)
            if verdict:leaves+=result
            if not (verdict and margin>0):
                unknown.append((a,'giant' if not verdict else 'sign'))
            count+=1
            net=min(net,int((margin*10**8).lower().floor().unique_fmpz()))
            tree_min=min(tree_min,int((tree*10**8).lower().floor().unique_fmpz()))
            loss_max=max(loss_max,int((loss*10**8).upper().ceil().unique_fmpz()))
        except ArithmeticError as err:
            unknown.append((a,'exception'))
    print(N,M,lo,hi,density,slack,K,cost,steps,count,leaves,tree_min,loss_max,net,len(unknown),unknown[:3],round(monotonic()-sec,3),flush=True)
    return not unknown
if __name__=='__main__':
    if sys.argv[1]=='bench':
        ok=runblock(501,1000,1550,1880,1,80,60,49,300)
    elif sys.argv[1]=='verify':
        ok=True
        for a,b,j in [(1550,1600,3),(1600,1720,2),(1720,1880,2)]:
            for n,m in [(1001,1250),(1251,2000),(2001,7000)]:
                ok=runblock(n,m,a,b,j,80,125,49,300) and ok
    else: raise ValueError('mode')
    print('coverage',ok,flush=True)
    if not ok and sys.argv[1]!='bench':raise ArithmeticError('incomplete')

