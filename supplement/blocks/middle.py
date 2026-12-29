"""Exact integer/rational middle-block reimplementation. 2026-12-23 UTC."""
from math import comb as C, factorial as fac
from fractions import Fraction as Q
from functools import lru_cache
from operator import mul
from time import monotonic
import sys

def check(test,what):
    if not test: raise ArithmeticError(what)

# Dyadic interval endpoints. No coercion of floating-point inputs.
Z=1<<120
class I:
    __slots__=('l','r')
    def __init__(self,x,y=None):
        if y is not None:
            check(x<=y,"reversed interval")
            self.l=x;self.r=y
        elif isinstance(x,int):
            self.l=self.r=x*Z
        elif isinstance(x,I):
            self.l=x.l;self.r=x.r
        else:
            assert isinstance(x,(Q,str))
            q=Q(x)*Z
            self.l=q//1;self.r=-((-q)//1)
    def __add__(self,t):
        if isinstance(t,int):return I(self.l+t*Z,self.r+t*Z)
        if isinstance(t,I):return I(self.l+t.l,self.r+t.r)
        return NotImplemented
    __radd__=__add__
    def __neg__(self):return I(-self.r,-self.l)
    def __sub__(self,t):return self+(-t)
    def __rsub__(self,t):return -self+t
    def __mul__(self,t):
        if isinstance(t,int):return I(self.l*t,self.r*t) if t>=0 else I(self.r*t,self.l*t)
        if not isinstance(t,I):return NotImplemented
        a,b=self.l,self.r;c,d=t.l,t.r
        if a>=0 and c>=0:return I(a*c>>120,-(-b*d>>120))
        s=a*c,a*d,b*c,b*d
        return I(min(s)>>120,-(-max(s)>>120))
    __rmul__=__mul__
    def __truediv__(self,t):
        if isinstance(t,int):
            check(t>0,'denom')
            return I(self.l//t,-(-self.r//t))
        check(t.l>0,'denom')
        return self*I(Z*Z//t.r,-(-Z*Z//t.l))
    def __pow__(self,n):
        if n<0:raise ValueError(n)
        if n==0:return I(1)
        if n==1:return self
        v=(self*self)**(n//2)
        return self*v if n%2 else v
    def norm(self):return I(0,max(-self.l,self.r))

class D:
    __slots__=('v','d')
    def __init__(self,v,d=0):self.v=I(v);self.d=I(d)
    def __add__(self,t):return D(self.v+t.v,self.d+t.d) if isinstance(t,D) else D(self.v+t,self.d)
    __radd__=__add__
    def __neg__(self):return D(-self.v,-self.d)
    def __sub__(self,t):return self+(-t)
    def __rsub__(self,t):return -self+t
    def __mul__(self,t):return D(self.v*t.v,self.v*t.d+self.d*t.v) if isinstance(t,D) else D(self.v*t,self.d*t)
    __rmul__=__mul__
    def __truediv__(self,t):
        if not isinstance(t,D):return D(self.v/t,self.d/t)
        v=self.v/t.v
        return D(v,(self.d-v*t.d)/t.v)
    def __pow__(self,n):return D(self.v**n,n*self.d*self.v**(n-1)) if n else D(1)

K=60
R=14
N=1001
def internal(j):
    # Exact coefficient exclusion on the union of specified components.
    # For k, (size j union k) is all minus every possible smaller size.
    table={}
    for k in range(j,K+1):
        v=[1]+[0]*(K-j+R)
        for l in range(j,k):
            b=C(k-j,l-j)
            f=[b*(-1)**i*C(l*(k-l),i) for i in range(K-l+R+1)]
            for h,a in enumerate(table[l]):
                if a:
                    for i in range(len(f)-h):v[l-j+h+i]-=a*f[i]
        check(not any(v[:k-j]) and v[k-j]==(j*k**(k-j-1) if k>j else 1),'root count')
        table[k]=v[k-j:]
    return table

def shell(k,b):
    # With z=cu, exp(sum_{l>=1} (k(k-b)/l-kc/(l+1)) z^l).
    a=[[Q(1)]]
    for i in range(1,R+1):
        s=[Q(0)]*(i+1)
        for l in range(1,i+1):
            for j,x in enumerate(a[i-l]):
                s[j]+=x*k*(k-b)/i
                s[j+1]-=x*l*k/((l+1)*i)
        a.append(s)
    M=fac(2*R)
    check(all((x*M).denominator==1 for row in a for x in row),'boundary')
    return [[int(x*M) for x in row] for row in a]

def build():
    Qtab={j:internal(j) for j in range(1,11)}
    acc=[]
    for k in range(1,K+1):
        rows=[]
        for b,m in [(0,3),(1,10)]:
            E=shell(k,b)
            for j in range(1,min(k,m)+1):
                labels=[1]+[0]*R
                for h in range(j,k):
                    for i in range(R,0,-1):labels[i]-=(h-b)*labels[i-1]
                polys=[]
                for i in range(R+1):
                    w=[0]*(2*i+1)
                    for t in range(i+1):
                        for l in range(i-t+1):
                            v=labels[i-t-l]*Qtab[j][k][l]
                            for r,z in enumerate(E[t]):w[t+l+r]+=z*v
                    polys.append(w)
                rows.append((b,j,polys))
        acc.append((k,rows))
    return acc

def expneg(z):
    # z in [0,8] dyadic. e^(-z/16) via odd and even Taylor bounds.
    check(0<=z<=8*Z,'expneg')
    t=I(z,z)/16
    p=I(1)
    for j in range(31,0,-1):p=1-p*t/j
    return I(p.l,p.r+1)**16  # remainder <= 2^-32/32! < 1/Z

def fixed(c):
    a=0;b=I('.04').r
    for _ in range(45):
        a=expneg(-(-c*(Z-a)//Z)).l
        b=expneg(c*(Z-b)//Z).r
    return I(a,b)

def extinction(c):
    t=I(fixed(c.r).l,fixed(c.l).r)
    return D(t,-t*(1-t)/(1-c*t))

# Sum monomials c^r exp(-kc) with exact integer coefficient arrays.
# Two global scales. Basis rounded at 2^-400, outputs at 2^-120.
Y=1<<400
def moments(a,b):
    ca,cb=I(a).l,I(b).r
    pa=[Z];pb=[Z]
    for i in range(K+2*R):
        pa.append(pa[-1]*ca//Z)
        pb.append(-(-pb[-1]*cb//Z))
    em=expneg(cb).l;ep=expneg(ca).r
    l=h=Y
    A=[[[0]*4 for i in range(R+1)] for j in range(15)]
    for k,rows in T:
        l=l*em//Z;h=-(-h*ep//Z)
        L=[p*l//Z for p in pa];H=[-(-p*h//Z) for p in pb]
        for b0,j,polys in rows:
            index=(j+2 if b0 else j-1)
            m=k-j
            fact=fac(K)//fac(m)
            for i,w in enumerate(polys):
                ll=lh=dl=dh=0
                for r,z in enumerate(w,m):
                    if z:
                        x,y=(L,H) if z>0 else (H,L)
                        ll+=z*x[r];lh+=z*y[r]
                        if r:
                            dl+=r*z*x[r-1];dh+=r*z*y[r-1]
                vals=(ll*fact,lh*fact,(dl-k*lh)*fact,(dh-k*ll)*fact)
                target=A[index][i]
                for r in range(4):target[r]+=vals[r]
                if index==0:
                    for r in range(4):
                        A[13][i][r]+=(k-1)*vals[r]
                        A[14][i][r]+=(k-1)*(k-2)*vals[r]
    t=extinction(I(ca,cb))
    ans=[]
    for j,row in enumerate(A):
        seq=[]
        scale=Y*fac(K)*fac(2*R)//Z
        for ll,lh,dl,dh in row:
            seq.append(D(I(ll//scale,-(-lh//scale)),I(dl//scale,-(-dh//scale))))
            scale*=N
        if j<13:seq[0]=t**(j+1 if j<3 else j-2)
        ans.append(seq)
    return ans

def horner(p,v):
    x=p[-1]
    for y in reversed(p[:-1]):x=v*x+y
    return x

def evaluate(data,c,u):
    # Divide out u exactly by writing v=v0+u*v1, etc.
    v=u*N
    a,h,l,f=[horner(data[i][1:],v)*N for i in (0,1,2,4)]
    p0=1-2*data[0][0]+data[1][0]
    p1=h-2*a
    q1=-3*a+3*h-l
    r1=f-2*horner(data[5][1:],v)*N+horner(data[6][1:],v)*N
    B=horner(data[13],v)/(1-u)
    E=-4*(1-p0)*a+(5-2*p0)*h-2*l+r1-u*p1*p1-B*(1+2*(p0+u*p1)+u*B)
    E+=horner(data[14],v)*(2*u/((1-u)*(1-2*u)))
    s=[D(1)]+[horner(data[i],v) for i in range(3,13)]
    V=-(c/(1-u*c))**2
    w=1+u*u*V
    for i in range(7):
        H=sum((-1)**j*C(i+2,j)*s[j+2] for j in range(i+3))
        if not i:E+=u*V*(1+w)*H
        else:
            factor=I(1)
            for j in range(3,i+3):factor*=1-j*u
            E+=w**2*V**i*factor*u**(i-1)*H/fac(i)
    # Direct Stirling numbers for the powered outside count.
    def raw(j):
        total=D(0)
        facs=I(1)
        for i in range(1,j+1):
            facs*=1+(2-i)*u
            stirling=sum((-1)**(i-r)*C(i,r)*r**j for r in range(i+1))//fac(i)
            total+=s[i]*stirling*facs*u**(j-i)
        return total
    return E,B,[raw(i) for i in range(4,7)]

def proof(a,b,kind,maxdepth):
    whole=I(I(a).l,I(b).r)
    x=moments(a,b)
    mid=(a+b)/2
    if kind=='below':center=moments(mid,mid)
    todo=[(0,1,0)]
    won=[]
    while todo:
        lo,hi,h=todo.pop()
        den=N<<h
        u=I(lo*Z//den,-(-hi*Z//den))
        E,B,(m4,m5,m6)=evaluate(x,D(whole,1),u)
        W=whole**3
        if kind=='above':
            gap=E.v-8*W*(m4.v.norm()+I('1e-10'))-I('1e-7')
        elif kind=='down':
            loss=I('4.22')*m4.d.norm()+I('8.26')*whole*m5.d.norm()+620*whole**2*(m6.d.norm()+I('1e-10'))
            gap=-E.d-W*loss/I('2.7')-I('.16')*W*(m4.v.norm()+I('1e-10'))-I('.00002')
        else:
            e=evaluate(center,D(mid,1),u)[0]
            gap=-e.v-(whole-I(mid))*E.d-I('.18')*B.v.norm()-I('1e-7')
        if gap.l>0:
            won.append((kind,a,b,lo,hi,den,gap.l))
        elif h<maxdepth:
            todo.extend([(lo*2+1,hi*2,h+1),(lo*2,lo*2+1,h+1)])
        else:return gap.l
    return won

if __name__=='__main__':
    start=monotonic()
    T=build()
    print('built',monotonic()-start,file=sys.stderr,flush=True)
    if sys.argv[1]=='probe':
        for a,b,kind in [('3.5','3.5','above'),('3.7','3.7004','down'),('3.7','3.702','down'),('3.8','3.805','down'),('3.88','3.881','down'),('3.9','3.91','below'),('6','6.05','below'),('7.96','8','below'),('3.9','3.904','below'),('8','8','below')]:
            for h in [0,3]:
                t=proof(Q(a),Q(b),kind,h)
                print(a,b,h,t if isinstance(t,int) else len(t),monotonic()-start,flush=True)
        exit()
    check(sys.argv[1]=='cert','argument')
    def emit(kind,a,b,depth=0):
        result=proof(a,b,kind,2)
        if isinstance(result,int):
            check(depth<8 and a<b,(kind,a,b,result))
            emit(kind,a,(a+b)/2,depth+1)
            emit(kind,(a+b)/2,b,depth+1)
        else:
            for row in result:print(*row,flush=True)
    for kind,left,right,count in [('above',Q('3.5'),Q('3.5'),1),('down',Q('3.5'),Q('3.9'),128),('below',Q('3.9'),Q(8),64)]:
        for j in range(count):
            emit(kind,left+(right-left)*j/count,left+(right-left)*(j+1)/count)
        print('complete',kind,monotonic()-start,file=sys.stderr,flush=True)
