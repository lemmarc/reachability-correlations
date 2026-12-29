"""2026-12-23 UTC, exact optimization inequalities, run with root Python."""
from fractions import Fraction as q
from math import factorial

def check(name,v,z):
    if v<=z: raise ArithmeticError((name,v,z))
    print(name,(10**10*(v-z))//1)

def lower(t):
    return sum((-t)**i/factorial(i) for i in range(12))
D=q('.00465')
def M(a):
    return 4*(1+a*(q('1.65')+q('2.011')*a))+4*a*a*(q('2.01')*a+q('.82'))
check('D^3',D**3,q(1,10**7))
check('s^3',q('.022')**3,q(100,10**7))
check('survival',q('2.01'),2/(1-q('1.25')**2/(10**7-q('1.25'))))
check('branching peak',q('.41')**2*2*q('3.14')*(1-q(1,10**7)),1/(1-q(1,6*10**7)))
check('small truncation',q('1.65'),D+q('1.64')*(1+D**2))
check('small linear',q('2.011'),q('2.01')*(1+D**2))
check('moment',66,5*(q('1.25')+q('2.01')*q('4.0625')+q('1.64')*q('2.02')))
check('B bound',q('.01'),q('2.1')*D)
check('B linear',q('.5')+q('.978')*q('.5'),q('1.25')**2/(2*(1-q('1.25')/10**7)))
for z,v,b,g in [('.0093',1,'.13','2.1'),('.022',8,'.18','0')]:
    k=q('.45')
    d=q(z)
    h=2*k*k/v+4*k**3/(3*q('.99')*v*v)
    T=q('.398')*(q('1.341')*lower(q('.52')*k/3)-q('5.25')*d)
    check('negative trees',T*T*lower(h),q(b))
    check('negative compare',q('.99')*q(b)**2,max(q(g)*D,d))
check('twice negative root',4*q('.45'),q('1.341')**2)
for m,Mx,k,v,b,h in [('0','.4','.6','1.549','.26','.291'),
                     ('.4','.75','.59','1.536','.32','0'),
                     ('.75','1.07','1.05','2.049','.42','0')]:
    a,z,l,t,B,H=map(q,(m,Mx,k,v,b,h))
    check('sqrt',4*l,t*t)
    check('label gain',a/2+H/(2*l)**2,2*l/(6*q('.99')))
    T=q('.398')/(1+z*D)*(t*lower(z*z*l/6)-q('5.25')*D)
    check('positive trees',T*T*lower(H),B)
    check('positive compare',q('.99')*B**2,D*M(z))
check('partner factor',1-2*q('.0024')/(1-q(2,10**7)),q('.994'))
check('floor loss',1-2*q('1.25')*D**2,q('.999'))
check('sqrt short',q('.8'),q('.894')**2)
for u,v,w in [('1.07','1.35','.41'),('1.35','2','.53')]:
    a,z,B=map(q,(u,v,w))
    c=1+z*D
    T=q('.994')*q('.398')/c*(q('.894')*lower(z*z/30)-q('5.25')*D)
    check('integrated short',2*T*q('.999')*(a/c-q('.4'))/(1+q('1.5')*z*D),B)
    check('short compare',q('.99')*B*B,4*D*(1/a**2+q('1.65')/a+q('2.011')+q('2.01')*z+q('.82')))
def sT(s):
    return q('.994')*((1-s+s*s/2)**2/((1+s)*(1-s/2))-q('.001'))
for lo,hi,v,l,w in [(8,100,'.022',1,'.84'),(100,1000,'.047',2,'1.1'),(1000,10000,'.1',50,'1.08')]:
    z,B=q(v),q(w)
    if z**3*10**7<hi: raise ArithmeticError(z)
    c=1+z
    T=sT(z) if l==50 else q('.994')*q('.398')/c*((2 if l==1 else q('2.828'))*lower(q(l,6))-q('5.25')*z)
    check('integrated medium',2*T*q('.999')*(1/c-q(2*l,lo))/(1+q('1.5')*z),B)
    check('medium compare',q('.99')*B*B,z*(q('9.68')+q(66,lo)))
check('smax',q('.171')**3*10**7,50000)
for v,lo,a,b,d,w in [('.171',10000,'.3','1.5','.24','1.5'),('.25',50000,'.21','1.63','.18','1.29')]:
    z,alpha,beta,eps,B=map(q,(v,a,b,d,w))
    c=1+z
    g=1-alpha-c*50/lo
    GW=2*g/(1+q('1.5')*z*g)
    marc=beta/c**2-2*D**2
    doob=3/(eps**2*(alpha/c-D**2)**2*lo)
    check('m0 > L',alpha/c-D**2,q(50,lo))
    check('drift',1-beta/2-c*(50+z*z)/lo,eps)
    check('upper bound',2*sT(z)*GW*marc*(1-doob),B)
    check('upper compare',q('.99')*B**2,(q('9.68')+q(66,lo))*z/c**2)
