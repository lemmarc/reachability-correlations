"""Critical comparison constants, 2026-12-23 UTC, exact standard-library arithmetic."""
from fractions import Fraction as Q
from math import factorial, isqrt


def check(label,small,big):
    if not small < big:
        raise ArithmeticError((label,small,big))
    print(label,'strict margin times 10^12 rounded down:', (big-small)*10**12//1)


def lower(t):
    # Lower Taylor bound for e^(-t), t≥0.
    return sum((-t)**i/factorial(i) for i in range(12))


def upper(t):
    return 1/sum(t**i/factorial(i) for i in range(25))


n=10**12
d0=Q('0.0001')
cmax=Q('1.25')
cmin=Q('.9995')
y=1-cmax/n
check('lower c',Q(100,n),Q('.0005')**3)
check('test coefficient',Q('.99'),y*(1-Q(4,n))**4)
check('drift at c below 1',2/cmin,Q('2.01'))
check('GW survival upper',2/(1-cmax**2/(n-cmax)),Q('2.01'))
check('critical first moment factor',
      d0+Q('2.01')*2*(1+d0**2)+4*Q('1.001'),Q('8.1'))
check('critical second moment factor',
      4*(1+2*Q('8.1'))+4*4*Q('6.02'),166)
for z,Z,u,b,q in [(1,'1.001','.01',20,8),(16,'4.001','.01',13,100),(100,'10.01','.25','8.85',10**6)]:
    Z,u=Q(Z),Q(u)
    check('ceil root '+str(z),z+u*u,Z*Z)
    check('moment factor '+str(z),
          4*(1+u+Q('2.01')*(z+u*u)+4*Z)/q+
          4*(Q('2.01')+Q(2,isqrt(z))),Q(b))

check('tree-cost remainder',cmax**2/(2*y),Q('.5')+cmin/2)
check('Stirling prefactor',2*Q(22,7)*Q('.398')**2,1)
check('conditional partner exclusion',Q('.999'),1-2*d0/(1-d0-Q(2,n)))
check('negative c log bound',1/(2*cmin),Q('.51'))
check('tree log error for 0<s≤d0',2*Q('.45')**3/Q('.9999'),Q('.183'))
check('tree log error for s≤0',Q('.183')+Q('1.5')*Q('.45')**2,Q('.49'))
check('s>d0 gain',Q('.9')/(1-d0),1)
check('twice root .45',Q('1.341')**2,4*Q('.45'))
for H,b,d,C,z,B,v in [
        ('.49','.51','.0005',1,'.45','1.341','.29'),
        ('.183','.5','.0001','1.0002','.45','1.341','.39'),
        (0,2,'.0001','1.0002','.45','1.341','.39'),
        (0,'.5','.01','1.01',1,2,'.62')]:
    H,b,d,C,z,B,v=map(Q,(H,b,d,C,z,B,v))
    check('tree factor '+str(H)+' '+str(b),v,
          Q('.999')*Q('.398')/C*lower(H)*(B*lower(b*z/3)-Q('5.25')*d))
check('negative s',Q('.0005'),Q('.99')*Q('.29')**4)
check('near zero s',Q('2.01')*d0,Q('.99')*Q('.29')**4)
check('inside window',166*d0,Q('.99')*Q('.39')**4)

check('middle mean',Q('.54'),1-Q(1,3)-Q('1.01')/8)
check('middle survival',Q('1.04'),Q('1.08')/(1+Q('1.5')*Q('.54')*Q('.01')))
check('middle target',Q('.32'),1/(3*Q('1.01'))-2*d0**2)
check('middle P22',Q('.39'),2*Q('.62')*Q('.32'))
check('middle first band',20*Q('.0005'),Q('.99')*Q('.39')**2)
check('middle second band',13*Q('.01'),Q('.99')*Q('.39')**2)

s=Q('.25')
q=10**6
check('lower implicit root derivative',3*s,1)
check('large small-pair mass',Q('.557'),(1-s+s*s/2)**2/((1+s)*(1-s/2)))
check('tail denominator',Q(1,3),Q('.4')/(1+Q('.4')*s**2))
check('tail coefficient',Q('.4')*3*upper(Q(20))/7,Q('.001'))
check('first pair',Q('.55'),Q('.999')*Q('.556'))
check('first checkpoint',Q('.079'),Q('.1')/cmax-d0**2)
check('exploration mean',Q('.899'),1-cmax*50/q-Q('.1'))
check('survival lower',Q('1.34'),2*Q('.899')/(1+Q('1.5')*Q('.899')*s))
check('queue margin',Q('.099'),1-cmax*(50+s*s)/q-Q('.9'))
check('martingale threshold',Q('.0078'),Q('.079')*Q('.099'))
check('variance exponent',Q('1.8')/y,Q('1.81'))
check('variance bound',1/lower(Q('1.81')*s)-1,3*s)
check('Doob loss',3/(Q('.0078')**2*q),Q('.05'))
check('full survival',Q('1.27'),Q('.95')*Q('1.34'))
check('second checkpoint',Q('1.15'),Q('1.8')/cmax**2-2*d0**2)
check('second pair',Q('1.45'),Q('1.15')*Q('1.27'))
check('large P22',Q('1.59'),2*Q('.55')*Q('1.45'))
check('large final comparison',Q('8.85')*s,Q('.99')*Q('1.59')**2)
