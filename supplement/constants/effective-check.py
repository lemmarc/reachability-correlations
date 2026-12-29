"""Exact arithmetic review of Section 12, 2026-12-23 UTC. CPython standard library."""
from math import comb, factorial
from fractions import Fraction as Q

def check(name, left, right):
    if not left < right:
        raise ArithmeticError(name)
    print(name, 'gap times 10^12 rounded down:', (right-left)*10**12//1)

def exp_minus(t):
    # t nonnegative, degree 40 reciprocal Taylor majorant.
    return 1 / sum(t**i / factorial(i) for i in range(41))

n = 90
C = 16
Y = Q('0.76')
ep = Q('2.72')
check('e upper',sum(Q(1, factorial(j)) for j in range(9))+Q(10,9*factorial(9)),ep)
check('log 2 below 0.70',2*exp_minus(Q('.7')),1)
check('cut exponent',Q('.7')+32*Q(1,n)-Q('1.44'),Q('-.38'))
check('cut residual',2*n*exp_minus(Q('.38')*n),Q('.001')*C)
check('lower exponent for t',Q('.88'),Q('.9')-Q(1,n))
check('lower exponent for d',Q('.87'),Q('.9')-Q(2,n))
ratio_t=ep*C*exp_minus(Q('.88')*C)
ratio_d=ep*C*exp_minus(Q('.87')*C)
check('t,d geometric ratios', max(ratio_t,ratio_d),1)
check('small t upper', exp_minus(C*Q(n-1,n))/(1-ratio_t),Q(1,10**6))
check('d correction',ep*((1-ratio_d)**(-2)-1),Q('.02'))
for j,R in [(2,Q('.0003')),(4,Q('.02'))]:
    a = comb(j,2)
    rate=Q('.88')-Q(j-1,1)/Q('7.6')
    check('decreasing ratio '+str(j),1,C*rate)
    check('R'+str(j),ep*C*exp_minus(rate*C),R)
    loss=Y**(-a-1)*a*((1-R)**(-j-2)-(1-R)**(-j))
    check('F'+str(j),loss+(a*Y**(-a-1) if j==4 else 0),Q('.01') if j==2 else 1000)
hi=Q(1,10**6)
check('W bound',1+Q('.011')+1000*hi**2+3*Q('1.02'),Q('4.2'))
check('W absorption',Q('4.2')/(1-hi)**2,Q('4.4'))
check('f loss',1/Y+Q('.01')+Q('2.04')/Y**2,6)
check('f bound positive',hi*(1+6*(1-Y)),2)
check('combined linear losses',Q('.03')+Q('.002')+24*hi,Q('.1'))
check('half-size exponent', Q('.43'), Q('.45')-Q(1,n))
large_tree=ep*C*exp_minus(Q('.43')*C)
check('half-size tree sum',large_tree,1)
check('middle size exponent',Q('.7')-3*Q('14.4')/16, -Q('1.999'))
small_cost=exp_minus(Q('14.4'))+2*(
    exp_minus(Q('14.16'))/(1-large_tree)+exp_minus(Q('1.999')*81))
check('small-pair suppression',small_cost,Q('.001'))
floor=Q('.99999')
check('retained factor',floor,(1-hi)**2)
check('chord slope at zero',6*Q('.1'),1-exp_minus(Q(1)))
check('low x',3/Q('.9')+Q('.1')+Q('1.02')/Q('.9')**2,6*floor)
check('large x surplus',Q('.1')+Q('.00102')/Y**2,Q('.102'))
for lo,upper,den in [('.1','.2','1'),('.2','.24','.8')]:
    for x in map(Q,(lo,upper)):
        check('chord '+lo+' at '+str(x), 3*x/(1-x)+Q('.102')*x,
              floor*(1-exp_minus(10*x/Q(den)**2)))
