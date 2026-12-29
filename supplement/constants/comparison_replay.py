"""Independent rational replay of tail constants in Section 4, 2026-12-23 UTC."""
from fractions import Fraction as Q
from math import floor, ceil


def require(tag, diff):
    # Every reported margin is a rounded-down strict lower estimate.
    units = floor(diff*10**9)
    if units <= 0:
        raise ArithmeticError(tag)
    print(tag, 'margin at least', units, '/ 10^9')


def exponential(v, upper):
    # Taylor at -v/16 via Horner. Even degree gives an upper bound.
    z = -Q(v)/16
    value = Q(1)
    for i in range(8 if upper else 7, 0, -1):
        value = 1 + value*z/i
    if value <= 0:
        raise ArithmeticError('positivity before sixteenth power')
    return Q((ceil if upper else floor)(value**16 * 10**15), 10**15)


def bound(C, d):
    # Root coloring recurrence from all vertices assigned to the root forest
    # or to its free complement, in the complete graph on d+j labels.
    # We use a direct Prufer sum instead of the closed form in the candidate.
    from math import comb
    def a(j):
        prod = Q(1)
        for i in range(1, j+1):
            prod /= i
        if not j:
            return prod
        return prod*sum(comb(j-1, k)*d**(k+1)*j**(j-1-k) for k in range(j))
    w = C*exponential(Q(59, 90)*C, True)
    ratio = Q(11, 4)*w
    require('tail ratio', Q(7, 8)-ratio)
    answer = a(24)*w**24/(1-ratio)
    for j in range(24):
        answer += a(j)*(C*exponential(Q(89-j-d, 90)*C, True))**j
    return answer


A, B = Q(19, 5), Q(21, 5)
z = 1-A/90
s = Q(21, 1000)
require('sparse exponent', 2-A/(2*z))
require('sparse isolation', exponential(A*Q(91, 90),False)-s)
require('sparse line', min(2*s-s*s/z, 2-1/z)-2*(1-z)/(Q(27, 10)*z*(4*z-3)))
require('pair lower', 2*(Q(88,90)*A-1)-5)
require('size two', Q(88,90)*A*exponential(B,False)-Q(1,20))
require('single upper', Q(1,20)-exponential(Q(89,90)*A,True)*bound(A,1))
for C, beta, M, L in [(A,Q(21,20),Q(11,100),Q(8,5)),(B,Q(1),Q(1,1000),Q(33,25))]:
    print('range starting at', C)
    require('cut union', M-(2*exponential(Q(17,90)*C,True))**90)
    require('three upper', L-M-bound(C,3))
    t = Q(39,40)*beta**3
    require('constant', t-2*L/3-M/20-M*M/4)
    require('slope', 5-2*t+2*L/3)
