"""Closed decimal interval arithmetic. Widen correctly rounded exp/ln/sqrt."""
import decimal as dec
from decimal import Decimal as D
from functools import lru_cache
class Precision:
    @property
    def prec(self):return self.bits
    def set_prec(self,bits):
        global down,up,rn
        self.bits=bits
        rn=dec.Context(prec=600 if bits>500 else 38,rounding=dec.ROUND_HALF_EVEN)
        for trap in (dec.Subnormal,dec.Underflow,dec.FloatOperation,dec.Overflow):
            rn.traps[trap]=True
        down=rn.copy()
        up=rn.copy()
        down.rounding=dec.ROUND_FLOOR
        up.rounding=dec.ROUND_CEILING
    prec = prec.setter(set_prec)
ctx=Precision()
ctx.prec=120
zero=D(0)
one=D(1)
def box(a,b):
    if a>b:raise ArithmeticError('reversed interval')
    x=object.__new__(R)
    x.a,x.b=a,b
    return x
@lru_cache(4096)
def point(x):
    if not isinstance(x,(int,str)):raise TypeError(x)
    return box(D(x),D(x))
def lift(x):return x if isinstance(x,R) else point(x)
class R:
    __slots__=('a','b')
    def __new__(cls,x,r=None):
        y=lift(x)
        if r is None:return y
        t=lift(r)
        if t.a<0:raise ValueError
        return box(down.subtract(y.a,t.b),up.add(y.b,t.b))
    def __add__(s,t):
        t=lift(t)
        return box(down.add(s.a,t.a),up.add(s.b,t.b))
    __radd__=__add__
    def __neg__(s):return box(s.b.copy_negate(),s.a.copy_negate())
    def __sub__(s,t):
        t=lift(t)
        return box(down.subtract(s.a,t.b),up.subtract(s.b,t.a))
    def __rsub__(s,t):return lift(t)-s
    def __mul__(s,t):
        t=lift(t)
        a,b,c,d=s.a,s.b,t.a,t.b
        if a>=0 and c>=0:return box(down.multiply(a,c),up.multiply(b,d))
        if a==b:
            if a<0:c,d=d,c
            return box(down.multiply(a,c),up.multiply(a,d))
        if c==d:return t*s
        return box(min(down.multiply(a,c),down.multiply(a,d),down.multiply(b,c),down.multiply(b,d)),
                   max(up.multiply(a,c),up.multiply(a,d),up.multiply(b,c),up.multiply(b,d)))
    __rmul__=__mul__
    def __truediv__(s,t):
        t=lift(t)
        if t.a<=0<=t.b:raise ZeroDivisionError
        return s*box(down.divide(one,t.b),up.divide(one,t.a))
    def __rtruediv__(s,t):return lift(t)/s
    def __pow__(s,n):
        if not isinstance(n,int):raise ValueError
        if n<0:return 1/(s**(-n))
        if n==0:return point(1)
        if n==1:return s
        u=s**(n//2)
        return u*u*s if n%2 else u*u
    def __abs__(s):return s if s.a>=0 else -s if s.b<=0 else box(zero,max(s.a.copy_abs(),s.b))
    def __lt__(s,t):return s.b<lift(t).a
    def __le__(s,t):return s.b<=lift(t).a
    def __gt__(s,t):return s.a>lift(t).b
    def __ge__(s,t):return s.a>=lift(t).b
    def union(s,t):
        t=lift(t)
        return box(min(s.a,t.a),max(s.b,t.b))
    def lower(s):return box(s.a,s.a)
    def upper(s):return box(s.b,s.b)
    def floor(s):return box(*(v.to_integral_value(rounding=dec.ROUND_FLOOR) for v in (s.a,s.b)))
    def ceil(s):return box(*(v.to_integral_value(rounding=dec.ROUND_CEILING) for v in (s.a,s.b)))
    def unique_fmpz(s):
        if s.a!=s.b or s.a!=int(s.a):raise ValueError
        return int(s.a)
    def is_zero(s):return s.a==s.b==0
    def trans(s,f):
        a=trans(ctx.bits,f,s.a)
        b=trans(ctx.bits,f,s.b)
        return box(rn.next_minus(a),rn.next_plus(b))
    def exp(s):return s.trans('exp')
    def expm1(s):return s.exp()-1
    def sqrt(s):
        if s.a<0:raise ValueError
        return s.trans('sqrt')
    def log(s):
        if s.a<=0:raise ValueError
        return s.trans('ln')
    def str(s,digits):return str((s.a,s.b))
@lru_cache(65536)
def trans(bits,f,x):return getattr(rn,f)(x)
