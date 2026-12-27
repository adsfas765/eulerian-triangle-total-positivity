"""Outward-rounded integer interval proof for Appendix A. Python 3.10+."""
from fractions import Fraction as F
from functools import lru_cache

SCALE = 10**13


def anyint(x):
    return x if isinstance(x, Interval) else Interval(x)


def ceiling(a, b):
    return -((-a)//b)


class Interval:
    __slots__ = ('lo', 'hi')

    def __init__(self, a, b=None):
        if b is None:
            x = F(a)*SCALE
            self.lo, self.hi = x.numerator//x.denominator, ceiling(x.numerator, x.denominator)
        else:
            self.lo, self.hi = a, b
        assert self.lo <= self.hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        o = anyint(other)
        return Interval(self.lo+o.lo, self.hi+o.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-anyint(other))

    def __rsub__(self, other):
        return anyint(other) + (-self)

    def __mul__(self, other):
        o = anyint(other)
        p = (self.lo*o.lo, self.lo*o.hi, self.hi*o.lo, self.hi*o.hi)
        return Interval(min(p)//SCALE, ceiling(max(p), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        o = anyint(other)
        assert o.lo > 0
        return self * Interval(SCALE*SCALE//o.hi, ceiling(SCALE*SCALE, o.lo))

    def __rtruediv__(self, other):
        return anyint(other)/self

    def __lt__(self, other):
        return self.hi < anyint(other).lo

    def __gt__(self, other):
        return self.lo > anyint(other).hi


I = Interval


def atan_small(x):
    assert x.lo >= -SCALE//2 and x.hi <= SCALE//2
    a = x*x
    v = I(0)
    for i in range(22, 0, -1):
        v = I(F(1, 2*i-1)) - a*v
    return x*v + I(-1, 1)


PI = 16*atan_small(I(F(1, 5))) - 4*atan_small(I(F(1, 239)))
assert I('3.14159') < PI < I('3.14160')
P2 = PI*PI


def at(v):
    assert v.lo >= 0
    if v.hi <= SCALE//2:
        return atan_small(v)
    if v.hi <= 2*SCALE:
        return PI/4 + atan_small((v-1)/(v+1))
    return PI/2-atan_small(1/v)


@lru_cache(None)
def qp(u):
    assert F(-16) <= u <= F(32)
    x = I(abs(u))
    a = at(x/PI)
    q = PI/(PI/2 + (a if u < 0 else -a))
    z = -x/32
    w = I(1)
    for k in range(18, 0, -1):
        w = 1 + (z*w)/k
    w = w + I(-1, 1)
    for _ in range(5):
        w = w*w
    p = (1 if u >= 0 else w)/(1+w)
    return q, p


def box(a, b):
    x = I(I(a).lo, I(b).hi)
    qa, pa = qp(a)
    qb, pb = qp(b)
    q, p = I(qa.lo, qb.hi), I(pa.lo, pb.hi)
    D = x*x+P2
    T = D*p-x
    if not T > I('3.4'):
        return False
    dt = 2*x*p+D*p*(1-p)-1
    d1 = q*q/T
    d2 = d1*(2*q*T-D*dt)/(T*T)
    yy2 = 2*P2/(T*T)*(1+D*dt/(q*T))
    beta = 6-yy2
    return (d1 < I('1.2') and I('-.8') < d2 < I('.8') and
            beta > 0 and -I('.003')*beta < d2 < beta/8 and
            d2 < 6*q*q/P2 and d1*d1 + q*d2 > 0)


def prove(a, b, depth=0):
    if box(a, b):
        return 1, depth
    assert depth < 25, (a, b)
    c = (a+b)/2
    n, r = prove(a, c, depth+1)
    m, s = prove(c, b, depth+1)
    return n+m, max(r, s)


if __name__ == '__main__':
    assert __debug__
    print('Verified [-16,32], (leaves, max depth) =', prove(F(-16), F(32)))
