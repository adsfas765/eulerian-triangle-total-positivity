"""Optional finite checks for the Gamma-integral manuscript.

Run with python -I -B -S check_gamma.py. Only the standard library is used.
These calculations can detect some mistakes in the scalar comparisons.
They do not establish the reductions, the analytic inequalities on whole
intervals, or the infinite-dimensional argument. All inputs are explicit.
"""
from itertools import combinations
from functools import lru_cache
from math import comb

from fractions import Fraction as F
from math import isqrt
if not __debug__:
    raise SystemExit('Run with assertions enabled.')
# Integer endpoints in units of 10^(-36). Display rounds outwards.
B = 10 ** 36

def pair(lo, hi):
    assert lo <= hi, (lo, hi)
    x = object.__new__(I)
    x.lo = lo
    x.hi = hi
    return x

def cast(a):
    return a if isinstance(a, I) else I(a)

def mn(*a):
    return pair(min((cast(v).lo for v in a)), min((cast(v).hi for v in a)))

def mx(*a):
    return pair(max((cast(v).lo for v in a)), max((cast(v).hi for v in a)))

def nstr(n, d=14):
    s = str(abs(n)).zfill(d + 1)
    return ('-' if n < 0 else '') + s[:-d] + '.' + s[-d:]

class I:

    def __init__(self, x):
        assert not isinstance(x, float)
        t = F(x) * B
        self.lo = t.numerator // t.denominator
        self.hi = -(-t.numerator // t.denominator)

    def __repr__(self):
        return '[' + nstr(self.lo // 10 ** 22) + ',' + nstr(-(-self.hi // 10 ** 22)) + ']'

    def __neg__(a):
        return pair(-a.hi, -a.lo)

    def __add__(a, b):
        b = cast(b)
        return pair(a.lo + b.lo, a.hi + b.hi)
    __radd__ = __add__

    def __sub__(a, b):
        return a + -cast(b)

    def __rsub__(a, b):
        return cast(b) + -a

    def __mul__(a, b):
        b = cast(b)
        q = [u * v for u in (a.lo, a.hi) for v in (b.lo, b.hi)]
        return pair(min(q) // B, -(-max(q) // B))
    __rmul__ = __mul__

    def inv(a):
        assert a.lo * a.hi > 0, a
        return pair(B ** 2 // a.hi, -(-B ** 2 // a.lo))

    def __truediv__(a, b):
        return a * cast(b).inv()

    def __rtruediv__(a, b):
        return a.inv() * b

    def __pow__(a, k):
        assert isinstance(k, int)
        if k < 0:
            return a.inv() ** (-k)
        if k == 0:
            return I(1)
        if k % 2:
            return a * a ** (k - 1)
        s = a ** (k // 2)
        return s * s

    def __gt__(a, b):
        return a.lo > cast(b).hi

    def __lt__(a, b):
        return a.hi < cast(b).lo

# sq encloses the positive square root.
def sq(x):
    x = cast(x)
    return pair(isqrt(x.lo * B), isqrt(x.hi * B) + 1)
# One unit bounds each truncated series before rescaling.
eps = pair(-1, 1)

def exp(x):
    x = cast(x)
    m = 0
    while max(-x.lo, x.hi) * 8 > B:
        x = x / 2
        m += 1
    s = I(1)
    for k in range(30, 0, -1):
        s = 1 + x * s / k
    return (s + eps) ** 2 ** m

def lcore(x):
    u = (x - 1) / (x + 1)
    assert max(-u.lo, u.hi) * 10 < 4 * B
    s = I(0)
    for j in range(52, -1, -1):
        s = I(1) / (2 * j + 1) + s * u * u
    return 2 * u * s + eps
ln2 = lcore(I(2))

def ln(x):
    x = cast(x)
    assert x > 0
    k = 0
    while x.lo > B * 2:
        x = x / 2
        k += 1
    while x.lo < B:
        x = x * 2
        k -= 1
    return lcore(x) + k * ln2

def atan(x):
    x = cast(x)
    for i in range(4):
        x = x / (1 + sq(1 + x * x))
    assert max(-x.lo, x.hi) * 8 < B
    s = I(0)
    for j in range(23, -1, -1):
        s = I(1) / (2 * j + 1) - s * x * x
    return 16 * (x * s + eps)
pi = 16 * atan(I('1/5')) - 4 * atan(I('1/239'))

def trig(x, k):
    x = cast(x)
    assert max(-x.lo, x.hi) <= 2 * B
    v = I(1)
    for i in range(25, 0, -1):
        v = 1 - v * x * x / ((2 * i + k) * (2 * i + k - 1))
    return v * (x if k else 1) + eps

def cos(x):
    return trig(x, 0)

def sin(x):
    return trig(x, 1)

def tan(x):
    return sin(x) / cos(x)

def pwr(x, y):
    return exp(y * ln(x))
# Taylor tail checks for the ranges used above.
from math import factorial
assert 2 * B < 8 ** 31 * factorial(31)
assert 2 * F(2, 5) ** 107 * B < 107 * (1 - F(2, 5) ** 2)
assert B < 8 ** 49 * 49 and 2 ** 53 * B < factorial(52)
assert I('3.14159265358979') < pi < I('3.14159265358980') and I('2.71828') < exp(1) < I('2.71829')


def scalar_checks():
    """Evaluate selected bounds in Appendices A through D."""

    # A. Boundary angles
    def P(x):
        return 1 / (1 + exp(-x))

    def C(u):
        return -ln(u - 1) + ln(1 + u + u * u) / 2 - sq(3) * (atan((2 * u + 1) / sq(3)) - pi / 6)

    def L(x):
        return (x + sq(x * x + pi * pi) * pwr(cos(I('.37') * (pi / 2 + atan(x / pi))), -F(100, 37))) / 2

    def g(x):
        u = 1 + exp(x)
        return I('1.37') * u * (u + 2 * x) + (x * x + pi * pi) * (I('1.37') - u)
    for t in ['.4', '.41']:
        x = I(t)
        print('A', t, g(x))
    assert g(I('.4')) < I('-.01') and g(I('.41')) > I('.01')
    assert I('1.37') * (pi / 2 + atan(I('.4') / pi)) > I('2.325')
    assert pi / 2 + atan((I('1.41') + exp(I('.41'))) / pi) < I('2.320')
    for t, h in [('1', '2.4'), ('1.8', '2.5'), ('2', '3'), ('-1.8', '1.5'), ('-3.2', '1.3')]:
        x = I(t)
        assert pi / (pi / 2 - atan(x / pi)) > I(h)
        if x < 0:
            assert -ln(pi / 2) - ln(1 + exp(x)) + ln(x * x + pi * pi) / 2 > I('.65' if t == '-1.8' else 1)

    # B. Radial estimates
    bound = I('1.91') + ln(3) / 2 - pi / (2 * sq(3))
    print('B', bound)
    assert bound < I('1.553') and I('.91') + ln(I('.91')) > pi / sq(3) - 1

    def U(t):
        return I('1.553') + ln(1 + t)
    assert 12 - U(12) > I('7.84') and I('7.2') + U(I('7.2')) < I('10.868')
    v = I('.92')
    u = I('.674')
    assert (I('3.2') * v + I('2.78') * u) ** 2 < (v * v - u * u) * (I('3.2') ** 2 + I('9.4') ** 2 - I('2.78') ** 2)


    # C. The seam, using three endpoint bounds
    def tail4(a, b):
        return (a / (b + 4)) ** 4 + (a / (b + 8)) ** 4 + (b + 10) / 12 * (a / (b + 10)) ** 4

    def arc(tau):
        a = pi / 2
        S = 1 / cos(I('.37') * a * tau)
        ff = pwr(S, F(100, 37))
        v = I('3.147') - tau
        Q = sq(v * v + cos(a * tau) ** 2)
        assert mx(ff * Q / (v + 4), ff / (sin(a * tau) + 4)) < I('.57')
        return I('3/8') * S * (tail4(ff * Q, v) + tail4(ff, sin(a * tau)))
    c0, c1, c2 = [arc(I(x)) for x in (0, '1/2', 1)]
    print('arc', c0, c1, c2)
    assert mx(c0, c1) < I('.0238') and c2 < I('.0616')

    def area(u, v):
        return pi * (v / 4 + I('3/16') * (3 * u + v))
    JC = area(mx(c0, c1), c2)
    assert JC < I('.127') and area(I('.024'), I('.063')) < I('.130')
    print('J', JC)

    # D.1. The first pair of shifts near the origin
    for p, t in [('.5', '1.276'), ('.62', '1.935'), ('.75', '3.022')]:
        y = I(p)
        x = ln(y / (1 - y))
        print('D1', p, y * L(x))
        assert y * L(x) < I(t)
    a = F(4, 3)
    c = F('1.985')
    assert U(2) - F(2, 3) < c and U(8) - F(8, 9) < F('2.87') and (U(3) - F(3, 4) < F('2.19'))
    pts = list(map(F, ['0', '217/170', '1.425', '113/58', '3']))
    d1 = 0
    for i, (m, b, j, lim) in enumerate([('0', '4.71', 3, '.0354'), ('1.7', '2.54', 3, '.0118'), ('1.7', '2.54', 2, '.0361'), ('1.12', '3.67', 2, '.0646')]):
        m, b = (F(m), F(b))

        def anti(t):
            if m == 0:
                return t ** 3 / (3 * b ** (j + 3))
            z = m * t / (m * t + b)
            return sum(((-1) ** k * comb(j - 1, k) * z ** (k + 3) / (k + 3) for k in range(j))) / (m ** 3 * b ** j)
        v = 3 * comb(j + 2, 3) * a ** 3 * c ** j * (anti(pts[i + 1]) - anti(pts[i]))
        print('D1 area', i, v, I(v))
        assert v < F(lim)
        d1 += v
    assert d1 < F('.148')
    print('D1', I(d1))

    # D.2. The real supremum bounds the integer supremum
    al = I('10/9')
    de = I('2.87')
    X = list(map(I, [0, 1, '2.5', '4.5', '7.5']))
    T = []
    RR = []
    par = []
    for i, (a, b) in enumerate(zip(X, X[1:])):
        q = (a + b) / 2
        if i == 0:
            ll, rr = (L(a), L(b))
        else:
            u = I(['', '1.65', '1.30', '1.15'][i])
            ll, rr = [u * (x + I('.91') / P(x) + C(u)) for x in (a, b)]
        f = P(q) * (ll + rr) / 2
        d = (b - a) / 2 * (1 - P(q)) + (rr - ll) / (ll + rr)
        ta, tb = (f * exp(-d), f * exp(d))

        def B2(x):
            return P(x) * (25 * pi * pi + q * x) / sq(25 * pi * pi + q * q)
        ra, rb = [(B2(x) - de) / al for x in (a, b)]
        if i:
            T[-1] = mx(T[-1], ta)
            RR[-1] = mn(RR[-1], ra)
        else:
            T.append(ta)
            RR.append(ra)
        T.append(tb)
        RR.append(rb)
        e = 1 - de / B2(a)
        w = sq(b * b + 25 * pi * pi)
        k = 10 * pi * pi / (w * (w - de / P(b)))
        eta = I('.4') * exp(-b) / (1 + (b / (5 * pi)) ** 2)
        assert 5 * k * I('2.5') > 2 * (1 + k * I('1.5'))
        par.append((e, k, eta))
    print('D2 raw Tlast', T[-1])
    assert T[-1] < 12
    T[-1] = I(12)
    for i in range(5):
        print('D2', i, T[i], RR[i])
        assert 0 < T[i] < RR[i] and (not i or T[i - 1] < T[i])

    def J(i, j, first=False):
        e, c, eta = par[i]
        if first:
            eta = I('.4')
        v = 1 + I('1.5') * c
        q = 1 + 2 / (1 + c) ** 4 + (v ** (-2) / 2 - (1 - c) * v ** (-3) / 3) / c ** 2
        A = (1 - (1 + eta) ** (-4)) / (4 * eta)
        k = T[j] / RR[j]
        l = mx(3, -I('1.5') / ln(k))
        if first:
            assert -I('1.5') / ln(k) < 3
        return I('.4') / e * sq((1 - e / (1 + e / 4)) / (2 * pi)) * q * A * sq(I('4/3')) * exp(-X[j]) * l * sq(l) * pwr(k, l)
    d2 = J(0, 0, True) / 3
    print('D2 init', d2)
    assert d2 < I('.008')
    for i, h in enumerate(['.027', '.017', '.005', '.002']):
        v = (J(i, i) + J(i, i + 1)) * ln(T[i + 1] / T[i]) / 2
        print('D2 trapezoid', i, v)
        assert v < I(h)
        d2 += v
    print('D2', d2)
    assert d2 < I('.059')


    # D.3. Both bounds on all seven intervals
    def E(v):
        assert v > 0
        if v > 1:
            return I(1)
        assert v < 1
        return exp(v - 1) / v
    t = list(map(I, [3, '3.5', 4, 5, 6, 8, 10, 12]))
    d3 = d3c = d3w = I(0)
    for i, (a, b) in enumerate(zip(t, t[1:])):
        x = mx(I('.65') * a - I('.9'), I('.8') * a - 2)
        p = P(x)
        u = 1 + 1 / (a - I('1.5'))
        Q = mn(I('2/3'), (1 + a) / 10)
        cmp = u * (p * (x + C(u)) + I('.91'))
        b0 = p * sq(x * x + 9 * pi * pi)
        r0 = (b0 - I('2.19')) / I('1.25')
        R0 = r0 / b
        h = 2 * pi * (1 - p)
        H = pi * (3 * p - 1)
        assert cmp < a and H > I('3.8') and (1 - I('2.19') / b0 > I('.68'))
        l = I('1.5') if i < 2 else I(2)
        ii = l / 2 * (tan(pi / a) + tan(pi / (a + l))) if i < 2 else a * tan(pi / a) * ln(1 + l / a)

        def LL(v):
            return ii + ln(v / l) + I('.28') / l ** 2
        Ls = LL(3 * pi)
        Y = H + atan(H / (b + Ls))
        S = LL(Y) / Y
        z = Y / b
        assert Y > I('4.31') and S < I('.73') and (LL(Y) > 1)
        kap = sq((I('.5') + Ls / (a + r0)) ** 2 + (3 * pi / (a + r0)) ** 2)
        cc = mn(S / (1 + S * S), S / (4 * (1 - S * S)))

        def func(d):
            return ln((1 + d) ** 2 + z * z) / 2 - I('1.5') * Q * (d / (1 + R0) + cc * mn(S, d / z))
        gv = mn(func(I(0)), func(S * z), func(Ls / a)) - mx(0, z - 1) ** 2 / 16
        q = Q + ln(R0)
        assert gv > I('.12') and q > I('.14') and (2 * z / sq(1 + z * z) + kap * Q > 1)
        uc = I('1.06') * exp(-2 * gv) * E(2 * gv) / (pi * (Y - I('.5'))) * (2 / sq(1 + z * z) + (1 + 3 * kap * Q) / z)
        ur = I('.82') * exp(-3 * q) * E(2 * q) * sq(E(2 * q)) / (sq(2 * pi) * (b0 - I('2.19'))) * 3 * (1 + Q) * sq(3 * (1 + Q) + 1)
        print('D3', i, 'x0', x, 'A-tbound', a - cmp, 'Y S g q', Y, S, gv, q, 'hUC hUR', h * uc, h * ur)
        if not i:
            assert I('4.319') < Y < I('4.320') and I('.395') < gv < I('.396') and (I('.499') < q < I('.501'))
            assert h * uc < I('.252') and h * ur < I('.236')
        narrow = I(['.255', '.160', '.155', '.092', '.086', '.028', '.010'][i])
        wide = I(['.26', '.16', '.16', '.10', '.09', '.03', '.01'][i])
        v = h * mx(uc, ur)
        assert v < narrow and v < wide
        d3 += v * ln(b / a)
        d3c += narrow * ln(b / a)
        d3w += wide * ln(b / a)
    print('D3 recomputed, displayed, paper', d3, d3c, d3w)
    assert d3c < I('.145') and d3w < I('.15')

    # D.4. The far tail
    assert (I(1) / I('7.2') + I('1.52') / 9) / sq(2 * pi) < I('.125')
    assert 12 * tan(pi / 12) < I('3.25') and U(I('7.2')) < I('.52') * I('7.2')
    assert I('1.25') + U(15) / 12 < I('1.8') and I('3.25') / 12 * I('1.8') < I('.5')
    assert I('.625') + I('3.25') / (24 * (1 - (I('3.25') / 12) ** 2)) < I('.8')
    assert ln(1 + I('1.8') ** 2 / I('2.25')) > I('1.8') ** 2 / 4
    assert sq((I('.5') + I('.5') / I('1.6')) ** 2 + (I('1.8') / I('1.6')) ** 2) < I('1.5')
    assert sq((I(2) + I('3.25') / 12) ** 2 + 1) < I('.22') * 12
    assert I('1.06') * I('.22') * I('2.5') * 8 / (I('5.5') * pi * 36 * exp(1)) < I('1/300')
    assert 9 * pi * I('.999') > 20 + U(20)
    assert exp(I('1.553')) * 13 / 12 < I('5.2')
    n = 1
    for j in range(1, 5):
        n = 12 ** j + j * n
    assert n == 29688
    d4 = I('10.4') * pi * exp(-12) * (F(n, 1200) + I('.288') * 13)
    print('D4', d4)
    assert d4 < I('.006')
    print('budget recalculated', JC + I(d1) + d2 + d3 + d4)
    print('coefficient from printed numbers', I('.127') + I('.148') + I('.06') + I('.145') + I('.006'))
    print('relaxed', I('.13') + I('.15') + I('.06') + I('.15') + I('.006'))
    assert JC + I(d1) + d2 + d3 + d4 < I(".486")


def rational_checks():
    """Recheck selected margins with fractions and short log series."""
    from fractions import Fraction as Q
    def pair(z):
        v = 2 * z * (1 + z * z / 3 + z ** 4 / 5)
        return (v, v + 2 * z ** 7 / (7 * (1 - z * z)))
    V = [pair(Q(1, t)) for t in (13, 15, 9, 11, 7, 9, 11)]
    fl = [int(x * 10 ** 7) for x, y in V]
    ce = [1 + int(y * 10 ** 7) for x, y in V]
    print('log times 10^7 floor lower, ceil upper', fl, ce)
    for weights, den, T in [([255, 160, 155, 92, 86, 28, 10], 1000, 145), ([26, 16, 16, 10, 9, 3, 1], 100, 150)]:
        z = [sum((a * b for a, b in zip(weights, row))) for row in [fl, ce]]
        assert z[1] * 1000 < den * 10 ** 7 * T
        print('weighted bounds numerators', z, 'denom', den * 10 ** 7, 'slack numerator', den * 10 ** 4 * T - z[1])
    a = Q(4, 3)
    c = Q(397, 200)
    m = Q(17, 10)
    b = Q(127, 50)

    def prim(t):
        z = m * t / (m * t + b)
        return 30 * a ** 3 * c ** 3 / (m ** 3 * b ** 3) * (z ** 3 / 3 - z ** 4 / 2 + z ** 5 / 5)
    l = Q(217, 170)
    r = Q(57, 40)
    value = prim(r) - prim(l)
    print('D1 second', value, 'slack to .0118', Q(59, 5000) - value)
    assert Q(11779, 10 ** 6) < value < Q(11780, 10 ** 6)
    for w in ([127, 148, 60, 145, 6], [130, 150, 60, 150, 6]):
        print('budget thousandths', w, 'sum', sum(w), 'twice', 2 * sum(w), 'gap', 1000 - 2 * sum(w))
        assert sum(w) < 500
    for j in range(2):
        u, v = [(Q('0.0238'), Q('0.0616')), (Q('.024'), Q('.063'))][j]
        top = Q('3.14160') * (v / 4 + 3 * (3 * u + v) / 16)
        print('J paper', top, top * 10 ** 8)
        assert top < [Q('.127'), Q('.13')][j]
    print('OK')


def minors():
    """Two constructions of the leading 9 by 9 block, then exact minors."""
    n = 9
    rows = [[1] + [0] * (n - 1)]
    for m in range(1, n):
        r = rows[-1]
        rows.append([(j + 1) * r[j] + (m + 1 - j) * (r[j - 1] if j else 0)
                     for j in range(n)])
    for m in range(n):
        for j in range(n):
            value = sum((-1)**k * comb(m + 2, k) * (j + 1 - k)**(m + 1)
                        for k in range(j + 1))
            assert rows[m][j] == value

    @lru_cache(None)
    def det(ii, jj):
        if not ii:
            return 1
        return sum((-1)**k * rows[ii[0]][j] * det(ii[1:], jj[:k] + jj[k+1:])
                   for k, j in enumerate(jj) if rows[ii[0]][j])

    positive = zero = 0
    for h in range(1, n + 1):
        start = positive + zero
        for ii in combinations(range(n), h):
            for jj in combinations(range(n), h):
                value = det(ii, jj)
                if all(i >= j for i, j in zip(ii, jj)):
                    assert value > 0, (ii, jj, value)
                    positive += 1
                else:
                    assert value == 0, (ii, jj, value)
                    zero += 1
        assert positive + zero - start == comb(n, h)**2
    assert (positive, zero) == (16795, 31824)
    print("Leading 9 by 9 block:", positive, "positive,", zero, "zero")


if __name__ == "__main__":
    minors()
    scalar_checks()
    rational_checks()
    print("Selected finite checks passed. The general proof remains unverified.")
