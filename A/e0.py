"""Explicit one-norm bound for exterior aliases. See Appendix C. Standard library."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from runpy import run_path

angle = run_path(str(Path(__file__).with_name("angle.py")))
pi0, pi1 = angle["pi0"], angle["pi1"]
alpha, exp_upper = angle["alpha"], angle["exp_upper"]


def down(x, unit=1000000):
    return Q(x*unit//1, unit)


def up(x, unit=1000000):
    return -down(-x, unit)


def exp_lo(x):
    assert 0 <= x <= 16
    x = Q(x)
    return down(sum(x**k / factorial(k) for k in range(65)))


def small_log(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    v = sum(2*z**(2*j+1)/(2*j+1) for j in range(18))
    return v, v + 2*z**37/(37*(1-z*z))


LOG2 = small_log(Q(2))


def log_bounds(x):
    x = Q(x)
    assert x >= 1
    n = 0
    while x > 2:
        x /= 2
        n += 1
    a, b = small_log(x)
    return down(n*LOG2[0]+a), up(n*LOG2[1]+b)


def log_lo(x):
    return log_bounds(x)[0]


def log_hi(x):
    return log_bounds(x)[1]


def omega(x):
    return Q("1.98")+log_hi(x+2)


def low_angle():
    # Improved angle bound. The previous calculation outside [-3,3] still works.
    c = Q("1.05")
    assert c*c*(9+pi1**2) < Q(".37")**2*((3-c)**2+pi0**2)**2
    assert Q("1.37")*alpha(Q(3))[0] > pi1
    for i in range(-300, 300):
        x, y = Q(i, 100), Q(i+1, 100)
        assert Q("1.37")*alpha(x)[0] > alpha(y+1+exp_upper(y))[1]

    def cos_lo(x):
        a = Q(".37")*alpha(Q(x))[1]
        assert 0 <= a <= 1
        return 1-a*a/2+a**4/24-a**6/720

    for m, a, v in [(Q("1.6"), Q("1.6"), Q(8, 7)),
                    (Q("1.2"), Q(0), Q(17, 10))]:
        z = (m*m+9*pi0**2)/(m*m+pi0**2)
        assert z**37*cos_lo(a)**200 > v**74
    assert 2**2*(Q(8, 7))**2 > Q(".7")**2*(9+(Q("1.6")/pi0)**2)
    p0 = 1/(1+exp_upper(Q("1.2")))
    p1 = 1/(1+exp_lo(Q("1.2")))
    assert p0 > Q(".23")
    assert ((Q("1.2")**2+pi1**2)*p1**2)**37 < Q("1.1")**74*cos_lo(Q("-1.2"))**200
    assert Q(".01") + Q(".38") + log_hi(Q("4.2")) < Q(".23")*3*pi0
    assert 1+omega(1) < 3*pi0/2 and 2+omega(2) < 2*pi0
    assert 6-omega(6) > Q("1.6")
    assert Q("1.6")+3*pi1 < 12
    assert 30**2 < 8*pi0*65
    assert Q("1.3")*Q(".55")**66 < Q(".0001")
    assert Q("2.8")*Q(10, 17)**66*(1+66*log_hi(1020)) < Q(".0001")
    assert Q("2.8")*Q(7, 8)**66*(1+66*log_hi(Q(48, 7))) < Q(".054")
    assert log_hi(840) < 8
    assert 9*66*4*Q(5, 7)**66*(1+Q(2, 63)) < Q(".0001")
    print("small X: 600 angle intervals and integral < .055")


def box(a, b):
    # t in [a,b]. Lower bounds for P(X), Im(u), r/t.
    A = max(Q("1.6")*Q(".832"), a-omega(a))
    m = exp_lo(A)
    P = max(Q(".832"), down(m/(1+m)))
    y = down(pi0*(3*P-1))
    lo, hi = 0, 30000
    while hi-lo > 1:
        i = (lo+hi)//2
        r = Q(i, 1000)
        if (r+omega(r))**2 < A*A+(3*pi0*P)**2:
            lo = i
        else:
            hi = i
    R = down(Q(lo, 1000)/b)
    assert R > Q(".55")
    k = min(Q(".8"), up((pi1/a)/(1-(pi1/a)**2/2)))
    w0, w1 = down(y/b), up(Q("1.25")+omega(Q("1.25")*a)/a)
    q = Q(".2")+max(0, up((1/R-R)/2))
    assert q < Q(".85")
    target = Q(".075") if b <= 12 else Q(".06")

    def cover(s0, s1, w0, w1, depth):
        assert depth < 40, (a, b, s0, s1, w0, w1)
        area = 2*s0*w0 + (1+s0*s0)*w0*w0
        z = area/(2+area)
        if z+z**3/3-q*s1*(w1/(1+R)+pi1/a) > target:
            return 1
        if 2*(s1-s0) > w1-w0:
            h = (s0+s1)/2
            return (cover(s0, h, w0, w1, depth+1) +
                    cover(h, s1, w0, w1, depth+1))
        h = (w0+w1)/2
        return (cover(s0, s1, w0, h, depth+1) +
                cover(s0, s1, h, w1, depth+1))

    return cover(Q(0), k, w0, w1, 0)

def medium():
    # Auxiliary bounds for the medium range and the infinite offset tail.
    v = exp_lo(Q("1.6"))
    assert v/(1+v) > Q(".832")
    assert 3*pi0*Q(".832") > Q("7.8")
    assert Q("7.8")-pi1 > Q("4.65")
    assert 4+omega(4) < Q("7.8")
    u = Q(".9")
    assert pi1/Q("3.5") < u
    assert 1-u*u/6+u**4/120 < Q("1.5")*(1-u*u/2)
    assert Q("1.5")*(1+log_hi(u*Q("4.65"))) < Q(".8")*Q("4.65")
    assert (1+Q(".8")+16/Q("4.65"))/pi0 < Q("1.68")
    assert 22+omega(22) < Q("5.2")*5+Q("2.6")
    assert pi0*Q(".832") > Q("2.6")
    assert 66*(1+Q(22, 15))*Q(16, 22)**66 < Q(".00001")
    assert Q(".00002")*(1+Q(5, 2))/66 < Q(".00001")
    assert 8*(1+Q(4, 15))*Q(7, 8)**66 < Q(".002")
    assert 66*(1+Q(20, 15))*Q(4, 5)**66 < Q(".001")
    assert (66*Q("1.85")*(1+Q(20, 15)) <
            Q(".001")*exp_lo(Q(".2")*66))
    assert Q("1.68") < Q(".013")*exp_lo(Q(".075")*66)
    assert Q("1.68") < Q(".033")*exp_lo(Q(".06")*66)
    assert 8*(Q(".013")*log_hi(Q(24, 7))+Q(".033")*log_hi(Q(4, 3))) < Q(".205")
    counts = [box(Q(i, 2), Q(i+1, 2)) for i in range(7, 32)]
    print("X >= 1.6, t <= 16:", sum(counts), "boxes and integral < .208")


def large():
    a = Q(16)
    assert a - omega(a) > 11
    assert exp_lo(11) > 999
    assert 2*pi0*Q(".999") > Q("6.2")
    assert Q("6.2")-pi1*Q(".001")-1/a > Q("6.1")
    assert 1/(1-1/Q("12.2")) < Q("1.2")
    assert Q(".54")-1/(a*a) > Q(".53")
    assert log_hi(1/Q(".53")) < Q(".636")
    assert (pi1/(1-(pi1/a)**2/2)*(1+Q("1.2")/(a*Q("6.1")))
            +Q("1.2")/Q("6.1") < Q("3.5"))
    assert Q("1.3")+omega(Q("1.3")*a)/a < Q("1.63")
    assert Q("1.63")*Q("3.5")/a < Q(".36")
    h = Q("6.1")/7
    assert h*log_lo(1+Q("1.53")/h) > Q(".88")
    assert Q(".746")/Q(".88") < log_lo(Q("1.36"))/Q(".36")
    assert (1+Q("3.5")/a+a/Q("6.1"))/pi0 < Q(".1")*a
    assert (Q("1.75")*66*(1+Q("1.3")*a/15) <
            Q(".1")*a*exp_lo(Q(".11")*66))
    assert 66*(1+Q("1.3")*a/15) < Q(".1")*a*Q("1.3")**66
    assert Q(".8")*64+omega(Q(".8")*64) < 64
    assert 1+4*Q(".7")*a/15 < Q(".7")*a
    assert Q(66, 4)*Q(1, 4)**4*Q(1, 2)**61 < Q(".001")
    assert Q(".7")*(Q(".7")+1/a)/2 < Q(".27")
    assert 1/(2*(Q(".7")-1/a)**2) < Q("1.3")
    assert 4*pi1*(Q(".1")*Q(".27")+Q(".001")*Q("1.3")) < Q(".36")
    assert exp_upper(Q("1.98"))*(1+2/a) < Q("8.2")
    assert Q(".36")*Q("8.2")*(a**4+4*a**3+12*a*a+24*a+24) < Q(".03")*exp_lo(a)
    print("t >= 16: integral < .03")


if __name__ == "__main__":
    assert __debug__
    low_angle()
    medium()
    large()
    assert Q(".055")+Q(".208")+Q(".03") < Q(".294")
    print("E0 < .294 L for p >= 66")
