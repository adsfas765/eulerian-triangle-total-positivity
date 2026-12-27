"""Rational angle comparisons for exterior boundary shifts. Run with -I -B -S."""
from fractions import Fraction as Q
from math import factorial


def small(x):
    assert Q(-1, 2) <= x <= Q(1, 2)
    value = sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(12))
    error = abs(x)**25/25
    return value-error, value+error


pi0, pi1 = Q(314159, 100000), Q(314160, 100000)
a, b = small(Q(1, 5))
c, d = small(Q(1, 239))
assert pi0 <= 16*a-4*d <= 16*b-4*c <= pi1


def atan(x):
    if x < 0:
        a, b = atan(-x)
        return -b, -a
    if x <= Q(1, 2):
        return small(x)
    if x <= 1:
        a, b = small((x-1)/(x+1))
        return pi0/4+a, pi1/4+b
    a, b = atan(1/x)
    return pi0/2-b, pi1/2-a


def alpha(x):
    u, v = sorted([x/pi0, x/pi1])
    return pi0/2+atan(u)[0], pi1/2+atan(v)[1]


def exp_upper(x):
    assert abs(x) <= 3
    value = sum(x**k/factorial(k) for k in range(25))
    return value+2*abs(x)**25/factorial(25)


def main():
    assert __debug__
    margins = []
    for k in range(-30, 30):
        x, y = Q(k, 10), Q(k+1, 10)
        margins.append(Q(7, 5)*alpha(x)[0]-alpha(y+1+exp_upper(y))[1])
    assert min(margins) > Q(1, 100)
    assert 7*alpha(Q(3))[0] > 5*pi1
    x = Q(8, 5)
    a = Q(2, 5)*alpha(x)[1]
    assert a < 1
    cos_lower = 1-a**2/2+a**4/24-a**6/720
    assert cos_lower**5*(x**2+9*pi0**2) > x**2+pi0**2
    print("60 angle intervals and radial comparison verified")


if __name__ == "__main__":
    main()
