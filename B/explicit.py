"""Explicit Lambert-peak comparisons. Python 3.12, -I -B -S."""
from fractions import Fraction as Q
from math import factorial


def exp_lower(x):
    assert x > 0
    return sum(x**i / factorial(i) for i in range(41))


def main():
    assert __debug__
    p, l, s = 66, 220, 264
    # atan(pi/x) between u-u^3/3 and u-u^3/3+u^5/5.
    assert Q("3.14")**2 / 3 - Q(10**2, 5*200**2) >= 3
    assert 10 / (Q(3)*(1-Q(10, 3*200**2))) < Q("3.5")
    assert Q("3.5") + Q(1, 200) < 4
    assert Q("3.14")**2 > 9 and Q("3.14160")**2 < 10
    # (6), (7) and lambda versus x_0. Each bound improves at larger l, p.
    assert 6 * Q(3, 10) / l < Q(".009")
    assert 6 / (1-Q(6,l*l)) < Q("6.01")
    assert exp_lower(Q(".028")*l - Q(5,l*l)) > Q("1.028")*l
    assert Q(".028") > 1/Q(l)
    assert Q("1.028") + Q(4,l*l) < Q("1.03")
    assert 1 - (Q(1,p)+Q(1,6))/l >= Q(".999")
    assert Q(".999") * (1-Q("6.01")/(l*l)) >= Q(".998")
    assert Q(".3") * (1+Q(6,l*l)) <= Q(".301")
    assert Q(".998")/Q(".301") > Q("3.3")
    assert Q("6.01")*Q("1.03")/l+Q(1,p)+Q(1,6)+Q(4,l) < Q(".23")
    # (8). u=(b/a)e^lambda >= x_0 e^lambda/2.
    assert Q(5,l)+Q(".23")/(1-Q(".23")/l)+4/exp_lower(Q(l)) < Q(".26")
    assert Q(".23")+Q(".26")/l < Q(".25")
    assert Q(".26")*(1+1/Q(l)) < 1
    assert 9*Q(".009") < 1-Q(".009")  # e^2 < 9
    # (11), (13). sqrt(3 b_*) <= (3/14)b_* for b_* >= 66.
    assert 3*p >= 14**2
    assert (3+Q(6,14)+Q(1,p))/(2*Q(".999")*l) < Q(".01")
    assert exp_lower(Q("4.2")) > Q(".301")*l
    assert l-Q("4.2") > 200
    assert Q("1.5")*(2+Q("4.2")) < Q(".05")*Q(".999")*l
    assert Q(".95")*Q("1.65")*Q(66,67) > Q("1.5")
    assert 2 < Q(".99")*(exp_lower(Q("1.25"))-1)
    # Tail at lambda >=264.
    assert exp_lower(Q(s,40)) > Q(".6")*s
    assert Q(11,40)-Q(1,40) == Q(1,4)
    assert Q("1.2")-Q(".75") == Q(".45")
    assert Q("1.03")/4+Q("1.2")/s < Q(".263")
    assert Q(".915")*s > l
    assert Q(".06")*(Q(".2925")*Q(".945")-Q(".263"))-Q(".375")/1600 > Q(".00055")
    assert (Q(".00055")*s-Q(".03"))*s > Q(1,4)+Q(1,40)
    print("Explicit Lambert and D-tail constants passed for p >= 66.")


if __name__ == "__main__":
    main()
