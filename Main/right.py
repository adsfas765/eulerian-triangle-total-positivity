"""Exact threshold checks for Appendix E. All exponential arguments are nonnegative."""
from fractions import Fraction as Q
from functools import lru_cache


@lru_cache(None)
def exp_bounds(s):
    z = Q(s)
    assert 0 <= z <= 60
    t = ans = Q(1)
    for k in range(1, 129):
        t *= z/k
        ans += t
    return ans, ans+t*z/129/(1-z/130)


def el(x):
    return exp_bounds(x)[0]


def eu(x):
    return exp_bounds(x)[1]


def main():
    assert __debug__
    a, b = Q('3.14159'), Q('3.14160')  # Machin formula verified by cusp.py
    w = Q('1.2')/b
    Y = b/2 - (w-w**3/3)
    assert Y < Q('1.21')
    assert Q('.2')*Y**2/(1-Q('.08')*Y**2) < Q('.35')
    assert Q('.2')*b**2/(1-Q('.08')*Y**2) < Q('2.5')
    assert el('1.2') > 3 and 1/(6*a) < Q('.06')
    assert (Q('32.125')+Q('.06'))*2 < 65 < Q('.69')*100
    for x, h in [(4, '.69'), (8, '.36'), (10, '.27')]:
        assert 1+8*a*a/(x*x+a*a) > eu(2*Q(h))
    assert 100+9*b*b < Q('13.8')**2 and el('2.8') > Q('13.8')
    assert 400*a*a/(100+5*a*a) > 26
    assert 32**2+9*b*b < (12*a)**2
    u = 100*(6+Q(6, 65))/el('13.2')
    assert u < Q('.002')

    assert (Q('32.125')+Q('.06'))*(1+10/(Q('.968')*1024)**2) < Q('1.01')*32
    assert 1-1/el(32)-Q(1, 32) > Q('.96')
    assert (1+Q(10, 1024)) < Q('1.01')**2
    assert 2*a/Q('1.01') > eu('1.71')
    assert el('5.39') > Q('1.01')*32
    v = 128/el(32)
    assert v < Q('1e-8')
    assert 1+((2+Q(1, 32))*b)**2 < 49 and el('6.4') > 7*32
    assert 4*a*a*1024/(1024+5*a*a) > 37
    assert 4*a*a*1024/(1024+a*a) > 39
    assert 4*b*b*42/1024 < 2
    assert 40 > eu('3.6')
    assert Q('.16')*(Q('1.8')*49-Q('2.5')) > Q('1.9')*7
    z = Q('1.4')*(1/(el(33)*(el('.1')-1))+1/el('5.52')+
                  5/el('8.9')+1/(el('13.3')*(1-1/el('1.9'))))
    assert z < Q('.008')
    tail = 10*(264**2+10*264+50)/el('52.8')
    assert tail < Q('1e-8') and u+v+z+tail < Q('.01')
    print('E1: elementary thresholds passed; sum of bounds < 1/100')


if __name__ == '__main__':
    main()
