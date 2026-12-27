"""Rational inequalities in Appendix B. No quadrature or numerical conformal maps."""
from fractions import Fraction as F
from math import factorial


def loglo(x):
    assert 1 <= x <= 16
    z = (x-1)/(x+1)
    return 2*sum(z**i/i for i in range(1, 121, 2))


def loghi(x):
    z = (x-1)/(x+1)
    return loglo(x)+2*z**121/(121*(1-z*z))


def main():
    assert __debug__
    a, b = F('3.14'), F('3.14160')  # checked e.g. in ../A/angle.py
    assert loghi(1/F('.28')) < F('1.28')
    assert 1+F('.28')+loghi(F(2)) < F('1.98')
    p = sum(F('1.6')**j/factorial(j) for j in range(12))
    assert 3*a*p/(1+p) > F('7.8')
    assert F('7.8')-b > F('4.65') > F('.74')*2*b
    assert 4+F('1.98')+loghi(F(6)) < F('7.8')
    assert F('1.98')+loghi(F(13))-F(11, 13) < F('3.72')
    assert F('1.98')+loghi(F(8))-F(6, 8) < F('3.32')
    A, B = F(12, 13), F('3.72')
    C, D = F(9, 8)*F('.54'), F('3.32')
    assert A>C and 6*A>B
    assert B*B+F('7.8')**2-D*D-(A*B+C*D)**2/(A*A-C*C) > 2
    for z, lower, ratio, upper in [('1.2', '.637', 1/F('.54'), '.617'),
                                    ('2', '.533', F(6, 4), '.406')]:
        z = F(z)
        bound = (F('.74') * loglo(1+F('1.54')/F('.74')) *
                 loglo(1+2*z+2*z*z)/(2*z))
        assert bound > F(lower)
        assert loghi(ratio) < F(upper)
        assert F('.995')*F(lower) - F(upper) > F('.01')
        print('z <=', z, 'log gap >', F('.995')*F(lower) - F(upper))
    print('All rational bounds passed.')


if __name__ == '__main__':
    main()
