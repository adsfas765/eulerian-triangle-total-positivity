"""Standalone direct kernel certificate at every d=1,...,64.

Generate from m=0 and retain rows from m=d. A rational bound contracts
the lower band. Integer arithmetic verifies the scalar tail conditions.

Run python -I -B -S direct.py for all layers or pass layer numbers.
"""
from fractions import Fraction as Q
import sys


def generate(p, M, N, D, r, bits):
    """Enclose |B_{m,m+d}| on the grid 1/u. Rows use index k=D+d."""
    a, u = p+1, 1 << bits

    def bounds(z):
        return int(z*u), -(-z*u//1)

    width = D+p+1
    rd = [bounds((a-d)*r**d/a) for d in range(-D, p+1)]
    ri = bounds(1/r)
    z, q = u, u
    lo, hi = [0]*width, [0]*width
    lo[-1], hi[-1] = bounds(r**(p*(p+1)//2)/a)
    rows, err = [], 0
    # If k = D-d, entries at this lower offset are < 1/u once
    # m >= cut[k]. A dropped offset never enters a retained recurrence.
    cut = []
    for d in range(D, 0, -1):
        c = Q(d*d, 2*a*(a+d)) - Q(d, 6*a**3)
        assert c > 0
        q0 = (Q(7*bits,10)+Q(d*(d+1),2*a))/c
        cut.append(int(q0)+1)
    first = 0
    for m in range(1, N):
        # z/u <= r^(-m) <= q/u.
        z = (z*ri[0]) >> bits
        q = -((-q*ri[1]) >> bits)
        while first < D and m >= cut[first]:
            lo[first], hi[first] = 0, 1
            first += 1
        for k in range(max(first, D+p-m), width):
            low, high = rd[k]
            x, y = lo[k]*low, hi[k]*high
            if k+1 < width:
                x += (z*lo[k+1]*(a+D-k))//a
                y -= (-q*hi[k+1]*(a+D-k))//a
            lo[k] = x >> bits
            hi[k] = -((-y) >> bits)
        if m >= M:
            rows.append([x if (k-D)%2==0 else -x for k,x in enumerate(lo)])
            err = max(err, sum(y-x for x,y in zip(lo,hi)))
    return rows, err


def factor(rows, p, D, bits):
    """Right-to-left approximate UL elimination, solving Uf=1-T."""
    u, n = 1 << bits, len(rows)
    f = [0]*n
    L = [None]*n
    maxpivot = 0
    for i in range(n-1, -1, -1):
        row = rows[i]
        t = row[D]
        assert t>0, ('diagonal',i,t)
        maxpivot = max(maxpivot,t)
        rhs = (u-sum(row[D+n-i:]))*u
        rhs -= sum(row[D+j]*f[i+j] for j in range(1,min(n-i,p+1)))
        f[i] = rhs//t
        assert f[i]>0, ('f', i, f[i])
        skip = next((k for k,x in enumerate(row[:D]) if x), D)
        L[i] = ll = [(x << bits)//t for x in row[skip:D]]
        for j in range(1, min(i,p)+1):
            rw = rows[i-j]
            alpha = rw[D+j]
            if not alpha:
                continue
            # Original column index is (i+M)+k-D in row i+M
            # and (i+M-j)+(k+j)-D in row i+M-j.
            for k,x in enumerate(ll,skip):
                rw[k+j] -= (alpha*x) >> bits
    return L, f, maxpivot


def solve_bound(L, f, D, bits, b):
    """A bound for every restricted L^{-1} f. Products in R have denominator u^2."""
    u = 1 << bits
    V = []
    for i in range(len(f)):
        R = [0]*(D+b)
        w = 0
        # Any unit lower H is admissible. Shorten the row when L is already small.
        z = sum(map(abs,L[i]))
        bh = 1 if z*5 < 4*u else (min(5,b) if z < 2*u else b)
        for h in range(min(i+1,bh)):
            x = u if h==0 else -(R[h] >> bits)
            R[h] += x*u
            w += abs(x)*abs(f[i-h])
            for j,t in enumerate(reversed(L[i-h]),h+1):
                R[j] += x*t
        carry = sum(abs(x)*V[i-j] for j,x in enumerate(R[1:min(i+1,D+b)],1))
        V.append(1+((w*u+carry) >> (2*bits)))
    return V


def verify(p):
    assert __debug__ and 1<=p<=64
    a, M = p+1, p
    N = max(3*a*a,82*a)
    D = 8*a
    b, bits = p//2+12, 23*p+64
    u = 1 << bits
    r = Q(2*a*a+2*a+1, 2*a*a)
    assert 1+Q(1,a)<r<Q(2*a+1,2*a-1)
    assert a>=2 and D>=3*a and N-D>=M and (N+1)*a>(a+D)**2

    rows, err = generate(p, M, N, D, r, bits)
    L, f, t = factor(rows, p, D, bits)
    del rows
    V = solve_bound(L, f, D, bits, b)
    vmax = max(V+[u])
    # E/u^2 bounds the entire finite residual, including the columns n>=N.
    E = (err+(D+p+1)*(p+1)+D*(1+(t >> bits)))*vmax+t
    assert 8*E < u*u, (p,'residual',E.bit_length()-2*bits)
    # R and S are the upper and lower diagonal bounds at m=N.
    def R(d):
        return (1-Q(d,a))**(N+1)*r**(d*(N+1)+d*(d-1)//2)

    def S(d):
        return (1+Q(d,a))**(N+1)/r**(d*(N+1)-d*(d+1)//2)

    r1, s1 = R(1), S(1)
    assert 12*R(2) < r1 and 12*S(2) < s1
    diag = 1-a*(1-Q(1,a))**(N+1)
    last = Q(max(V[-D:]+[u]), u)
    assert diag-Q(1,16) > Q(12,11)*(r1+last*s1), (p, "far", int(last*1000))

    def lower_side(d):
        return (1+Q(d,a))**(M+d+1)/r**(d*(M+1)+d*(d-1)//2)

    ell = lower_side(D+1)
    assert 2*lower_side(D+2)<ell
    assert ell*32*vmax<u, (p,'tail',vmax.bit_length()-bits)
    e_tail = vmax.bit_length()-bits+ell.numerator.bit_length()-ell.denominator.bit_length()
    print('p',p,'bits',bits,'b',b,'D',D,'maxf',max(f).bit_length()-bits,
          'Vmax',vmax.bit_length()-bits,'residual',E.bit_length()-2*bits,'tail',e_tail,
          flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    ps = list(map(int,sys.argv[1:])) or range(1,65)
    for p in ps:
        verify(p)
