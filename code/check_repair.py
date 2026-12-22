"""Exact checks for 'The exact price of correlation'. Python 3.10+.
No optimizer or floating-point tests. The proofs supply the continuum bounds.
Run: python3 check_repair.py
"""
from fractions import Fraction as F
from itertools import product

Z, H, U = F(0), F(1, 2), F(1)
beta = F(1, 3)


def tv(p, q):
    return sum(abs(x - y) for x, y in zip(p, q)) / 2


def prod2(t):
    return (t*t, t*(1-t), t*(1-t), (1-t)**2)


def product_regret(t):
    # Opponent externalities cancel from unilateral deviations.
    return beta * (max(t, 1-t) - t*t - (1-t)**2)


def ce_regret(q):
    # All maps from two recommendations to two played actions.
    cells = list(product([0, 1], repeat=2))
    return beta * max(sum(p * (int(phi[a[i]] == a[1-i]) - int(a[i] == a[1-i]))
                        for p, a in zip(q, cells))
                      for i in (0, 1) for phi in cells)


def public(x, y, t, d, eps):
    # d = sqrt(1-8 eps/beta) in this rational test grid.
    y0 = max((1-t)**2, (1-x-2*eps/beta)/3)
    assert y0 <= y <= 1-x
    if y0 == (1-t)**2:
        lower = [(U, t)]
    else:
        a, b = (3-d)/4, (3+d)/4
        assert a < t < b
        mass_b = (x-a*a)/(b*b-a*a)
        lower = [(1-mass_b, a), (mass_b, b)]
    mass = (1-x-y)/(1-x-y0) if x+y0 < 1 else Z
    weights = [(p*mass, a) for p, a in lower]
    weights += [((1-mass)*x, U), ((1-mass)*(1-x), Z)]
    assert sum(p for p, _ in weights) == 1
    assert all(p >= 0 and product_regret(a) <= eps for p, a in weights)
    return tuple(sum(p * prod2(a)[i] for p, a in weights) for i in range(4))


def externality_grid():
    count = 0
    for i in range(9):
        d = F(i, 8)
        eps = beta * (1-d*d)/8
        # D>0, D=0 and D<0. The last entries have r=1.
        cases = [((d*d-F(j, 8)**2)/12, (3-F(j, 8))/4) for j in range(1, i+1)]
        cases += [(d*d/12, U), (F(1, 6), U), (F(1, 4), U), (F(2, 5), U)]
        for k, root_r in cases:
            D = 1-12*k-8*eps/beta
            assert (root_r == 1 and D <= 0) or (D > 0 and (3-4*root_r)**2 == D)
            m, r = ((1+k)/2)**2, root_r**2
            L, h = 7/beta, beta
            path = []
            for j in range(17):
                t = (1+k)/2 + (root_r-(1+k)/2)*F(j, 16)
                x = t*t
                y = min(1-x, k+(1-t)**2)
                o = 1-x-y
                q = (x, o/2, o/2, y)
                assert 0 <= y <= x <= r and o >= 0
                assert tv(q, prod2(t)) == y-(1-t)**2 <= k
                assert ce_regret(q) <= eps
                assert public(x, y, t, d, eps) == q
                z = (x-m)/L
                assert 0 <= z <= h
                path.append((z, q))
                count += 1
            path.append((h, path[-1][1]))
            assert path[0][1] == path[0][1][::-1]
            for (z, q), (z1, q1) in zip(path, path[1:]):
                assert tv(q, q1) <= L*(z1-z)
            for z, (x, a, b, y) in path:
                assert x == min(m+L*z, r)
                loss = (beta-z)*(a+b)+2*z*(1-x)
                assert loss == beta+z-beta*(x+y)-z*(x-y)
                if D > 0:
                    assert loss <= 2*beta*(1-r)
                if k == F(1, 12) and eps == 0:
                    assert loss <= beta*F(119, 288)
    assert 2*(1-F(3, 4)**2) == F(7, 8)
    assert 1-2*(F(13, 24)**2) == F(119, 288)
    return count


def bench():
    for k in range(11, 21):
        t = F(k, 20)
        assert 2*t*(1-t)-(1-2*t*t) == 2*t-1
        assert 6*t*(1-t)**2-(1-2*t**3) == (2*t-1)**3
    # Perfect powers give rational roots for the full-welfare formula.
    for n in range(2, 6):
        for base in range(2, 5):
            d = base**n
            assert sum([F(1, base)]*base) == 1
            assert 1-base*F(1, base)**n == 1-F(base, d)


def half_root(n):
    # Rational lower approximation with proof by integer comparisons.
    den = 10**40
    a, b = 0, den
    while b-a > 1:
        c = (a+b)//2
        if 2*c**n < den**n:
            a = c
        else:
            b = c
    assert 2*a**n < den**n <= 2*b**n
    return F(a, den)


def common_path(n):
    t0 = half_root(n)
    m = t0**n
    xi = 1-2*m
    K = m-(1-t0)**n
    # 1-T >= 7/(16n) by concavity of the nth root.
    assert 0 < xi <= min(F(1, 32), F(7, 16*n)**n)
    t = t0+xi/(4*n)
    x = t**n
    y = min(1-x, K+(1-t)**n)
    o = 1-x-y
    odds = 1-(x-m)/(6*n)
    z = beta*(1-odds**(n-1))/(1+odds**(n-1))
    p = odds/(1+odds)
    assert (beta+z)*p**(n-1) == (beta-z)*(1-p)**(n-1)
    assert 0 < z < beta/2 and (x-m)/z >= 3/beta
    assert 0 < o <= xi
    weight = o/(1-p**n-(1-p)**n)
    a = x-weight*p**n
    b = y-weight*(1-p)**n
    assert min(a, b, weight) >= 0 and a+b+weight == 1
    q, prod = [], []
    for cell in product([0, 1], repeat=n):
        j = sum(cell)
        q.append(weight*p**j*(1-p)**(n-j)+(j == n)*a+(j == 0)*b)
        prod.append(t**j*(1-t)**(n-j))
    assert tv(q, prod) == K
    assert (beta-z)*o+2*z*(1-x) <= beta*xi


if __name__ == '__main__':
    bench()
    count = externality_grid()
    for n in range(2, 7):
        common_path(n)
    print(f'PASS. {count} exact two-player law checks, public implementations, '
          'all deviation maps, TV bounds, threshold constants and n=2,...,6 witnesses.')
