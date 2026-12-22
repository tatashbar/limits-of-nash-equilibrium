#!/usr/bin/env python3
"""Exact feasibility and infeasibility on a finite Lipschitz calibration grid."""
from fractions import Fraction as F
from itertools import combinations, product


def band(t, eps):
    # For either player and t>0 the regret is 2t(1-p). At t<0 it is -2tp.
    if t > 0:
        return max(F(0), 1-eps/(2*t)), F(1)
    if t < 0:
        return F(0), min(F(1), eps/(-2*t))
    return F(0), F(1)


def check(T, L, eps):
    """Either a separating ordered pair or a feasible selection on all of T."""
    I = {t: band(t, eps) for t in T}
    for s, t in product(T, repeat=2):
        if I[s][0] > I[t][1]+L*abs(s-t):
            return False, (s, t)
    p = {t:max(I[s][0]-L*abs(s-t) for s in T) for t in T}
    assert all(I[t][0] <= p[t] <= I[t][1] for t in T)
    assert all(abs(p[s]-p[t]) <= L*abs(s-t) for s, t in combinations(T, 2))
    return True, p


def run():
    T = tuple(F(i, 32) for i in range(-16, 17))
    for L in map(F, ('0','1/4','1/2','1','2','4','8','16')):
        eps = max(t-2*L*t*t for t in T if t >= 0)
        feasible, p = check(T, L, eps)
        assert feasible
        candidate = {t: max(F(0), min(F(1), F(1,2)+L*t)) for t in T}
        assert all(abs(candidate[s]-candidate[t]) <= L*abs(s-t)
                   for s, t in combinations(T, 2))
        assert max(max(2*t*(1-candidate[t]), -2*t*candidate[t]) for t in T) == eps
        h = max(T, key=lambda t: t-2*L*t*t)
        if eps:
            assert eps == h-2*L*h*h and h > 0
            feasible, pair = check(T, L, eps-F(1, 100000))
            assert not feasible
        print(f'L={L}  grid optimum={eps}  witness radius={h}')


if __name__ == '__main__':
    run()
