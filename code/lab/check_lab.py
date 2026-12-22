#!/usr/bin/env python3
"""Regeneration plus independent checks of stored equilibrium sets and values."""
import csv
import gzip
from fractions import Fraction as F
from itertools import product, permutations
from pathlib import Path
from tempfile import TemporaryDirectory
import exact_lab as lab
import finite_lipschitz as lip


def rows(name):
    with gzip.open(lab.HOME/'tables'/(name+'.csv.gz'), 'rt', encoding='ascii', newline='') as f:
        yield from csv.DictReader(f)


def pair_utility(a, b, m, n, x, y):
    """Return equilibrium payoffs in grid units, failing on any pure improvement."""
    X, Y = sum(x), sum(y)
    u = [sum(a[i*n+j]*y[j] for j in range(n)) for i in range(m)]
    v = [sum(b[i*n+j]*x[i] for i in range(m)) for j in range(n)]
    s, t = sum(x[i]*u[i] for i in range(m)), sum(y[j]*v[j] for j in range(n))
    assert max(u)*X == s and max(v)*Y == t
    return F(s, X*Y), F(t, X*Y)


def decode(poly):
    return [tuple(map(int, v.split('.'))) for v in poly.split(',')]


def samples(x, y):
    """Normalized probabilities of action 0 in units of 1/1680.
    The affine function has values x at 1 and y at 0. Include every face
    and one point of each open interval in its sign partition.
    """
    if x*y < 0:
        assert (1680*y) % (y-x) == 0
        z = 1680*y//(y-x)
        return 0, z//2, z, (1680+z)//2, 1680
    return 0, 840, 1680


def interval(P):
    assert all((1680*v[0]) % sum(v) == 0 for v in P)
    z = [1680*v[0]//sum(v) for v in P]
    return min(z), max(z)


def check22(a, b, rectangles):
    # A separate sign decomposition for all 49,225 cases, including ties.
    r0, r1 = a[0]-a[2], a[1]-a[3]
    c0, c1 = b[0]-b[1], b[2]-b[3]
    ps = samples(c0, c1)
    qs = samples(r0, r1)
    for l, h, u, v in rectangles:
        assert l in ps[::2] and h in ps[::2] and u in qs[::2] and v in qs[::2]
    for p, q in product(ps, qs):
        r, c = r0*q + r1*(1680-q), c0*p + c1*(1680-p)
        ne = ((p == 0 or r >= 0) and (p == 1680 or r <= 0) and
              (q == 0 or c >= 0) and (q == 1680 or c <= 0))
        represented = any(l <= p <= h and u <= q <= v for l, h, u, v in rectangles)
        assert ne == represented


def bimatrices(m, n):
    for row in rows(f'{m}x{n}'):
        a, b = (tuple(map(int, row[k])) for k in ('a','b'))
        d = int(row['den'])
        W, B = F(-1), F(0)
        uniform = F(sum(a), m*n), F(sum(b), m*n)
        rectangles = []
        for cell in row['cells'].split(';'):
            X, Y = map(decode, cell.split('=')[1].split('|'))
            if m == n == 2:
                rectangles.append((*interval(X), *interval(Y)))
            for x, y in product(X, Y):
                u, v = pair_utility(a, b, m, n, x, y)
                W = max(W, (u+v)/2)
                B = max(B, min(u-uniform[0], v-uniform[1]))
        assert W/d == F(row['W_star']) and B/d == F(row['B_uniform'])
        if rectangles:
            check22(a, b, rectangles)


def value(s):
    if 'sqrt' not in s:
        return F(s)
    pair, D = s.split('*sqrt(')
    k = next(i for i in range(1, len(pair)) if pair[i] in '+-')
    return lab.Quad(F(pair[:k]), F(pair[k:]), int(D[:-1]))


def anon():
    """Brute pure-outcome sums at all profiles on a quarter-probability grid."""
    for row in rows('anon3'):
        a, b = (tuple(map(int, row[k])) for k in ('a','b'))
        cells = set()
        for cell in row['cells'].split(';'):
            cols = []
            for t in cell.split(','):
                if t == '*':
                    cols.append(range(5))
                elif 'sqrt' in t or (4*F(t)).denominator != 1:
                    break
                else:
                    cols.append([int(4*F(t))])
            else:
                for point in product(*cols):
                    cells.update(permutations(point))
        W, B = value(row['W_star']), value(row['B_uniform'])
        uniform = F(row['W_uniform'])
        for x in product(range(5), repeat=3):
            U = []
            for i in range(3):
                p, q = x[i-2], x[i-1]
                probs = ((4-p)*(4-q), p*(4-q)+(4-p)*q, p*q)
                v0 = sum(t*u for t, u in zip(probs, a))
                v1 = sum(t*u for t, u in zip(probs, b))
                if (x[i] and v0 > v1) or (x[i]<4 and v1 > v0):
                    break
                U.append(max(v0, v1))
            assert (len(U) == 3) == (x in cells)
            if len(U) == 3:
                assert W >= F(sum(U), 96)
                assert B >= F(min(U), 32)-uniform
    # A zero-incentive family where maximin is strictly larger than the
    # best common payoff at vertices of the full cube.
    answer = lab.anonymous((0, 2, 0), (0, 2, 0), 2)
    assert answer[4] == F(2, 3) and answer[6] == 0
    assert lab.Quad(-7, 5, 2) > 0 and lab.Quad(-10, 7, 2) < 0


def main():
    assert __debug__, 'Assertions must be enabled.'
    with TemporaryDirectory() as tmp:
        out = Path(tmp)
        lab.run(out)
        ref = lab.HOME/'tables'
        for path in out.iterdir():
            if path.suffix == '.gz':
                with gzip.open(path) as a, gzip.open(ref/path.name) as b:
                    assert a.read() == b.read()
            else:
                assert path.read_bytes() == (ref/path.name).read_bytes()
    for m, n in ((2,2), (2,3), (3,3)):
        bimatrices(m, n)
    anon()
    lip.run()
    print('All exact laboratory checks passed.')


if __name__ == '__main__':
    main()
