#!/usr/bin/env python3
"""Exact small games. No optimizer or external data. See README.md for the proof."""
import argparse
import csv
import gzip
import io
import json
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache, total_ordering
from itertools import combinations, permutations, product
from math import gcd, isqrt
from pathlib import Path

HOME = Path(__file__).resolve().parent
FREE = '*'


def matrix(v, n):
    return tuple(v[k:k+n] for k in range(0, len(v), n))


def tr(v, n):
    return tuple(t for col in zip(*matrix(v, n)) for t in col)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def masks(n):
    for k in range(1, n+1):
        yield from combinations(range(n), k)


def null_vector(rows):
    """Integer vector normal to k-1 rows in dimension k, k <= 3."""
    if not rows:
        return (1,)
    if len(rows) == 1:
        a, b = rows[0]
        return (b, -a)
    (a, b, c), (d, e, f) = rows
    return (b*f-c*e, c*d-a*f, a*e-b*d)


def response(A, I, J):
    """Vertices of y supported in J making every i in I a best reply to y.
    Entries of each vertex are primitive nonnegative weights; divide by sum.
    The second return value is the maximum best-response payoff in grid units.
    """
    n = len(A[0])
    ref = A[I[0]]
    equal, weak = [], []
    for i, row in enumerate(A):
        if i != I[0]:
            diff = tuple(ref[j]-row[j] for j in J)
            (equal if i in I else weak).append(diff)
    faces = [tuple(int(j == k) for j in J) for k in J]
    vertices = set()
    for active in combinations(equal + weak + faces, len(J)-1):
        h = null_vector(active)
        s = sum(h)
        if not s:
            continue
        g = gcd(*h) * (1 if s > 0 else -1)
        z = tuple(w//g for w in h)
        if min(z) < 0 or any(dot(a, z) for a in equal) or any(dot(a, z)<0 for a in weak):
            continue
        v = [0]*n
        for j, t in zip(J, z):
            v[j] = t
        vertices.add(tuple(v))
    if vertices:
        return tuple(sorted(vertices)), max(F(dot(ref, z), sum(z)) for z in vertices)
    return None


@lru_cache(maxsize=None)
def factors(v, n):
    A = matrix(v, n)
    result = {}
    for I in masks(len(A)):
        for J in masks(n):
            cell = response(A, I, J)
            if cell:
                result[I, J] = cell
    return result


@lru_cache(maxsize=None)
def stats(v, n):
    A = matrix(v, n)
    count = len(v)
    uniform = F(sum(v), count)
    regret = F(max(map(sum, A)), n) - uniform
    global_regret = max(max(col)-min(col) for col in zip(*A))
    return uniform, regret, global_regret


def key(v):
    return ''.join(map(str, v))


@lru_cache(maxsize=None)
def poly(vertices):
    return ','.join('.'.join(map(str, p)) for p in vertices)


def bimatrix(a, b, m, n, d):
    """b is in physical row-major order, like a."""
    bt = tr(b, n)
    row, col = factors(a, n), factors(bt, m)
    u, ru, ra = stats(a, n)
    v, rv, rb = stats(bt, m)
    W, B = F(-1), F(0)
    cells = []
    finite = set()
    continuum = False
    for (I, J), (Y, u1) in row.items():
        if (J, I) not in col:
            continue
        X, u2 = col[J, I]
        cells.append(key(I)+'/'+key(J)+'='+poly(X)+'|'+poly(Y))
        if len(X) > 1 or len(Y) > 1:
            continuum = True
        else:
            finite.add((X[0], Y[0]))
        W = max(W, (u1+u2)/2)
        B = max(B, min(u1-u, u2-v))
    assert W >= 0 and cells
    return ('inf' if continuum else str(len(finite)), F(max(ra, rb), d),
            max(ru, rv)/d, (u+v)/(2*d), W/d, max(F(0), W-(u+v)/2)/d,
            B/d, ';'.join(cells))


def transforms(m, n):
    """The full compatible relabeling group as permutations of the 2mn slots."""
    k = m*n
    for r in permutations(range(m)):
        for c in permutations(range(n)):
            h = tuple(n*i+j for i in r for j in c)
            yield h + tuple(k+s for s in h)
            if m == n:
                t = tr(h, n)
                yield tuple(k+s for s in t) + t


def ncycles(p):
    visited = set()
    c = 0
    for i in range(len(p)):
        if i not in visited:
            c += 1
            while i not in visited:
                visited.add(i)
                i = p[i]
    return c


def representatives(m, n, d):
    """Yield the lexicographically first member and orbit size, verify by Burnside."""
    k = m*n
    group = tuple(transforms(m, n))
    assert len(set(group)) == len(group)
    expected = sum((d+1)**ncycles(p) for p in group)
    seen = set()
    count = 0
    for g in product(range(d+1), repeat=2*k):
        if g in seen:
            continue
        orbit = {tuple(g[j] for j in p) for p in group}
        assert min(orbit) == g and not (seen & orbit)
        seen.update(orbit)
        count += 1
        yield g[:k], g[k:], len(orbit)
    assert len(seen) == (d+1)**(2*k)
    assert count*len(group) == expected


@total_ordering
class Quad:
    """Q(sqrt(D)) for one discriminant D per game, no numerical comparisons."""
    def __init__(self, a, b=0, D=0):
        self.a, self.b, self.D = F(a), F(b), D
        r = isqrt(D)
        if r*r == D:
            self.a += self.b*r
            self.b = F(0)

    def pair(self, other):
        y = other if isinstance(other, Quad) else Quad(other)
        if self.b and y.b:
            assert self.D == y.D
        return y.a, y.b, self.D if self.b else y.D

    def __add__(self, y):
        c, d, D = self.pair(y)
        return Quad(self.a+c, self.b+d, D)
    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b, self.D)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        c, d, D = self.pair(y)
        return Quad(self.a*c+self.b*d*D, self.a*d+self.b*c, D)
    __rmul__ = __mul__

    def __truediv__(self, y):
        return self * (F(1)/y)

    def __eq__(self, y):
        z = self-y
        return z.a == z.b == 0

    def __lt__(self, y):
        z = self-y
        if not z.b:
            return z.a < 0
        if z.b > 0:
            return z.a < 0 and z.a*z.a > z.b*z.b*z.D
        return z.a <= 0 or z.a*z.a < z.b*z.b*z.D

    def __str__(self):
        if not self.b:
            return str(self.a)
        return f'{self.a}{"+" if self.b>0 else ""}{self.b}*sqrt({self.D})'


def roots(d):
    a, h, k = d
    b, c = h-a, a-2*h+k
    if not c:
        if b:
            yield F(-a, 2*b)
        return
    D = b*b-a*c
    if D >= 0:
        for sign in (1, -1):
            yield Quad(F(-b, c), F(sign, c), D)


def triples(d):
    """All Nash boxes up to player permutations. FREE is the entire unit interval."""
    if not any(d):
        yield (FREE,)*3
        return
    # Pure profiles
    for k in range(4):
        if (k == 0 or d[k-1] >= 0) and (k == 3 or d[k] <= 0):
            yield (1,)*k + (0,)*(3-k)
    # One interior mixer (closure)
    for k in range(3):
        if d[k] == 0 and (k == 0 or d[k-1] >= 0) and (k == 2 or d[k+1] <= 0):
            yield (1,)*k + (0,)*(2-k) + (FREE,)
    # Two interior mixers (closure), pure opponent s
    for s in (0, 1):
        if d[s] == d[s+1] == 0:
            if (s == 0 and d[2] <= 0) or (s == 1 and d[0] >= 0):
                yield (s, FREE, FREE)
        elif d[s]*d[s+1] < 0:
            t = F(d[s], d[s]-d[s+1])
            h = eval2(d, t, t)
            if (2*s-1)*h >= 0:
                yield (s, t, t)
    # Three interior mixers
    for t in roots(d):
        if 0 < t < 1:
            yield (t,)*3
    a, h, k = d
    c = a-2*h+k
    if c and a*k == h*h:
        t = F(a-h, c)
        if 0 < t < 1:
            yield (t, t, FREE)


def eval2(u, p, q):
    return u[0]*(1-p)*(1-q)+u[1]*(p*(1-q)+q*(1-p))+u[2]*p*q


def utilities(a, b, x):
    U, R = [], []
    for i, p in enumerate(x):
        y, z = x[i-2], x[i-1]
        v, w = eval2(a, y, z), eval2(b, y, z)
        u = (1-p)*v+p*w
        U.append(u)
        R.append(max(v, w)-u)
    return max(R), U


def scores(a, b, x):
    r, U = utilities(a, b, x)
    return r, sum(U)*F(1, 3), min(U)


def roots2(A, B, C):
    """Real zeros of a nonzero polynomial A*z^2 + B*z + C."""
    if not A:
        if B:
            yield F(-C, B)
        return
    D = B*B - 4*A*C
    if D >= 0:
        for sign in (1, -1):
            yield Quad(F(-B, 2*A), F(sign, 2*A), D)


def extra_maximin(a, b, cell):
    """Additional candidates for maximizing minimum utility on a Nash box.
    The free coordinates come last. The box vertices are handled separately.
    """
    k = sum(str(t) == FREE for t in cell)
    if k == 1:  # Intersections of three affine payoffs.
        _, u = utilities(a, b, cell[:2]+(0,))
        _, v = utilities(a, b, cell[:2]+(1,))
        for i, j in combinations(range(3), 2):
            C, S = u[i]-u[j], v[i]-v[j]-(u[i]-u[j])
            if S:
                t = F(-C, S)
                if 0 < t < 1:
                    yield cell[:2]+(t,)
    if k == 2:  # s fixed. Mixer payoffs are g(y), g(x) for an affine g.
        s = cell[0]
        h = b if s else a
        g0, g1 = a[s], a[s+1]
        if g0 == g1:
            return
        reverse = g1 < g0
        if reverse:
            h, g0, g1 = h[::-1], g1, g0
        def undo(t):
            return 1-t if reverse else t
        # In transformed coordinates 0 <= x <= y <= 1 and g increasing.
        # It suffices to consider y=x and y=1.
        for diag in (True, False):
            A, B, C = ((h[0]-2*h[1]+h[2], 2*(h[1]-h[0]), h[0]) if diag else
                       (0, h[2]-h[1], h[1]))
            candidates = list(roots2(A, B-(g1-g0), C-g0))
            if A:
                candidates.append(F(-B, 2*A))
            for t in candidates:
                if 0 < t < 1:
                    yield s, undo(t), undo(t if diag else 1)
    if k == 3:  # d=0. Three pairwise terms admit a diagonal maximin.
        assert a == b
        C = a[0]-2*a[1]+a[2]
        if C < 0:
            t = F(a[0]-a[1], C)
            if 0 < t < 1:
                yield (t,)*3


def anonymous(a, b, scale):
    d = tuple(v-u for u, v in zip(a, b))
    r, w, _ = scores(a, b, (F(1, 2),)*3)
    cells = []
    points = set()
    continuum = False
    W = F(-1)
    min_best = F(-1)
    for cell in triples(d):
        z = tuple(str(t) for t in cell)
        desc = ','.join(z)
        if desc in cells:
            continue
        cells.append(desc)
        if FREE in z:
            continuum = True
        else:
            points.update(permutations(z))
        for point in product(*[(0, 1) if str(t) == FREE else (t,) for t in cell]):
            regret, wstar, common = scores(a, b, point)
            assert regret == 0
            W = max(W, wstar)
            min_best = max(min_best, common)
        for point in extra_maximin(a, b, cell):
            regret, wstar, common = scores(a, b, point)
            assert regret == 0 and wstar <= W
            min_best = max(min_best, common)
    assert cells and W >= 0
    return ('inf' if continuum else str(len(points)), F(max(map(abs, d)), scale),
            r/scale, w/scale, W/scale, max(F(0), W-w)/scale,
            max(F(0), min_best-w)/scale, ';'.join(cells))


def anonymous_reps(scale):
    for g in product(range(scale+1), repeat=6):
        h = g[::-1]
        if g <= h:
            yield g[:3], g[3:], 1+(g != h)


def run_shape(dest, m, n, d):
    anon = m == 0
    case = 'anon3' if anon else f'{m}x{n}'
    reps = anonymous_reps(d) if anon else representatives(m, n, d)
    hist, weighted = Counter(), Counter()
    max_E, witness = F(-1), None
    with (dest / (case+'.csv.gz')).open('wb') as raw, gzip.GzipFile(
            filename='', mode='wb', mtime=0, fileobj=raw) as compressed, io.TextIOWrapper(
            compressed, encoding='ascii', newline='') as out:
        wr = csv.writer(out, lineterminator='\n')
        wr.writerow(['a','b','den','orbit','nash_count','R_max','R_uniform',
                     'W_uniform','W_star','E_uniform','B_uniform','cells'])
        for a, b, size in reps:
            ans = anonymous(a, b, d) if anon else bimatrix(a, b, m, n, d)
            hist[ans[0]] += 1
            weighted[ans[0]] += size
            # Different games may have different radicals. Compare only within
            # rational bimatrix grids for this optional extremum.
            if not anon and ans[5] > max_E:
                max_E, witness = ans[5], [key(a), key(b)]
            wr.writerow([key(a),key(b),d,size,*ans])
    assert sum(weighted.values()) == (d+1)**(6 if anon else 2*m*n)
    info = dict(den=d, labeled=sum(weighted.values()), orbits=sum(hist.values()),
                orbit_histogram=dict(hist), labeled_histogram=dict(weighted))
    if not anon:
        info.update(max_E_uniform=str(max_E), example=witness)
    print(case, info, flush=True)
    return case, info


def run(dest):
    dest.mkdir(exist_ok=True, parents=True)
    report = dict(run_shape(dest, *v) for v in
                  ((2,2,4), (2,3,1), (3,3,1), (0,0,2)))
    (dest/'summary.json').write_text(json.dumps(report, sort_keys=True, indent=2)+'\n',
                                     encoding='ascii', newline='\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=HOME/'tables')
    run(parser.parse_args().out)
