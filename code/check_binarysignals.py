"""Exact finite checks accompanying the two-row signal theorem. Standard Python 3."""
from fractions import Fraction as F
from itertools import product


def rank(rows):
    matrix = [list(row) for row in rows]
    count = 0
    for j in range(len(matrix[0])):
        pivot = next((i for i in range(count, len(matrix)) if matrix[i][j]), None)
        if pivot is None:
            continue
        matrix[count], matrix[pivot] = matrix[pivot], matrix[count]
        for i in range(count+1, len(matrix)):
            if matrix[i][j]:
                ratio = matrix[i][j] / matrix[count][j]
                matrix[i] = [a-ratio*b for a,b in zip(matrix[i], matrix[count])]
        count += 1
    return count


def verify_branches(k, last_slope):
    assert k % 2 == 0
    cols = range(1, k+1)
    s = {j: F(k, k+6) if j % 2 else F(1) for j in cols}
    s[k] = F(last_slope)
    z = {j: (-1)**j * s[j] for j in cols}

    def payoffs(p):
        # Include a strictly inferior spare column as in the odd-k case.
        return {0: F(-k), **{j: j*p - F(j*(j-1), 2*k) for j in cols}}

    u = {1: -max(payoffs(F(0)).values())}
    for j in range(1, k):
        value = max(payoffs(F(j,k)).values())
        u[j+1] = -value - s[j+1] * (u[j]+value) / s[j]
    laws, jacobian, welfare = [], [], []
    for i in range(k+1):
        p = F(i,k)
        b = payoffs(p)
        active = {j for j in b if b[j] == max(b.values())}
        assert active == {i, i+1}.intersection(cols)
        weight = sum(1/s[j] for j in active)
        q = [1/(weight*s[j]) if j in active else F(0) for j in cols]
        assert sum(q) == 1
        gap = sum(z[j]*q[j-1] for j in cols)
        assert (gap < 0 if i == 0 else gap > 0 if i == k else gap == 0)
        w = sum((b[j]+u[j]+p*z[j])*q[j-1] for j in cols)
        welfare.append(w)
        laws.append([v*mass for mass in q for v in (p, 1-p)])
        jacobian.append(q)
    assert rank(laws) == k+1
    assert rank(jacobian[:-1]) == k
    # The final welfare is affine in s_k along the recursion.
    assert welfare == [F(0)]*k + [1-last_slope]


def verify_constants(k, e):
    r, sigma = e/128, e/(32*(k+1))
    delta = r*sigma/(64*k*k)
    a = r/k
    chi = a/8
    beta = r*chi**k
    h = r*beta*a/(64*k)
    assert k*h < 1 and k*a < 1
    assert 4*r + F(k*(k-1),2)*8*delta/sigma <= 5*r < 1
    assert h*delta/2 + 2*k*h <= 3*k*h
    assert h*delta/2 + k*h + k*a + 5*r < e
    assert delta + (k+1)*sigma + 10*r < e
    assert 3*k*h/r + 2*k*a < 3*r < e
    assert 3*k*h + 2*k*a + 5*r < e
    assert 3*k*h/r < beta*a/8
    assert (1-5*r)*beta > 3*k*h
    assert chi + a/8 < a


def parity_count(signs):
    # Each small label costs one signal, opposite adjacent large signs
    # may use an interior knot, and compatible large endpoints each cost one.
    return (signs.count(0) + (signs[0] < 0) + (signs[-1] > 0)
            + sum(u*v < 0 for u,v in zip(signs, signs[1:])))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions when running this check.")
    for k in range(2, 41, 2):
        verify_branches(k, 1)
        verify_branches(k, 2)
    print("Equilibria, welfare, independence and rank passed for even k = 2,...,40.")
    for k in range(2, 41):
        for e in (F(1), F(1,10), F(1,10000)):
            verify_constants(k, e)
    print("Trimming and gate inequalities passed for 117 parameter choices.")
    for k in range(2, 10):
        assert max(map(parity_count, product((-1,0,1), repeat=k))) == 2*(k//2)+1
    print("Parity count passed for all 29,520 sign strings of lengths 2 through 9.")


if __name__ == "__main__":
    main()
