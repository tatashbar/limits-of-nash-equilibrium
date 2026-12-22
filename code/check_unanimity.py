"""Exact arithmetic checks for binary unanimity. Run python3 check_unanimity.py.

Choose rational t and parametrize the two candidates separately, so no
inexact computation of an algebraic root enters the tests.
"""
from fractions import Fraction as Q
from math import comb
from itertools import product


def majority(n, t):
    prob = sum(comb(n, j)*t**j*(1-t)**(n-j) for j in range(n//2+1,n+1))
    if n%2==0:
        prob += comb(n,n//2)*(t*(1-t))**(n//2)/2
    return prob - Q(1,2)


def construct(n, t, m):
    A, C, J = t**n, (1-t)**n, majority(n,t)
    assert Q(1,2**n) <= A <= m <= Q(1,2)
    P = [t**j*(1-t)**(n-j) for j in range(n+1)]
    total = lambda p: sum(comb(n,j)*p[j] for j in range(n+1))
    v = [Q(0)] + [min(P[j],P[n-j]) for j in range(1,n)] + [Q(0)]
    assert total(v)==1-2*J-2*C
    if total(v)>=1-2*m:
        q = [z*(1-2*m)/total(v) for z in v]
    else:
        assert n>=4 and m==A
        u = [Q(0)] + [max(P[j],P[n-j]) for j in range(1,n)] + [Q(0)]
        assert total(u)==1+2*J-2*A
        u[1]=u[-2]=min(u[1:-1])
        assert total(u)>=1-2*m
        weight = (1-2*m-total(v))/(total(u)-total(v))
        q = [a*(1-weight)+b*weight for a,b in zip(v,u)]
    q[0]=q[-1]=m
    assert total(q)==1 and q==q[::-1] and min(q)>=0
    # Subtract a uniform product, leaving nonnegative pure Nash masses.
    rem = [x-q[1] for x in q]
    assert min(rem)>=0 and rem[1]==rem[-2]==0
    assert total(rem)+2**n*q[1]==1
    TV=total([abs(x-y) for x,y in zip(P,q)])/2
    assert TV==max(2*m-A-C,m-A+J)
    return TV


def main():
    tested=0
    for n in range(2,41):
        if n>=4:
            # Polynomial coefficients after division by 1-r.
            p=[sum(comb(n,j) for j in range(min(i,n-1-i)+1))
               - (2*n if 1<=i<n//2 else 0) for i in range(n)]
            assert p[:2]==[1,1-n] and p[2]>=(n-1)*(n-2)//2 and min(p[3:])>=0
        for k in range(10,21):
            t=Q(k,20)
            # t_1 parametrization, then t_0 when it is a candidate.
            A=t**n
            m=majority(n,t)+(1-t)**n
            if A<=Q(1,2):
                construct(n,t,A)
                tested+=1
            if A<=m:
                construct(n,t,m)
                tested+=1
    assert construct(4,Q(3,5),Q(3,5)**4)==Q('.148')
    # Check count dominance before/after geometric averaging of a pair
    # on rational square probabilities with heterogeneous other players.
    for i,j in product(range(7),repeat=2):
        p,q=Q(i,6)**2,Q(j,6)**2
        r=Q(i*j,36)
        assert p*q==r*r and (1-p)*(1-q)<=(1-r)**2
    print('Binary unanimity:',tested,'rational candidate tests passed, n=2,...,40.')


if __name__=='__main__':
    main()
