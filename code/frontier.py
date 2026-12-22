"""Exact finite-orbit and interval calculations in the rational-root case.

The default invocation reproduces the paper's primary witness. When the
discriminant is not a rational square, the script deliberately declines
an exact value rather than approximating a feasibility threshold.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import product, combinations
import argparse

def root(x):
    p,q=isqrt(x.numerator),isqrt(x.denominator)
    if F(p*p,q*q)!=x:
        raise ValueError("Pass rational-square discriminant or use the paper's algebraic formulas")
    return F(p,q)

def intervals(c,e):
    if 8*e>=c:
        return [(F(0),F(1))]
    a=(1-root(1-8*e/c))/2
    return [(F(0),a),(1-a,F(1))]

def continuous_interval(c,B,e,eta,L=None):
    """Theorem 4.2 for a single segment. L=None means continuity alone."""
    parts=intervals(c,e)
    ell=parts[0][1]
    def loss(s,b,sign):
        return c*(1-s*s)/2+b*(1-sign*s)
    if L is None:
        switch=max(c/2,loss(ell,B,1))
    else:
        pts=[F(0),B]
        if L:
            pts.extend([ell/(2*L),1/(4*L*(1+c*L))])
        switch=max(loss(min(ell,2*L*b),b,1) for b in pts if 0<=b<=B)
    costs=[switch]
    for a,j in parts:
        if a<=eta:
            s=min(eta,j)
            delta=min(B/c,s-a,j-s)
            if L is not None:
                delta=min(delta,2*L*B)
            costs.append(loss(s+delta,B,-1))
    return min(costs)

def orbit(c,b,e,eta,L):
    """Theorem 4.1 when D>=1. The feasible scalar intervals are rational.

    For x,y at opposite own signs, equality of the gains factors as
    (x+y)(c(x-y)/2+b)=0. A line arrangement therefore suffices.
    """
    if L*(c+2*b)<1:
        raise ValueError("This vertex routine covers D>=1; the paper also treats D<1.")
    parts=intervals(c,e)
    G=lambda x,sign:c*x*x/2+sign*b*x
    candidates=[(F(0),'uniform')]
    for lo,hi in parts:
        x=min(hi,2*L*b)
        if lo<=x:
            candidates.append((G(x,1),f'favored {x}'))
    for (l,h),(a,d) in product(parts,repeat=2):
        lines=[(1,0,l),(1,0,h),(0,1,a),(0,1,d),
               (1,1,2*eta),(1,-1,4*L*b),(-1,1,4*L*b),
               (1,-1,-2*b/c)]
        for (A,B,C),(U,V,W) in combinations(lines,2):
            det=A*V-B*U
            if not det:
                continue
            x,y=(C*V-B*W)/det,(A*W-C*U)/det
            if l<=x<=h and a<=y<=d and x+y<=2*eta and abs(x-y)<=4*L*b:
                candidates.append((min(G(x,1),G(y,-1)),f'mixed signs ({x}, {y})'))
    best,rule=min(candidates,key=lambda item:(-item[0],item[1]))
    return c/2+b-best,rule

def figure(k):
    """Return E/beta in Figure 1 where the left branch has a rational root."""
    if k<0 or (1+k)**2>2:
        raise ValueError("K is outside the displayed range")
    if 12*k<1:
        return 2*(1-((3-root(1-12*k))/4)**2)
    m=(1+k)**2/4
    return max(1-2*m,(1-m)**2/14)

def main():
    c,b,e,eta,L=F(1,2),F(1,100),F(89*111,160000),F(13,25),F(3)
    assert orbit(c,b,e,eta,L)[0]==F(32967,160000)
    assert orbit(c,b,e,eta,F('2.7'))[0]>F(32967,160000)
    assert orbit(c,b,e,F('.49'),L)[0]>F(32967,160000)
    assert orbit(c,b,e,F(1),L)[0]==2*b
    assert orbit(c,b,F(1),eta,L)[0]<=F('0.1925')
    assert orbit(c,b,e,eta,F(50))[0]==0
    assert continuous_interval(c,b,c/8,F(0))==c/2
    assert continuous_interval(c,b,c/8,F(0),L)>c/2
    assert figure(F(0))==F(3,2)
    assert figure(F(1,12))==F(119,288)
    assert 2*(1-F(9,16))==F(7,8)
    parser=argparse.ArgumentParser(description=__doc__)
    for key,default in zip(('c','b','eps','eta','L'),(c,b,e,eta,L)):
        parser.add_argument('--'+key,type=F,default=default)
    r=parser.parse_args()
    c,b,e,eta,L=r.c,r.b,r.eps,r.eta,r.L
    if not (0<c<1 and 0<b<=(1-c)/2 and e>=0 and 0<=eta<=1 and L>=0):
        parser.error("Invalid format or budget")
    print("Finite orbit optimum and rule:",orbit(c,b,e,eta,L))
    print("Segment optimum with L:",continuous_interval(c,b,e,eta,L))
    print("Segment optimum with continuity:",continuous_interval(c,b,e,eta))

if __name__=="__main__":
    main()
