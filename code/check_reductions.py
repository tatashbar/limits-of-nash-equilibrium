"""Exact algebra checks and examples for the topological reductions.
These are tests of the finite parts of the proof. They do not decide extension.
"""
from fractions import Fraction as F
from itertools import product
import sympy as sy

def match():
    r=sy.Rational(1,16)
    d=(sy.sqrt(13)-2)/48
    h=sy.Rational(1,4)-d
    x,y=r+d,r-d
    z=sy.Rational(1,4)
    p=[z+3*x,z-x,z-x,z-x]
    q=[z-3*y,z+y,z+y,z+y]
    assert min(p+q)>0 and sum(p)==sum(q)==1
    assert sy.simplify(d-12*(r*r-d*d))==0
    assert sy.simplify(sum(a*b for a,b in zip(p,q))-h)==0
    assert sy.simplify(max(q)-h-r)==sy.simplify(h-min(p)-r)==0
    assert h*(r-d)-2*d*r>0 and h/64>sy.Rational(1,512)
    t=sy.Symbol("t")
    ps=[z+t*(a-z) for a in p]
    qs=[z+t*(a-z) for a in q]
    M=z-t*t*d
    assert sy.simplify(sum(a*b for a,b in zip(ps,qs))-M)==0
    assert sy.simplify(M-ps[1]-t*r-t*(1-t)*d)==0
    assert sy.simplify(qs[1]-M-t*r+t*(1-t)*d)==0
    print("Exact matching identity, threshold and interpolation checks passed.")

def box():
    zero=F(0)
    u=[F(1,4)]*4
    count=0
    for a,b,c in product(range(9),repeat=3):
        if a+b+c>8: continue
        f=[F(i,8) for i in (a,b,c,8-a-b-c)]
        if min(f)!=0:continue
        v=[f[i]-u[i] for i in range(4)]
        normalize=lambda p:[x/sum(p) for x in p]
        P=normalize([max(zero,i) for i in v])
        Q=normalize([max(zero,-i) for i in v])
        assert all(F(1,4)<=f[i] for i in range(4) if P[i])
        for step in range(9):
            s=F(step,8)
            b=min(2*s,F(1))
            J=[[min(max(2*s-1,zero),max(-vi,zero))+
                min(max(2*s-1,zero),max(vj,zero)) for vj in v] for vi in v]
            H=[[J[i][j]+(i==j) for j in range(4)] for i in range(4)]
            assert max(map(max,H))<=F(7,4)
            assert all(not P[i]*Q[j]*H[i][j] for i,j in product(range(4),repeat=2))
            p=[(1-b)*ui+b*pi for ui,pi in zip(u,P)]
            q=[(1-b)*ui+b*qi for ui,qi in zip(u,Q)]
            loss=sum(p[i]*q[j]*H[i][j]/2 for i,j in product(range(4),repeat=2))
            bestrow=min(sum(q[j]*H[i][j]/2 for j in range(4)) for i in range(4))
            bestcol=min(sum(p[i]*H[i][j]/2 for i in range(4)) for j in range(4))
            assert loss==(1-b*b)/8
            assert loss-bestrow==loss-bestcol==b*(1-b)/8<=F(1,32)
            count+=1
    assert F(1,4)+2*F(1,100)/F(7,8)==F(191,700)<F(1,3)
    print("Disjoint-support cylinder tests passed on",count,"rational inputs.")

def diagonal():
    for n in range(2,11):
        for d,k in [(3,2),(4,3)]:
            mass=min(sum(c.count(j)**n for j in range(k)) for c in product(range(k),repeat=d))
            assert mass==2**n+d-2
        assert F(4,2**n+2)>F(3,2**n+1)
    print("Diagonal threshold constants passed for 2 through 10 players.")

if __name__=="__main__":
    match()
    box()
    diagonal()

