"""Rational certificates and finite falsification tests for the paper.
Python 3.10+, no third-party libraries. These checks do not replace proofs.
"""
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random

def cells(shape):
    return list(product(*(range(m) for m in shape)))

def marginals(Q, shape):
    return [[sum((q for a,q in Q.items() if a[i]==j),F(0)) for j in range(m)]
            for i,m in enumerate(shape)]

def mass(x,a):
    return prod(p[j] for p,j in zip(x,a))

def gains(V,x):
    W=sum(v*mass(x,a) for a,v in V.items())
    g=[[sum(v*prod(x[k][a[k]] for k in range(len(x)) if k!=i)
            for a,v in V.items() if a[i]==j)-W for j in range(len(row))]
       for i,row in enumerate(x)]
    return W,g,max(map(max,g))

def polish(V,x):
    W,g,R=gains(V,x)
    if not R:
        return x
    b=[[max(F(0),s-R/2) for s in row] for row in g]
    den=3*sum(map(sum,b))
    y=[[p+(R/den)*(v-p*sum(row)) for p,v in zip(xi,row)] for xi,row in zip(x,b)]
    W1,_,R1=gains(V,y)
    assert W1-W >= R**2/18 and R1 <= 5*R/3 and W1-W >= R1**2/50
    assert all(sum(row)==1 and min(row)>=0 for row in y)
    return y

def targets():
    for n in (2,3,4):
        for m in (2,3,4):
            for split in [None,F(1,4),F(3,4)]:
                shape=[m]*n
                Q={(j,)*n:F(1,m) for j in range(m)}
                if split is not None:
                    shape[-1]+=1
                    Q[(0,)*n]=split/m
                    Q[(0,)*(n-1)+(m,)]=(1-split)/m
                x=marginals(Q,shape)
                d=F(1,m**(n-1))
                assert sum(Q.values())==1
                assert all(mass(x,a)==d*q for a,q in Q.items())
                if split==F(1,4):
                    low=x[-1]
                if split==F(3,4):
                    assert sum(abs(a-b) for a,b in zip(low,x[-1]))/2==F(1,2*m)
    print("27 critical laws and rectangular marginal separations passed")

def square():
    # Generate exact rational sqrt(s+t^2) by choosing r first, s=r^2+2tr.
    rng=Random(781)
    cnt=0
    for n,m in [(2,2),(2,3),(3,2),(4,2)]:
        shape=[m]*n
        C=8*m**n
        d=F(1,m**(n-1))
        for t in [F(0),F(1,16),F(1,4)]:
            for _ in range(30):
                r={a:F(rng.randrange(21),10*C) for a in cells(shape)}
                r[rng.choice(list(r))]=F(0)
                V={a:1-u*u-2*t*u for a,u in r.items()}
                w={a:max(F(0),1-C*u) for a,u in r.items()}
                Q={a:v/sum(w.values()) for a,v in w.items()}
                x=marginals(Q,shape)
                W,g,R=gains(V,x)
                assert W>=d*(1-2*t*t)
                polish(V,x)
                # Stress the improvement map on arbitrary profiles as well.
                V2={a:F(rng.randrange(9),8) for a in V}
                x2=[[F(v) for v in (rng.randrange(1,10) for _ in range(m))]
                    for _ in range(n)]
                x2=[[v/sum(row) for v in row] for row in x2]
                polish(V2,x2)
                cnt+=1
    print(cnt,"equal-format rational forecasts and twice as many update tests passed")

def signals():
    cases=0
    for shape in [(2,2),(2,3),(3,3),(2,2,3),(2,2,2,2)]:
        S=[a for a in cells(shape) if a[-1]==sum(a[:-1])%shape[-1]]
        assert len(S)==prod(shape[:-1])
        choices=[]
        for m in shape:
            choices.append([[F(1,len(T)) if j in T else F(0) for j in range(m)]
                            for mask in range(1,2**m)
                            for T in [[j for j in range(m) if mask>>j&1]]])
        for x in product(*choices):
            mode=tuple(row.index(max(row)) for row in x)
            inside=sum(mass(x,a) for a in S)
            assert sum(mass(x,a) for a in S if a!=mode)<=1-inside
            rep=max(S,key=lambda a:mass(x,a))
            for s in S:
                if s!=rep:
                    near=sum(mass(x,a) for a in cells(shape)
                             if sum(i!=j for i,j in zip(s,a))==1)
                    assert near>=2*mass(x,s)
            cases+=1
    print(cases,"uniform rectangles passed both modular leakage tests")

def clones():
    beta=F(1,3)
    tau=F(1,10)
    eps=F(1,32)
    a=F(3,4)
    assert beta*a*(1-a)/2==eps and beta*(1-a*a)/2<=tau
    assert tau<beta*(1-(1-a)**2)/2
    # At z=0 or a small nonzero z both sign conventions can be tested.
    for z in (F(0),F(1,128),F(-1,128)):
        for sig in (-1,1):
            p=(1+sig*a)/2
            w=beta+beta*(p*p+(1-p)**2)+z*(2*p-1)
            assert 2*beta+abs(z)-w<=tau
            assert beta*(max(p,1-p)-p*p-(1-p)**2)==eps
    # Exact merged payoffs and regret for nonuniform lifts.
    z=F(1,128)
    for na,nb in [(1,1),(3,4),(9,2)]:
        p=F(7,8)
        row=[p/na]*na+[(1-p)/nb]*nb
        signs=[1]*na+[-1]*nb
        value=[sum(q*(beta+beta*(i==j)+z*j) for j,q in zip(signs,row)) for i in signs]
        assert max(value)-sum(t*u for t,u in zip(row,value))==eps
    print("Near-copy witness, signed conventions and exact lifts passed")

if __name__=="__main__":
    targets()
    square()
    signals()
    clones()
