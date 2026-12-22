"""Exact local checks of the fixed-format convex-domain construction.

Finite rational examples verify the constants, section, auxiliary games and
perturbation inequalities. They do not enumerate the full high-dimensional grid.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod

a = F(1,10000)
assert 14-3072*10*a > 0 and (14-3072*10*a)**2 > 13  # 10a < e_0
half = F(1,2)
def dot(p,q):
    return sum(x*y for x,y in zip(p,q))
def xi(x):
    d=len(x)
    return [1-sum(x)/d]+[t/d for t in x]
def check_aux(x,y,T,p,q):
    d=len(x)
    u=xi(x)
    assert all(min(z)>=0 and sum(z)==1 for z in (u,p,q))
    labels=range(d+1)
    col=[[half+half*((i==j)-u[j]) for j in labels] for i in labels]
    assert all(0<=v<=1 for line in col for v in line)
    assert all(sum(line)==half*(d+1) for line in col)
    assert all(dot(u,vals)==half for vals in zip(*col))
    assert [d*(1-2*col[0][j]) for j in range(1,d+1)]==x
    pure_row=[1-dot(q,line) for line in col]
    pure_col=[dot(p,vals) for vals in zip(*col)]
    val=dot(q,pure_col)
    assert dot(p,pure_row)+val==1
    r=max(max(pure_row)-(1-val),max(pure_col)-val)
    assert max(s-t for s,t in zip(p,u))<=4*r
    tv=sum(abs(s-t) for s,t in zip(p,u))/2
    assert tv<=4*(d+1)*r
    action_one=[half+(T-y+t)/4 for t in [F(0)]+x]
    assert 0<=min(action_one)<=max(action_one)<=1
    assert T-4*(action_one[0]-half)==y
    A=(T-y+dot(x,x)/d)/4
    gain=dot(p,action_one)-half
    assert dot(u,action_one)-half==A
    assert abs(gain-A)<=tv/4
    return r,A,gain

def rounding(x,K,L,T):
    def choices(v):
        lo=F((K*v)//1,K)
        h=(v-lo)*K
        return [(lo,1-h),(lo+F(1,K),h)] if h else [(lo,F(1))]
    def payoff(v):
        return [min(v[:3]),max(v[:3]),abs(v[0]-v[1]),max(v[0],1-v[2]),
                min(F(1),half+L*abs(v[2]-half))]
    d=len(x)
    y=var=mass=F(0)
    mean=[F(0)]*d
    U=[F(0)]*len(payoff(x))
    for point in product(*(choices(t) for t in x)):
        v,p=zip(*point)
        w=prod(p)
        mass+=w
        mean=[s+w*t for s,t in zip(mean,v)]
        var+=w*sum((s-t)**2 for s,t in zip(x,v))
        y+=w*dot(v,v)/d
        U=[s+w*t for s,t in zip(U,payoff(v))]
    D=y-dot(x,x)/d
    assert mass==1 and mean==x
    assert 0<=D<=F(1,K*K)<=T/4 and d*D==var
    err=max(abs(s-t) for s,t in zip(U,payoff(x)))
    assert err**2<=L*L*d*D<=a*a
    return y

def check(format_,L):
    n=len(format_)
    d=format_[-2]-1
    m=n*prod(format_)
    T=a*a/(2*d*L**2)
    K=1+isqrt(4//T)
    kappa=T/(512*(d+1)*a)
    eps=4*kappa*a
    tau=kappa/32
    rho=eps/(m*(64*(d+1)+512))
    delta=m*rho  # conservative rational upper bound on sqrt(m)*rho
    assert 0<T<=F(1,4) and 2*d*T*L**2<=a**2 and F(1,K*K)<=T/4
    K += K%2
    assert 0<kappa<=1 and 0<eps<=T/(128*(d+1))
    assert T-4*(-eps/2)<2*T
    assert 3*T/16-(d+1)*eps>=T/8
    assert 1-8*eps/T>half and 2*eps/kappa+2*a==10*a
    assert 2*delta<eps/4 and (2*(d+1)+10)*delta<eps/8
    assert eps/2+2*delta<eps
    if n==5:
        assert 2*a+((d+1)*eps+5*tau)/(2*kappa)<F(1,4)<F(7,24)
        assert 2*kappa*a+eps/2+(2*(d+1)+10)*delta<5*tau
    uniform=[F(1,d+1)]*(d+1)
    atom=[F(1)]+[F(0)]*d
    x=[F(1,3),F(3,7),half+F(1,3*K)]+[F(j%2) for j in range(d-3)]
    y=rounding(x,K,L,T)
    for p,q in [(xi(x),uniform),(uniform,atom),(atom,uniform),(xi(x),atom)]:
        r,A,gain=check_aux(x,y,T,p,q)
        assert A>=3*T/16
        if r<=eps:
            assert gain>=T/8
    x=[half]*d
    u=xi(x)
    w_cases=set()
    for D in (F(0),T/4,T/2,T,T+eps/4,T+eps/2,T+eps,T+2*eps,T+3*eps,2*T,F(1,4)):
        # Mix center with equally weighted all-zero and all-one corners.
        mass=4*D
        assert 0<=mass<=1
        y=(1-mass)/4+mass/2
        r,A,gain=check_aux(x,y,T,u,uniform)
        assert r==0 and A==gain==(T-D)/4
        w=max(F(0),min(F(1),(A+eps/2)/(3*eps/8)))
        w_cases.add((w>0,w<1))
        assert max(0,A)-w*A<=eps/2
        if 0<w<1:
            assert -w*A==eps*(F(1,6)-F(3,8)*(w-F(2,3))**2)
        if w>0:
            assert D<2*T
        p=[(1-2*delta)*s+2*delta*t for s,t in zip(u,atom)]
        r,_,pert=check_aux(x,y,T,p,uniform)
        assert r<=2*delta and abs(pert-A)<=2*(d+1)*delta
        if w<1:
            assert pert+2*delta<0
        assert max(pert,0)-w*A<=2*(d+1)*delta+eps/2
    assert len(w_cases)==3

if __name__=="__main__":
    for fmt in [(4,4,4,4,2,2,13,13,2),(6,6,12,12,2)]:
        for L in (F(1),F(3,2),F(7),F(103)):
            check(fmt,L)
    print("Fixed convex reductions: 8 parameter settings, 88 switch examples and 208 auxiliary-game checks passed.")
