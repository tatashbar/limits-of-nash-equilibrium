"""Exact finite examples for the binary public signal transition."""
from fractions import Fraction as F
from itertools import product
from random import Random
rng=Random(3471)

def lower(t):
    eps=4*t**3*(1-30*t)
    c=5*t*t
    ell=eps/(2*t*t*(1-5*t))
    B=(t+ell)/(1-t-ell)
    assert 0<ell<=2*t-50*t*t and 0<B<=3*t-40*t*t
    assert 2*c+(1+2*B)*ell+16*t*t<1
    assert ell+2*(c+B*ell)+16*t*t<2*t+2*t*t
    assert (1-2*c-16*t*t)/(1+2*B)>=1-6*t+54*t*t
    assert B+c<6*t
    U=1-2*t*(1-t)
    V=1-2*t*t
    for x,y in product([-V,0,U],[-U,0,V]):
        b=max(1-U,1-V-x)
        d=max(1-V,1-U-y)
        a,c1=b+x,d+y
        assert all(0<=u<=1 for u in [a,b,c1,d,a+V-1,d+V-1,b+U-1,c1+U-1])
        S=[0,x-4*t*t,y-4*t*(1-t),x+y]
        M=(1-t)**2*S[1]+t*t*S[2]+t*(1-t)*S[3]
        if x==U: assert M>=1-4*t+2*t*t
        if x==U and y==-U: assert M==1-4*t+2*t*t

def upper(s,v,A,B):
    a=A*s
    b=A*(1-s)
    c=B*(1-v)
    d=B*v
    x=1-b
    y=c-1
    X=x-a-d
    Y=-y-a-d
    def welfare(p,q):
        return q*X-p*Y-(A+B)*p*(1-q)
    def regret(p,q):
        g=A*(q-1+s)
        h=B*(p-v)
        return max((1-p)*g,-p*g,(1-q)*h,-q*h)
    D0=welfare(v,1-s)
    D1=D0-welfare(1,1)
    D=min(D0,D1)
    if D<=0 or v+s>=1:return 0
    assert welfare(0,1-s)>=D0 and welfare(v,1)>=D0
    for frac in [F(1,3),F(3,4),F(99,100)]:
        T=D*frac
        H=1-T
        p=1-(1-v)*(1-T/D1)
        q=(1-s)*(1-T/D0)
        assert welfare(0,q)>=D0-T and welfare(p,1)>=D0-T
        assert regret(0,q)==d*q and regret(p,1)==a*(1-p)
        assert min(regret(0,q),regret(p,1))<=min(H**3/8,H**3/(54*(1-H)*(1-H/2)))
    return 1

if __name__=='__main__':
    for j in range(1,501):lower(F(j,20000))
    cases=0
    for _ in range(3000):
        cases+=upper(*(F(rng.randint(1,50),100) for _ in range(4)))
    assert cases>500
    print('Binary transition: 500 boundary rectangles and',3*cases,'edge projection tests passed')
