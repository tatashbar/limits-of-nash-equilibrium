"""Exact Bernstein certificate for the full binary joint frontier.

Run with Python 3 and SymPy. Variables U,V,W name the box coordinates.
The paper's probability cap U is named Y here. Each integer coefficient
table is a positive common multiple of the Bernstein coefficients.
"""
from fractions import Fraction as F
from math import comb
import sympy as sy
import itertools as it
U,V,W=sy.symbols("U V W")
def trans(expr, box):
    """Map a polynomial to a box, then change from powers to Bernstein."""
    X=(U,V,W)[:len(box)]
    P=sy.Poly(expr.subs({x:l+(h-l)*x for x,(l,h) in zip(X,box)}),*X)
    deg=P.degree_list(); deg=tuple(int(x) for x in deg)
    if not (P.domain.is_ZZ or P.domain.is_QQ):
        raise ValueError("Expected exact rational polynomial")
    den,B=P.clear_denoms()
    cs={k:int(v) for k,v in B.terms()}
    if any(cs[k]!=v for k,v in B.terms()):
        raise ValueError("Failed to clear coefficients")
    for j,n in enumerate(deg):
        dd={}; d=1
        for i in range(n+1):d*=comb(n,i)
        for k,v in cs.items():
            i=k[j]
            for a in range(i,n+1):
                b=k[:j]+(a,)+k[j+1:]
                dd[b]=dd.get(b,0)+v*comb(a,i)*(d//comb(n,i))
        cs=dd
    ks=tuple(it.product(*(range(i+1) for i in deg)))
    cs={k:cs.get(k,0) for k in ks}
    return cs,deg
def split(cs,deg,i):
    """De Casteljau at 1/2, scaling both children by 2**deg[i]."""
    n=deg[i]
    A={};B={}
    for k in cs:
        if k[i]:continue
        keys=[k[:i]+(a,)+k[i+1:] for a in range(n+1)]
        c=[cs[j] for j in keys]
        for t in range(n+1):
            A[keys[t]]=c[0]<<(n-t)
            B[keys[n-t]]=c[-1]<<(n-t)
            c=[x+y for x,y in zip(c,c[1:])]
    return A,B
def certify(expr,box):
    num,den=sy.cancel(expr).as_numer_denom()
    D,_=trans(den,box)
    if max(D.values())<0:
        num=-num
    elif min(D.values())<=0:
        raise ValueError("Denominator lacks strict sign certificate")
    A,deg=trans(num,box)
    def rec(cs,b,l):
        if min(cs.values())>=0:return 1
        if l>=28:
            raise ValueError("Bernstein bound not proved",b)
        i=l%len(b); L,H=split(cs,deg,i)
        a,c=b[i];m=F(a+c,2)
        return rec(L,b[:i]+[(a,m)]+b[i+1:],l+1)+rec(H,b[:i]+[(m,c)]+b[i+1:],l+1)
    print("degree",deg,"leaves",rec(A,box,0),flush=True)
for k,(lo,hi) in enumerate([(F(7,20),F(1,2)),(F(1,2),1),(0,1)]):
    L=U if k<2 else 1/U
    Y=(1+L)/2 if k<2 else 1
    C=(1-L)/2 if k==0 else F(1,8)+1/(16*L)
    t=1/(4*(1+L));B=(1-t*t)/2+t/L*(1-t)**2/4
    s=L*V if k<2 else V; d=s/L
    box=[(lo,hi),(0,1 if k<2 else F(5,8))]
    boxes=[box] if k!=1 else [[(lo,F(3,4)),(0,1)],[(F(3,4),1),(0,F(5,6))]]
    for a,f in [(1+d*(1+Y),1),(1+d*(1+Y)+s*(1-2*d),1),(Y/(Y-s)+d*(1+Y),Y/(Y-s))]:
        # Certify the stronger squared bound even where R is negative.
        R=(1-s)*a-C*f-B
        for b in boxes:certify(4*C*f*B-R**2,b)
    if k<2:
        x=W*(Y-s);g=1-2*x*(1-d);A=(2-d)*(x+s)+d
        certify(C*A+B*g-(1-s)*g*A,box+[(0,1)])
    else:
        f=1+d/(2*(1-d)); a=f+2*s+(1-s)*d
        R=(1-s)*a-C*f-B
        D=4*C*f*B-R**2
        for delta in [F(3,8),-F(1,4)]:
            for r,h in [(U*V,U),(U,U*V)]:
                cert=sy.cancel(D).subs({U:r,V:F(1,4)+h*delta},simultaneous=True)
                certify(cert/U**2,[(0,1),(0,1)])
L=U;Y=(1+L)/2;C=(1-L)/2;t=1/(4*(1+L))
B=((1-t*t)/2+t/L*(1-t)**2/4)/(1+Y)
k=C*(2+1/(1+Y))
R=(2-k*(1-V))*(1-L*V)-C-B
certify(4*C*B-R**2,[(F(3,10),F(7,20)),(0,1)])
print('Passed all checks.')
