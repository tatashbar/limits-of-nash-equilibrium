"""Exact checks for the orbit and interval results. Run python3 check_joint.py.

The finite witnesses are checked directly on payoff matrices for every pair
of games and every admissible relabeling. The interval grid is a regression
test for the constructions only. The proofs cover the continuous parameter.
"""
from fractions import Fraction as Q
from itertools import product, permutations

one = Q(1)
c = one/2
a = (1-c)/2
b0 = one/100
L = Q(3)
eta = Q(13,25)
ell = Q(89,200)
high = 1-ell
eps = c*ell*high/2


def game(b, extra=False):
    g = (((a-b, a+b), (a+c+b, a+c+b)),
         ((a+c-b, a+c-b), (a+b, a-b)))
    if extra:
        g = tuple(row + ((one/2, b0+(1-2*i)*b),)
                  for i, row in enumerate(g))
    return g


def coords(z, t):
    p, q = (1+t+z)/2, (1+t-z)/2
    return ((p, 1-p), (q, 1-q))


def relabel(g, x):
    # Permutations are written as new-to-old index maps.
    n = len(g[0])
    for i, j in product(permutations(range(2)), permutations(range(n))):
        h = tuple(tuple(g[r][s] for s in j) for r in i)
        y = (tuple(x[0][r] for r in i), tuple(x[1][s] for s in j))
        yield h, y
        if n == 2:
            yield (tuple(tuple(h[s][r][::-1] for s in range(2))
                         for r in range(2)), y[::-1])


def dx(x, y):
    return max(sum(abs(i-j) for i,j in zip(u,v))/2 for u,v in zip(x,y))


def dg(g, h):
    return max(abs(i-j) for r,s in zip(g,h)
               for u,v in zip(r,s) for i,j in zip(u,v))


def stats(g, x):
    p, q = x
    n = len(q)
    assert all(sum(w) == 1 and min(w)>=0 for w in x)
    u, v = (sum(p[i]*q[j]*g[i][j][k]
                for i,j in product(range(2),range(n))) for k in range(2))
    r = max(sum(q[j]*g[i][j][0] for j in range(n)) for i in range(2))-u
    s = max(sum(p[i]*g[i][j][1] for i in range(2)) for j in range(n))-v
    # In this family a single cell simultaneously maximizes both payoffs.
    top = max(max(w) for row in g for w in row)
    assert any((top,top) in row for row in g)
    return max(r,s), top-(u+v)/2, top-max(u,v)


def verify(rule, lip, sym):
    for g,x in rule.items():
        for h,y in rule.items():
            assert dx(x,y) <= lip*dg(g,h)
        for h,y in relabel(g,x):
            assert dx(rule[h],y) <= sym
    return tuple(map(max, zip(*(stats(g,x) for g,x in rule.items()))))


def finite(x, y, lip, sym, extra=False, follow=False):
    D = lip*(c+2*b0)
    def shape(h, sign):
        m = min(D,h)
        s, v = (h+m)/2, (h-m)/2
        return (sign*s if follow else s), v
    rule = {}
    for g,_ in relabel(game(b0), coords(one,Q(0))):
        i,j = next((i,j) for i,j in product(range(2),repeat=2)
                   if g[i][j][0] == a+c+b0)
        z,t = j-i,1-i-j
        sign = z+t
        s,v = shape(x if sign==1 else y, sign)
        rule[g] = coords(s,v) if z else coords(v,s)
    assert len(rule) == 4
    out = verify(rule,lip,sym)
    if extra:
        assert D >= 1
        ext = {}
        p,q = rule[game(b0)]
        for h,_ in relabel(game(b0, True),(p,q+(Q(0),))):
            k=next(k for k in range(3) if h[0][k][0]==one/2)
            base=tuple(row[:k]+row[k+1:] for row in h)
            p,q=rule[base]
            ext[h]=(p,q[:k]+(Q(0),)+q[k:])
        assert len(ext)==12 and verify(ext,lip,sym)==out
    return out


def main():
    # Direct evaluation of all relabelings and ablations.
    E0 = Q('0.20604375')
    assert finite(ell,high,L,eta,True) == (eps,E0,E0)
    assert finite(one,one,Q(50),Q(0),True,True)==(0,0,0)
    assert finite(one,one,L,one,True)==(0,2*b0,2*b0)
    assert finite(one/2,Q('0.54'),L,eta,True)[1:] == (Q('0.1925'),)*2
    assert finite(Q(0),Q(0),Q(0),Q(0))==(0,c/2+b0,c/2+b0)
    gp = lambda x: c*x*x/2+b0*x
    gm = lambda x: c*x*x/2-b0*x
    assert (2*L*b0<ell and 2*high>2*eta and high-ell<=4*L*b0
            and ell+high<=2*eta and gm(high)>gp(ell)
            and high-ell>4*Q('2.7')*b0 and ell+high>2*Q('0.49'))
    delta = one/25000
    low = Q('0.442')
    r,e,w = finite(low,1-low,L,eta,True)
    assert r+2*delta <= eps and e+2*delta == Q('0.206819')
    assert 1-2*low <= 4*L*(b0-delta) and L*(c+2*b0-2*delta)>1
    print('Orbit and tube certificates passed. E =', E0)
    # Nonzero perpendicular coordinates when D<1.
    x,y,D=Q('.78'),Q('.76'),c+2*b0
    r,e,w = finite(x,y,one,Q('.8'))
    assert r == c*x*(1-D)/2
    assert e == c/2+b0-(c*y*D-b0*(y+D))/2
    assert w == e-b0*(y-D)/2
    # Matrix identity on the binary simplex grid, including both BR switches.
    for i,j in product(range(21),repeat=2):
        p,q=Q(i,20),Q(j,20)
        z,t=p-q,p+q-1
        r,e,w=stats(game(b0), coords(z,t))
        assert r==c*(abs(z)+abs(t))*(1-abs(z)+abs(t))/2
        assert e == c*(1-z*z+t*t)/2+b0*(1-z) and w == e-b0*abs(t)
    print('Small-L and 441 profile checks passed.')
    # Evaluate both interval constructions on 82 games for two budgets.
    B = one/10
    for tolerance in [eta,Q('.9')]:
        for branch in ['switch','low','high']:
            A,J = (high,one) if branch=='high' else (Q(0),ell)
            if A>tolerance:
                continue
            s=min(tolerance,J)
            gamma=lambda b:min(2*L*b,b/c,s-A,J-s)
            rule = {}
            for k in range(-20,21):
                b=Q(k,20)*B
                sign=(k>0)-(k<0)
                z=(sign*min(ell,2*L*abs(b)) if branch=='switch'
                   else s-sign*gamma(abs(b)))
                g=game(b)
                p,q=coords(z,Q(0))
                rule[g]=(p,q)
                rule[g[::-1]]=(p[::-1],q)
            r,e,w=verify(rule,L,tolerance)
            assert r<=eps and e==w
            if branch!='switch':
                y=s+gamma(B)
                assert e==c*(1-y*y)/2+B*(1+y)
            else:
                # Check the grid against the analytic piecewise maximum.
                F=lambda b:c*(1-min(ell,2*L*b)**2)/2+b*(1-min(ell,2*L*b))
                assert e<=max(F(b) for b in [0,B,ell/(2*L),1/(4*L*(1+c*L))]
                              if 0<=b<=B)
    print('Interval regression tests passed.')


if __name__=='__main__':
    main()
