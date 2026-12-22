"""Rational checks for the revised frontiers, axioms and asymmetric blocks."""
from fractions import Fraction as F
from itertools import product
from math import comb
from random import Random

def dot(p,x):
    return sum(a*b for a,b in zip(p,x))

def test_averages():
    """Construct all two-ticket changes in Lemma 11.1, including zeros."""
    rng=Random(94271)
    changes=0
    for n in range(1,10):
        for _ in range(20):
            a=[rng.randrange(4) for _ in range(n)]
            if not any(a): a[-1]=1
            p=[F(x,sum(a)) for x in a]
            table=[[F(rng.randrange(31),30) for _ in range(5)] for _ in range(n)]
            means=[dot(p,c) for c in zip(*table)]
            for k,m in enumerate(means):
                def step(i,j,s,t):
                    assert p[i]*s==p[j]*t and 0<=s<=1 and 0<=t<=1
                    x,y=table[i],table[j]
                    table[i]=[(1-s)*xi+s*yi for xi,yi in zip(x,y)]
                    table[j]=[t*xi+(1-t)*yi for xi,yi in zip(x,y)]
                    assert [dot(p,c) for c in zip(*table)]==means
                while any(p[i] and table[i][k]>m for i in range(n)):
                    i=next(i for i in range(n) if p[i] and table[i][k]>m)
                    j=next(i for i in range(n) if p[i] and table[i][k]<m)
                    x,y=table[i][k],table[j][k]
                    d=min(p[i]*(x-m),p[j]*(m-y))/(x-y)
                    step(i,j,d/p[i],d/p[j])
                    assert m in (table[i][k],table[j][k])
                    changes+=1
                for i in range(n):
                    if not p[i]:
                        j=next(j for j in range(n) if p[j])
                        step(i,j,F(1),F(0))
                        changes+=1
            assert all(row==means for row in table)
    print("Two-label averaging operations verified",changes)

def test_private_gap():
    for i in range(100):
        e=F(i,100)
        a=(1-e)/3
        q=[[a,1-2*a],[F(0),a]]
        for law in (q,list(zip(*q))):
            gains=[sum(law[x][y]*(int(f[x]==y)-int(x==y)) for x in range(2)
                       for y in range(2)) for f in product(range(2),repeat=2)]
            assert max(gains)==e and law[0][1]+law[1][0]>e
    for i,j in product(range(21),repeat=2):
        a,b=F(i,20),F(j,20)
        grad=[0,-a,-b,1-a-b]
        assert max(grad)-min(grad)<=1
    print("Private/public separation and covariance derivative passed")

def unequal(a,b,r):
    """Evaluate the actual three payoff arrays on each candidate support."""
    lam=F(1,4*max(a,b))
    step=lam/1000
    ts=[(2*i-r+1)*step for i in range(r)]
    def paired(i):
        return i if i%2 else i-1
    def line(i,x):
        return i*x-F(i*(i-1),2)*lam
    def offset(i):
        return -line(paired(i),paired(i)*lam)
    def w(j):
        return paired(j)*lam
    def pay(i,j,t):
        p,q=F(i%2==0),F(j%2==0)
        return (line(i,q)+offset(j),line(j,p)+offset(i)-j*t-t*p+t*w(j),
                2*t*(p-w(j))-t*t)
    def mix(i,p):
        return {i:p if i%2==0 else 1-p, i+1:1-p if i%2==0 else p}
    def verify(row,col,third):
        laws=[row,col,third]
        values=[]
        for player,choices in enumerate((range(1,a+1),range(1,b+1),ts)):
            vals={}
            for ac in choices:
                parts=laws[:]
                parts[player]={ac:F(1)}
                vals[ac]=sum(p*q*h*pay(i,j,t)[player]
                     for (i,p),(j,q),(t,h) in product(*(d.items() for d in parts)))
            assert {key for key,v in vals.items() if v==max(vals.values())}==set(laws[player])
            values.append(max(vals.values()))
        return sum(values)
    assert verify({1:F(1)},{1:F(1)},{ts[0]:F(1)})<0
    opt=0
    count=1
    for i,j in product(range(1,a),range(1,b)):
        q=i*lam
        thirds=[{ts[0]:F(1)}]
        if j%2:
            thirds=[{t:F(1)} for t in ts]+[{t:F(1,2),h:F(1,2)} for t,h in zip(ts,ts[1:])]
        for third in thirds:
            s=sum(x*t for t,x in third.items())
            p=j*lam+s*(1+w(j)-w(j+1))
            row,col=mix(i,p),mix(j,q)
            value=verify(row,col,third)
            assert 0<p<1 and 0<q<1
            assert value<=0
            assert (value==0)==bool(i%2 and j%2 and len(third)==1)
            if value==0:
                # Changing A_ijt by d changes q to (q+d)/(1+d).
                d=lam/100
                q_new=(q+d)/(1+d)
                assert line(i,q_new)+d*(1-q_new)==line(i+1,q_new)
                assert (line(i+1,q_new)-line(i+1,q))/d==(i+1)*(1-q)/(1+d)
                opt+=1
            count+=1
    assert opt==((a-1)*(b-1)//4)*r
    print("Unequal block",a,b,r,"equilibria checked",count,"optimal",opt)

def square():
    for h,l in product(range(12),repeat=2):
        if not h+l:continue
        p=F(h,h+2*l)
        v=F(2+10*h,2*h+l)+F(2-8*h-6*l,h+2*l)
        assert v==F(-6*(h*(h-1)+l*(l-1)),(2*h+l)*(h+2*l))
        triple=F(2+10*h,2*h+l)+F(2,3*(h+2*l))-5*p+F(4,3)+F(2,3)*p-F(1,9)
        assert triple-4==F(-8*(h-l)**2-30*h*(h-1)-42*l*(l-1),9*(2*h+l)*(h+2*l))
    d=80*F(1,2**24)
    assert 13*d+3072*(F(1,2**16)+d)<F(1,3)
    for u in range(33):
        for v in range(33-u):
            a,b,c=(F(z,1024) for z in [u,v,32-u-v])
            x=2+b-(1+a)*(2+c-b)/(1-c)
            p,q=F(1,3),(2+c-b)/(3-b)
            assert -1<x<1 and F(3,5)<=q<=F(7,10)
            assert (6+a)*q+x*(1-q)==5*q+(2+b)*(1-q)==4+c
            assert -6*p-3*(1-p)==-8*p-2*(1-p)==-4
    print("Square and triple identities, 561 perturbations and explicit budget passed")

def binary():
    for k in range(2,13):
        for i in range(21):
            s=F(i,20)
            p,q=(1+s)/2,(1-s)/2
            n=k-1
            tv=sum(comb(n,j)*abs(p**j*q**(n-j)-q**j*p**(n-j)) for j in range(n+1))/2
            edge=sum(comb(n,j)*p**j*q**(n-j)*((2*j>n)-(2*j<n)) for j in range(n+1))
            assert tv==edge and (k!=2 or tv==s)
            assert (1-tv)**2<=(1-s*s)**n
    for c in (F(1,8),F(1,6),F(1,4),F(1,3),F(2,5)):
        for i,j in product(range(11),repeat=2):
            p,q=c+(1-2*c)*i/10,c+(1-2*c)*j/10
            if p==q:continue
            s=abs(p-q)
            e=s/(2*c+s)
            x,y=(p+q+(p-q)/e)/2,(p+q-(p-q)/e)/2
            assert 0<=x<=1 and 0<=y<=1
            assert (x*(1+e)+y*(1-e))/2==p
            assert (x*(1-e)+y*(1+e))/2==q
    print("Binary majority overlap and randomized response transformations passed")

if __name__=="__main__":
    test_averages()
    test_private_gap()
    binary()
    square()
    for fmt in [(3,3,1),(3,5,4),(7,3,3),(5,9,5),(9,7,3)]:
        unequal(*fmt)

