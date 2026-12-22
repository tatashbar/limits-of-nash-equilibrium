"""Exact rational enclosures for binary populations and signal regimes.

python3 -B code/thresholds.py --players 10
python3 -B code/thresholds.py --loss 49/100 --regret 1/10000000
Inputs may be fractions or terminating decimals. No floating point comparisons.
"""
from fractions import Fraction as F
from math import comb
import argparse

def H(k,s):
    assert k>=2 and k%2==0
    m=k-1
    p=(1+s)/2
    return 2*sum(comb(m,i)*p**i*(1-p)**(m-i) for i in range(k//2,k))-1

def derivative(k,s):
    return (k-1)*comb(k-2,k//2-1)*((1-s*s)/4)**(k//2-1)

def cutoff(k,bits=65):
    if k<2 or k%2: raise ValueError("Expected an even number of players >= 2")
    l,u=F(0),F(1)
    for _ in range(bits):
        s=(l+u)/2
        d=(1-s)*derivative(k,s)-H(k,s)
        if d==0:
            l=u=s
            break
        if d>0: l=s
        else: u=s
    return (1-u)*H(k,l)/2,(1-l)*H(k,u)/2

def show_interval(x):
    a,b=x
    scale=10**12
    return "[%.12f, %.12f]"%((a*scale//1)/scale,(-(-b*scale//1))/scale)

def population(k):
    if k<2:raise ValueError("At least two binary players required")
    if k%2==0:
        print("Critical worst regret",show_interval(cutoff(k)),"(strict)")
        print("Optimal loss above it",1-F(1,2**(k-1)))
    else:
        lo,hi=cutoff(k-1),cutoff(k+1)
        print("Lower bound on cutoff",show_interval(lo),"(strict obstruction)")
        print("Upper bound on cutoff",show_interval(hi))
        if k>=5: print("Optimal loss strictly above that upper bound",1-F(1,2**(k-1)))

def transition(tau):
    if not 0<tau<F(1,2):raise ValueError("Expected 0 < loss < 1/2")
    h=1-2*tau
    t=min(h/6,F(1,40))
    return 4*t**3*(1-30*t),min(h**3/8,h**3/(54*(1-h)*(1-h/2)))

def count(tau,eps):
    if min(tau,eps)<0: raise ValueError("Enter nonnegative budgets")
    if tau==0 or eps==0:return "infeasible"
    if tau>=F(1,2):return "1" if eps>F(1,8) else "2"
    low,high=transition(tau)
    if eps<=low:return "3"
    if eps>high:return "2"
    return "2 or 3 (outside the explicit decision bounds)"

def contact(tau):
    # No claim of a known validity radius for the algebraic transition.
    if not F(1,32)<=tau<F(1,2):return
    lo,hi=F(0),F(1,2)
    for _ in range(180):
        z=(lo+hi)/2
        if (1-z)**2*(1-z-z*z)>2*tau:lo=z
        else:hi=z
    return lo**3*(1-lo)/2,hi**3*(1-hi)/2

def tests():
    assert cutoff(2)==(F(1,8),)*2
    old=F(0)
    for k in [2,4,6,8,10,12,16,20]:
        lo,hi=cutoff(k)
        assert old<lo<=hi<F(1,2) and hi-lo<F(1,10**15)
        for i in range(101):
            x=F(i,100)
            assert (1-x)*H(k,x)/2<=hi
        old=hi
        print("k =",k,"critical regret",show_interval((lo,hi)))
    assert count(F(1,2),F(1,8))=="2"
    assert count(F(1,3),F(1,8))=="2"
    assert count(F(1,2),F(1,7))=="1"
    assert count(F(2,5),F(1,64000))=="3"
    for i in range(1,61):
        tau=(1-F(1,2**i))/2
        l,h=transition(tau)
        a,b=contact(tau)
        assert l<a<=b<h
    print("Threshold enclosures and 60 contact comparisons passed.")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--players",type=int)
    parser.add_argument("--loss",type=F)
    parser.add_argument("--regret",type=F)
    args=parser.parse_args()
    if args.players is not None: population(args.players)
    if args.loss is not None:
        if args.regret is not None:
            print("Full two-by-two cube, minimum signal count",count(args.loss,args.regret))
        if 0<args.loss<F(1,2):
            print("Explicit lower and upper thresholds",transition(args.loss))
            if (v:=contact(args.loss)) is not None:
                print("Contact value",show_interval(v))
                print("Exact only sufficiently close to loss 1/2. The validity radius is unknown.")
    elif args.regret is not None:parser.error("--regret requires --loss")
    elif args.players is None:tests()

