"""Exact joint thresholds on the full normalized 2 by 2 cube.

python3 -B binary_frontier.py --L 1 --eps 1/5 --tau 13/25
python3 -B binary_frontier.py --continuous --eps 1/8 --tau 1
Inputs are exact integers, fractions or decimal strings. Uses SymPy.
"""
import argparse
from sympy import Rational as R, sqrt, simplify, Min

def thresholds(L):
    L=R(L)
    if L<0:
        raise ValueError("L must be nonnegative")
    if L==0:
        return R(1,2),R(3,4)
    sc=Min(L,(L+2-sqrt(L*L+L+1))/3)
    sb=Min(L,(2+2*L-sqrt(4*(1+L)**2-3))/3)
    c=(1-sc)*(sc+sc*(1-sc)/L)/2
    b=(1-sb**2)/2+sb*(1-sb)**2/(4*L)
    return simplify(c),simplify(b)

def solve(L=None,epsilon=None,tau=None):
    c,b=(R(1,8),R(1,2)) if L is None else thresholds(L)
    if epsilon is not None:
        epsilon=R(epsilon)
        if epsilon<0:
            raise ValueError("Regret must be nonnegative")
    if tau is not None:
        tau=R(tau)
        if tau<0:
            raise ValueError("Loss must be nonnegative")
    ok_regret=epsilon is None or (epsilon>c if L is None else epsilon>=c)
    ok_loss=tau is None or tau>=b
    return c,b,bool(ok_regret and ok_loss)

def test():
    assert thresholds(0)==(R(1,2),R(3,4))
    assert not solve(None,"1/8",1)[2] and solve(None,"0.126","1/2")[2]
    assert not solve(1,"1/8",1)[2] and solve(1,"1/5","13/25")[2]
    slopes=["0","1/8","1/4","1/3","1/2","1","2","4","8","16","64"]
    print("L    regret      welfare loss")
    old=(R(1),R(1))
    for level in slopes:
        L=R(level)
        c,b=thresholds(L)
        assert c<old[0] and b<old[1]
        old=c,b
        for j in range(51):
            z=R(j,50)
            s=min(R(1),L*z)
            assert c>=(1-s)*(s+z*(1-s))/2
            assert b>=(1-s*s)/2+z*(1-s)**2/4
        print(f"{level:4} {float(c):.8f}  {float(b):.8f}")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    kind=parser.add_mutually_exclusive_group()
    kind.add_argument("--L",help="nonnegative Lipschitz bound")
    kind.add_argument("--continuous",action="store_true",help="continuity only")
    parser.add_argument("--eps",help="optional maximum worst regret")
    parser.add_argument("--tau",help="optional maximum worst loss")
    args=parser.parse_args()
    if args.L is None and not args.continuous and args.eps is None and args.tau is None:
        test()
    else:
        c,b,feasible=solve(args.L,args.eps,args.tau)
        print("Regret must be",">" if args.L is None else ">=",c,"approximately",c.evalf(14))
        print("Welfare loss cap must be >=",b,"approximately",b.evalf(14))
        print("Jointly feasible" if feasible else "Infeasible")

