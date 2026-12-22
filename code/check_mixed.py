"""Exact mixed log-odds regret-welfare checks for m=3 through 8 opponents."""
from fractions import Fraction as F
from math import isqrt,comb
def log_lower(t):
    return (t-1)*(5*t+1)/(2*t*(t+2))
def H(m,s):
    return sum(F(comb(m,i),2**(m-1))*(1+s)**i*(1-s)**(m-i)
                for i in range(m//2+1,m+1))-1
def verify(m):
    c=F(3,10)*H(m+(m%2==0),F(2,5))
    def rec(a,b,x,y,d=0):
        if x>b:return 0
        t=b*x*(1-b)*(1-x)
        scale=10**9
        root=F(isqrt(int(t*scale*scale)),scale)
        s=min(1,(b-x)/(b+x-2*b*x+2*root))
        if log_lower(a)+m*log_lower(2*a)+(1-b)*2**m*(c/y-H(m+(m%2==0),s))>0 and c/y-H(m+(m%2==0),s)>0:return 1
        if d>18:raise ValueError(a,b,x,y)
        v=(a+b)/2;w=(x+y)/2
        return sum(rec(i,j,r,t,d+1) for (i,j) in [(a,v),(v,b)] for r,t in [(x,w),(w,y)])
    top=F(3,5)
    print(m,"opponents",rec(c,top,c,top),"certified boxes")
if __name__=='__main__':
    for m in range(3,9):verify(m)
