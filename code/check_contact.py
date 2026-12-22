"""Exact identities for the two-versus-three contact theorem. Requires SymPy."""
import sympy as s
z,T=s.symbols('z T', positive=True)
t=z/2
Q=1-t
A=z/Q
U=1-z
E=z**3*(1-z)/2
threshold=(1-z)**2*(1-z-z**2)
e=E/A
m=(t+Q*z)/(Q+t*z)
def same(x,y):
    assert s.cancel(x-y)==0
def welfare(p,q):
    return (U-2*t*A)*(q-p)-2*A*p*(1-q)
same(t*z*A*(Q-Q*z),E)
same(Q*z*A*(t-t*z),E)
same(welfare(t,Q),1-2*z)
same(welfare(t,Q)-welfare(t*z,Q*z),threshold)
same(s.diff(z*z*((1-z)**2-T)/(2*(1-z*z)),z),z*(threshold-T)/(1-z*z)**2)
same((z*z*((1-z)**2-threshold)/(2*(1-z*z))),E)
same((1-2*(m+t*z)/(1+m)-threshold).series(z,0,3).removeO(),z*z)
r=t+Q*z
same(s.limit((t+e/r)/((1-r)*z),z,0),s.Rational(5,6))
same(s.limit(m/z,z,0),s.Rational(3,2))
same(s.limit((U-2*t*A)*(e/t**2-1)-2*A,z,0),1)
a,b,c,d=s.symbols('a b c d',positive=True)
J=a+b+(c+d)/2+1/(108*d*b)+1/(108*c*a)
vars_=(a,b,c,d)
arg={a:s.Rational(1,6),b:s.Rational(1,6),c:s.Rational(1,3),d:s.Rational(1,3)}
same(J.subs(arg),1)
for v in vars_:
    same(s.diff(J,v).subs(arg),0)
assert s.hessian(J,vars_).subs(arg).is_positive_definite
print("Contact theorem. Exact contact, threshold, winding and local convexity identities passed.")
