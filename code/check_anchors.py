from fractions import Fraction as F
n=0
for i in range(8,57):
    for j in range(8,65-i):
        E=F(8,i+1)
        V=F(8,j+1)
        U=F(63-i,8*(i+1))
        assert 12*U*(E+V)>=max(0,F(6*(64-i-j),64)-3*U-V)**2
        n+=1
print("Two-row anchor inequality passed on",n,"boxes")
