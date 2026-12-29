"""Check finite-order constants by two sums and direct integration."""
from math import comb, factorial
from fractions import Fraction as Q
from mpmath import mp as m
m.dps=100

def test(k):
    D=sum(Q((-1)**j*comb(k-1,j)*2**(k-1-j),2*j+1) for j in range(k))
    E=sum(Q(comb(k-1,j)*4**j*factorial(j)**2,factorial(2*j+1)) for j in range(k))
    assert D==E
    C=(Q(7,5)**k-Q(3,5)**k)/(2*k*D)
    d=m.mpf(D.numerator)/D.denominator
    norm=m.quad(lambda t: (2-t*t)**(k-1),[0,1])
    assert abs(d/norm-1)<m.mpf('1e-80')
    h=m.mpf(C.numerator)/C.denominator
    print(k,m.nstr(h,10),m.nstr(h**(1/m.mpf(k)),11),m.nstr(h*(m.mpf(10)/7)**k*m.sqrt(k*m.pi/2),11))
for k in [1,2,3,4,5,6,10,20,50,100,200,400]:test(k)
