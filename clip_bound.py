"""Check the uniform trial polynomial on the two boundary types exactly."""
from fractions import Fraction as F
from math import comb

def plus(a,b,scale=1):
    c=[0]*max(len(a),len(b))
    for j,v in enumerate(a):c[j]+=v
    for j,v in enumerate(b):c[j]+=scale*v
    return c
def scale(a,s):
    return [x*s for x in a]
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):c[i+j]+=u*v
    return c
def arc(a):
    # t=cos(2 theta)
    T=[[1],[0,1]]
    for j in range(2,len(a)):
        T.append(plus(mul([0,2],T[-1]),T[-2],-1))
    P=[]
    for i,x in enumerate(a):
        for j,y in enumerate(a):
            P=plus(P,T[abs(i-j)],x*y)
    return P
def chord(a):
    # z=x+2i/5. Store Re p and Im p / x in t=x^2.
    R=[]
    I=[]
    for j,x in enumerate(a):
        R=plus(R,[comb(2*j,2*k)*(-F(4,25))**(j-k) for k in range(j+1)],x)
        if j:I=plus(I,[comb(2*j,2*k+1)*(-F(4,25))**(j-k-1)*F(2,5) for k in range(j)],x)
    return plus(mul(R,R),[0]+mul(I,I))

def bernstein(p,a,b):
    n=len(p)-1
    q=[sum(p[i]*comb(i,j)*a**(i-j)*(b-a)**j for i in range(j,n+1)) for j in range(n+1)]
    return [sum(q[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def certify(P,tol,N):
    assert len(P)==5 and P[-1]==1
    for polynomial,a,b in [(arc(P),F(17,25),F(1)),(chord(P),F(0),F(21,25))]:
        result=max(max(bernstein(polynomial,a+(b-a)*k/N,a+(b-a)*(k+1)/N)) for k in range(N))
        print('squared upper',result,float(result),flush=True)
        if result>=tol**2:raise ValueError('insufficient bound')
P=[F(x,10000) for x in (293,-5340,16050,-19380,10000)]
if __name__=='__main__':
    certify(P,F(1,6),4)
    assert F(1,6)<F(4,5)**8
