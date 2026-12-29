"""Exact Cauchy data, harmonicity, and restriction to both velocity circles."""
import sympy as S
from math import comb
x,y,z,e,h,X,Y,U,V=S.symbols('x y z e h X Y U V',real=True)
I=S.I
s=S.Rational(2,5)
c=h/5
planar=(x,y,z,e,h)
angular=(X,Y,U,V,e,h)

def reduce_by(poly,pairs):
    for left,right in pairs:
        poly=reduce_one(poly,left,right)
    return poly

def reduce_one(poly,left,right):
    # Put the eliminated variable first to make the divisor monic.
    gens=(left,)+tuple(v for v in poly.gens if v!=left)
    div=S.Poly(left**2-right,*gens,domain='QQ')
    return poly.reorder(*gens).rem(div).reorder(*poly.gens)

def sphere_poly(expr):
    return reduce_by(S.Poly(expr,*planar,domain='QQ'),[(h,21)])
def restrict(H):
    a=H.as_expr().subs({x:X+e*U,y:Y+c*e*V,z:s*e*V})
    return angular_poly(a)
def angular_poly(expr):
    return reduce_by(S.Poly(expr,*angular,domain='QQ'),[(h,21),(X,1-Y**2),(U,1-V**2)])

def extend(f,g):
    ans=S.S.Zero
    for r,B in enumerate([f,g]):
        a=S.expand(B)
        while a:
            ans+=z**r*a/S.factorial(r)
            a=-S.diff(a,x,2)-S.diff(a,y,2)
            r+=2
    return sphere_poly(ans)

def design(m):
    # F_m(t,L) by the two-term recurrence. Its coefficient of t^j
    # uses the polynomial extension of AB=(c+i*s*Y)^2/4 on the circle.
    L=(c+I*s*y)**2/4
    t=S.Symbol('t',real=True)
    p,q=2,t
    for _ in range(2,m+1):
        p,q=q,S.expand(t*q-L*p)
    f=g=S.S.Zero
    for j in range(m+1):
        a=S.expand(q).coeff(t,j)*e**(m-j)*S.Rational(2**(m-1),m)
        u=(x*x+y*y-1)/2
        f+=S.im(a)*u**j
        if j:g+=j*S.re(a)*u**(j-1)
    return extend(f,g)

def norm(m):
    return sum(S.Rational((-1)**j*comb(m-1,j)*2**(m-1-j),2*j+1) for j in range(m))

def check(m,H):
    need(not(H.diff((x,2))+H.diff((y,2))+H.diff((z,2))))
    need(max(sum(M[:3]) for M,C in H.terms())<=2*m-1)
    need(H.as_expr().subs({x:0,y:0,z:1,e:0})==(-1)**(m-1)*norm(m))
    A=(X+s-I*c*Y)/2
    B=(X-s+I*c*Y)/2
    expected=S.Rational(2**(m-1),m)*e**m*S.im(S.expand((A*(U+I*V))**m+(B*(U-I*V))**m))
    R=restrict(H)-angular_poly(expected)
    need(all(M[-2]>m for M,C in R.terms() if C))
    return R

def need(flag):
    if not flag:raise ValueError('identity failed')
def finite(m,H,R,C):
    eps=S.Rational(1,2**24)
    M=sum(abs(a)*eps**p[-2]*5**p[-1] for p,a in R.terms())
    L=sum(abs(a)*eps**p[-2]*5**p[-1] for p,a in H.terms() if p[0]==p[1]==0 and p[-2]>0)
    need(L<norm(m))
    fac=(C*norm(m)+M/eps**m)/(C*(norm(m)-L))
    need(fac<S.Rational(1001,1000))
    print('finite upper factor',float(fac))

if __name__=='__main__':
    for m in range(1,7):
        H=design(m)
        R=check(m,H)
        C=((1+s)**m-(1-s)**m)/(2*m*norm(m))
        print('m',m,'terms',len(H.terms()),'C_m',C,flush=True)
        finite(m,H,R,C)
        if m==3:
            for err in [x*x,e,x*e**(m-1),y**(2*m)]:
                try:
                    check(m,H+sphere_poly(err))
                except ValueError:continue
                raise ArithmeticError('Accepted modified lift')
            print('Four modified lifts rejected.')
