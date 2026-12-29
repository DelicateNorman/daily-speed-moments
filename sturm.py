"""Second boundary check by Sturm sequences on slightly enlarged intervals."""
import sympy as S
t=S.Symbol('t',real=True)
def p(z):
    return z**8-S.Rational(969,500)*z**6+S.Rational(321,200)*z**4-S.Rational(267,500)*z**2+S.Rational(293,10000)
def verify(z,tmax):
    f=S.cancel(p(z))
    F=S.cancel(1-36*f*S.conjugate(f))
    q,d=S.fraction(F)
    for expr in (q,d):
        P=S.Poly(expr,t,domain='QQ')
        assert P(0)>0 and P(tmax)>0
        assert P.count_roots(0,tmax)==0
    print('Positive margin on [0,%s], degrees'%tmax,S.degree(q,t),S.degree(d,t))
a=S.Rational(20872,10**5)
b=S.Rational(91652,10**5)
assert 2/(5+S.sqrt(21))<a and S.sqrt(21)/5<b
verify((1+S.I*t)/(1-S.I*t),a)
verify(t+2*S.I/5,b)
