"""Check both integral formulas on powers of affine null forms over Q."""
from fractions import Fraction as Q
from math import factorial as fac, comb
from functools import cache


@cache
def beta(r, j):
    # Integrate t^r (1-t)^(j-1) by expanding the second factor.
    return sum((-1)**k*Q(comb(j-1,k), r+k+1) for k in range(j))


def evaluate(n, w, v, y, a, inverse, sign=1):
    # U=(w-a^2 v+2aY)^n. D U = -a^2 n(n-1) U_{n-2}.
    x, z, b = w, -a*a*v, 2*a*y
    val = Q(0)
    for j in range(n//2+1):
        l = n-2*j
        if j == 0:
            val += (x+z+b)**l if inverse else (x+b)**l+(z+b)**l-b**l
            continue
        weight = Q(fac(n), fac(l)*fac(j)*fac(j-1))*(sign*w*v*a*a)**j
        for k in range(l+1):
            if inverse:
                t = (x+z)**k*beta(k+j-1, j)
            else:
                t = (-1)**j*(x**k+z**k-int(k == 0))*beta(k, j)
            val += weight*comb(l,k)*b**(l-k)*t
    target = ((x+b)**n+(z+b)**n-b**n if inverse else (x+z+b)**n)
    return val == target


if __name__ == "__main__":
    tests = [(2,-3,1,1),(-1,1,-2,2),(0,4,-3,3),(2,0,1,-2),(1,1,0,1)]
    passed = 0
    for mode in (True, False):
        for test in tests:
            for n in range(36):
                if not evaluate(n,*test,mode):
                    raise ArithmeticError((n, test, mode))
                passed += 1
        if evaluate(4,*tests[0],mode,sign=-1):
            raise ArithmeticError("wrong sign passed")
    print("Exact null-form checks",passed,"and two wrong signs rejected.")
