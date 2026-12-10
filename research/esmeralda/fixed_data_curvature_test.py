"""Checks for the fixed-data arithmetic curvature identity, not a Lean proof.
All model parameters in the tests are small toy parameters, not admissible GRH data.
"""
from fractions import Fraction as Q
import math
import unittest


def pos(t):
    return max(0, t)


def window(n):
    lo, hi = n*n, (n+1)**2
    return Q(lo), Q(lo+hi, 2), Q(hi), Q(hi-lo, 2)


def second(f, lo, mid, hi):
    return f(lo)-2*f(mid)+f(hi)


def aggregated(z, weights, q, A, B, r):
    """Sum of A translated place weights, divided by b, with two cutoffs."""
    return sum((w*(B*pos(z/k-1) + (A-B)*pos(z/k-1/r))
                if k % q == 1 % q else w*A*pos(z/k-1/r))
               for k,w in weights.items())


def separated(n, weights, q, A, B, r):
    _, mid, _, h = window(n)
    local = sum(w*pos(h-abs(Q(k)-mid))/k for k,w in weights.items()
                if k % q == 1 % q)
    far = sum(w*(A-B*(k % q == 1 % q))*pos(h-abs(Q(k)/r-mid))/k
              for k,w in weights.items())
    return B*local, far


def J(n):
    _, mid, _, h = window(n)
    c=float(mid); v=float(h/mid)
    return c*((1-v)*math.log1p(-v)+(1+v)*math.log1p(v))


def far_kernel(k,n,r):
    _,mid,_,h=window(n)
    return pos(h-abs(Q(k)/r-mid))/k


class Tests(unittest.TestCase):
    def test_exact_hinge_identity(self):
        for n in (2,4,8):
            lo,mid,hi,h=window(n)
            for k in range(1, int(hi)*3+3):
                for r in (Q(1),Q(3),Q(7,2)):
                    got=second(lambda z:pos(z/k-1/r),lo,mid,hi)
                    self.assertEqual(got,pos(h-abs(Q(k)/r-mid))/k)

    def test_exact_split_with_nonnegative_weights(self):
        for n in (2,3,5):
            lo,mid,hi,_=window(n)
            for q,r in ((3,Q(2)),(5,Q(7,2))):
                w={k:Q((k*k+3*k+7)%13,5) for k in range(1,int(r*hi)+1)}
                local,far=separated(n,w,q,4,2,r)
                self.assertEqual(second(lambda z:aggregated(z,w,q,4,2,r),lo,mid,hi),local+far)
                self.assertGreaterEqual(min(local,far),0)

    def test_far_kernel_support_and_variation(self):
        for n in (2,8,16):
            lo,mid,hi,h=window(n); r=Q(11,2)
            points=sorted({r*lo/2,r*lo,r*mid,r*hi,2*r*hi,
                           *[Q(k) for k in range(int(r*lo),int(r*hi)+1)]})
            vals=[far_kernel(k,n,r) for k in points]
            self.assertEqual(max(vals),h/(r*mid))
            self.assertEqual(sum(abs(b-a) for a,b in zip(vals,vals[1:])),2*h/(r*mid))

    def test_far_mass_for_toy_bounded_discrepancy(self):
        # Unit weights and a residue class have densities 1 and 1/q (not primes).
        n,q,A,B=7,5,4,2
        _,mid,hi,h=window(n)
        for r in (Q(2),Q(20),Q(100)):
            lo,_,_,_=window(n)
            far=sum(float((A-B*(k % q==1))*far_kernel(k,n,r))
                    for k in range(int(r*lo),int(r*hi)+1))
            expected=(A-B/q)*J(n)
            # Counting discrepancies for each unit-weight sequence are <=1.
            bound=float((A+B)*2*h/(r*mid))
            self.assertLessEqual(abs(far-expected),bound+1e-12)

    def test_empty_local_window_and_floor_error(self):
        n=6;lo,mid,hi,_=window(n);r=Q(5)
        w={k:Q(0 if lo<k<hi else 1) for k in range(1,int(r*hi)+1)}
        local,far=separated(n,w,3,4,2,r)
        self.assertEqual(local,0);self.assertGreater(far,0)
        for a in range(-5,6):
            for b in range(-5,6):
                for c in range(-5,6):
                    v=(Q(a,3),Q(b,7),Q(c,5))
                    self.assertLess(abs(math.floor(v[0])-2*math.floor(v[1])+math.floor(v[2])-(v[0]-2*v[1]+v[2])),2)

    def test_J_asymptotic(self):
        self.assertLess(abs(J(1000)-1),1e-6)
        self.assertLess(abs(J(100000)-1),1e-9)


if __name__ == '__main__':
    unittest.main(verbosity=2)
