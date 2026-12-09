"""Exact-arithmetic checks of reciprocal-cutoff localization. Not a proof of RH or Legendre."""
from fractions import Fraction as Q
import math
import unittest


def positive(t):
    return max(Q(0), t)


def window(a, b):
    assert 0 < a < b
    low, high = Q(1, b), Q(1, a)
    center = (low + high) / 2
    delta = (high - low) / 2
    return low, center, high, delta


def tent(a, b, k):
    _, center, _, delta = window(a, b)
    return positive(1 - abs(Q(1, k) - center) / delta)


def hinge_combo(a, b, k):
    low, center, high, delta = window(a, b)
    t = Q(1, k)
    return (positive(t-low)-2*positive(t-center)+positive(t-high))/delta


def cumulative(weights, u):
    return sum((weight*positive(Q(1,k)-u) for k,weight in weights.items()), Q(0))


def local_from_global(a, b, weights):
    low, center, high, delta = window(a, b)
    return (cumulative(weights,low)-2*cumulative(weights,center)+cumulative(weights,high))/delta


def main_normalized(a, b, phi=1):
    # -log(low*high/center**2) = log(1+delta**2/(low*high))
    low, _, high, delta = window(a,b)
    return math.log1p(float(delta*delta/(low*high)))/(phi*float(delta))


class LocalizationTests(unittest.TestCase):
    def test_hinge_identity_and_support(self):
        for n in range(2,51):
            a,b = n*n,(n+1)**2
            for k in range(max(1,a-3),b+4):
                w=tent(a,b,k)
                self.assertEqual(w,hinge_combo(a,b,k))
                self.assertTrue(0<=w<=1)
                self.assertEqual(w>0,a<k<b)

    def test_global_to_local_exact(self):
        for n in range(2,31):
            a,b=n*n,(n+1)**2
            weights={k:Q((k*k+7*k)%19,3) for k in range(1,b+6)}
            actual=sum((v*tent(a,b,k) for k,v in weights.items()),Q(0))
            self.assertEqual(actual,local_from_global(a,b,weights))

    def test_main_asymptotic(self):
        for n in (10,100,1000,10000):
            a,b=n*n,(n+1)**2
            ratio=main_normalized(a,b)/((b-a)/2)
            self.assertGreater(ratio,0.99)
            self.assertLess(ratio,1.01)

    def test_one_sided_bound_does_not_control_second_difference(self):
        # All three errors obey R<=1. With no lower bound, D2 can be arbitrarily negative.
        for size in (1,10,100,1000):
            r_low,r_center,r_high=-size,0,-size
            self.assertTrue(max(r_low,r_center,r_high)<=1)
            self.assertEqual(r_low-2*r_center+r_high,-2*size)


if __name__ == '__main__':
    unittest.main(verbosity=2)
