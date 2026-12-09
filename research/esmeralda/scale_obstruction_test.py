"""Exact rational checks of an artificial short-gap model (not prime weights)."""
from fractions import Fraction as Q
import unittest


def block(n):
    assert n >= 8
    a, b = n*n, (n+1)**2
    L = b-a-1
    left = range(a-L+1, a+1)
    mid = range(a+1,b)
    right = range(b,b+L)
    mean = lambda xs: sum((Q(1,k) for k in xs),Q(0))/L
    ml, mm, mr = map(mean,(left,mid,right))
    alpha = (mm-mr)/(ml-mr)
    changes = {k:alpha for k in left}
    changes.update({k:Q(-1) for k in mid})
    changes.update({k:1-alpha for k in right})
    return a,b,changes


def perturbation(x, changes):
    x=Q(x)
    return sum((v*max(Q(0),Q(1,k)-1/x) for k,v in changes.items()),Q(0))


def envelope(changes):
    lo,hi=min(changes),max(changes)
    return sum(map(abs,changes.values()))*(Q(1,lo)-Q(1,hi))


class TestGapModel(unittest.TestCase):
    def test_mass_and_reciprocal_moments(self):
        for n in (8,16,32,64):
            a,b,c=block(n)
            self.assertEqual(sum(c.values()),0)
            self.assertEqual(sum(v*Q(1,k) for k,v in c.items()),0)
            self.assertTrue(all(0<=1+v<=2 for v in c.values()))
            self.assertTrue(all(1+c[k]==0 for k in range(a+1,b)))

    def test_zero_outside_block(self):
        for n in (8,16,32):
            a,b,c=block(n)
            for x in (1,min(c)-1,min(c),max(c),max(c)+1,max(c)*2):
                self.assertEqual(perturbation(x,c),0)

    def test_envelope_and_disjoint_blocks(self):
        last=0
        for n in (8,16,32,64):
            a,b,c=block(n)
            self.assertGreater(min(c),last)
            last=max(c)
            B=envelope(c)
            self.assertLess(B, Q(100,a))
            for x in range(min(c),max(c)+1, max(1,n//4)):
                self.assertLessEqual(abs(perturbation(x,c)),B)
                self.assertLessEqual(abs(perturbation(x,c))*x,200)

    def test_localization_main_cancelled(self):
        for n in (8,16,32):
            a,b,c=block(n)
            low, high = Q(1,b),Q(1,a)
            center=(low+high)/2;delta=(high-low)/2
            def A(u):
                return sum(((1+c.get(k,0))*max(Q(0),Q(1,k)-u) for k in range(1,b+1)),Q(0))
            self.assertEqual((A(low)-2*A(center)+A(high))/delta,0)


if __name__=='__main__':
    unittest.main(verbosity=2)
