"""Finite checks for graded source multiplication and coherent period kernels.
Not tests of the full automorphic or p-adic construction. Standard library only.
"""
import cmath
from fractions import Fraction as Q
from itertools import product
import math
import unittest


def compositions(n, k):
    if k == 1:
        yield (n,)
        return
    for j in range(n+1):
        for tail in compositions(n-j,k-1):
            yield (j,)+tail


def multi(a):
    return math.factorial(sum(a))//math.prod(math.factorial(i) for i in a)


def split(gamma, L):
    out=[]
    for c in gamma:
        d=min(c,L);out.append(d);L-=d
    assert L==0
    alpha=tuple(out)
    return alpha,tuple(c-d for c,d in zip(gamma,alpha))


def char_split(chi, orders):
    a=tuple(next(j for j in range(1,r) if j!=c) for c,r in zip(chi,orders))
    return a,tuple((c-j)%r for c,j,r in zip(chi,a,orders))


def character(chi, h, orders):
    return cmath.exp(2j*math.pi*sum(c*x/r for c,x,r in zip(chi,h,orders)))


def coherent(u,a):
    return math.sqrt(multi(a))*math.prod(x**j for x,j in zip(u,a))


def rank_log(L, delta, k, A=1):
    return -A*math.fsum(math.log1p(delta/(L+i)) for i in range(1,k))


class Tests(unittest.TestCase):
    def test_characters_and_ramification(self):
        orders=(3,5)
        H=list(product(*(range(r) for r in orders)))
        for chi in product(*(range(1,r) for r in orders)):
            a,b=char_split(chi,orders)
            self.assertTrue(all(a) and all(b))
            for h in H:
                self.assertAlmostEqual(abs(character(a,h,orders)*character(b,h,orders)-character(chi,h,orders)),0,places=12)
            for j,r in enumerate(orders):
                self.assertAlmostEqual(abs(sum(character(a,tuple(i if h==j else 0 for h in range(len(orders))),orders) for i in range(r))),0,places=12)
        a=(1,1);b=(2,4)
        self.assertAlmostEqual(abs(sum(character(a,h,orders)*character(b,h,orders) for h in H)/len(H)-1),0,places=12)

    def test_monomial_factorization(self):
        for k in (2,3,4):
            for L in range(4):
                for delta in range(4):
                    for gamma in compositions(L+delta,k):
                        a,b=split(gamma,L)
                        self.assertEqual((sum(a),sum(b)),(L,delta))
                        self.assertEqual(tuple(i+j for i,j in zip(a,b)),gamma)

    def test_coisometry_exact(self):
        for k,L,d in ((2,3,4),(3,2,3),(4,2,2)):
            for gamma in compositions(L+d,k):
                v=Q(0)
                for a in compositions(L,k):
                    b=tuple(c-x for c,x in zip(gamma,a))
                    if min(b)>=0:
                        v+=Q(multi(a)*multi(b),multi(gamma))
                self.assertEqual(v,1)

    def test_coherent_kernel(self):
        u=(1/math.sqrt(2),1j/math.sqrt(2),0)
        v=(1/math.sqrt(3),1/math.sqrt(3),1j/math.sqrt(3))
        for d in range(1,13):
            got=sum(coherent(u,a)*coherent(v,a).conjugate() for a in compositions(d,3))
            z=sum(x*y.conjugate() for x,y in zip(u,v))
            self.assertAlmostEqual(abs(got-z**d),0,places=12)
            self.assertLessEqual(abs(got),math.exp(-d*(1-abs(z)**2)/2)+1e-12)

    def test_single_multiplier_rank_bound(self):
        for L,d,k,A in ((100,7,4,2),(1000,50,20,4),(10000,100,50,3)):
            exact=Q(math.comb(L+k-1,k-1),math.comb(L+d+k-1,k-1))**A
            self.assertAlmostEqual(rank_log(L,d,k,A),math.log(float(exact)),places=10)
            self.assertLessEqual(rank_log(L,d,k,A),-A*(k-1)*d/(L+d+k-1)+1e-12)

    def test_haar_moment_exact(self):
        # Beta integral (k-1)*int_0^1 t^d*(1-t)^(k-2) dt.
        for k in range(2,9):
            for d in range(12):
                moment=(k-1)*sum((Q((-1)**j*math.comb(k-2,j),d+j+1) for j in range(k-1)),Q(0))
                self.assertEqual(moment,Q(1,math.comb(d+k-1,k-1)))

    def test_period_not_multiplicative(self):
        # Two-point probability space; neutral factors do not commute with averaging.
        f=(1,-1);g=(1,-1)
        self.assertEqual(sum(f)*sum(g)/4,0)
        self.assertEqual(sum(a*b for a,b in zip(f,g))/2,1)
        for j in range(5):
            psi=character((1,),(j,),(5,))
            self.assertAlmostEqual(abs(psi*psi/psi-psi),0,places=12)


if __name__=='__main__':
    for args in ((1000,50,20,1),(1000,50,20,4),(100000,10000,100,1)):
        print('toy L,delta,k,A:',args,'log rank fraction:',round(rank_log(*args),6),flush=True)
    unittest.main(verbosity=2)
