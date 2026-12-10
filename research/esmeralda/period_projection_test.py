"""Exact finite identities and toy operator tests, not automorphic certification."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod, log1p
import unittest
import numpy as np


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for j in range(n+1):
            for tail in compositions(n-j, k-1):
                yield (j,) + tail


def haar_monomial(a, b):
    # Uniform unit sphere in C^k: phase orthogonality, then Dirichlet(1,...,1).
    if a != b:
        return Q(0)
    return Q(factorial(len(a)-1)*prod(factorial(j) for j in a),
             factorial(sum(a)+len(a)-1))


def multinomial(a):
    return factorial(sum(a))//prod(factorial(j) for j in a)


def log_dimension_curvature(L,t,k,A):
    return A*sum(log1p(-Q(t,L+i)**2) for i in range(1,k))


class Tests(unittest.TestCase):
    def test_sphere_coherent_orthogonality(self):
        for k,L in product(range(2,5),range(5)):
            mon=list(compositions(L,k));d=comb(L+k-1,k-1)
            for a,b in product(mon,repeat=2):
                v=haar_monomial(a,b)*multinomial(a)
                self.assertEqual(v,Q(1,d) if a==b else 0)

    def test_finite_character_orthogonality(self):
        r=5;h=np.arange(r)
        F=np.exp(2j*np.pi*np.outer(h,h)/r)/np.sqrt(r)
        np.testing.assert_allclose(F.conj().T@F,np.eye(r),atol=1e-12)

    def test_normalized_projection(self):
        r=7;h=np.arange(r);F=np.exp(2j*np.pi*np.outer(h,h)/r)/np.sqrt(r)
        U=F[:,1:4];d=3;O=2
        A=np.kron(np.eye(O),U)/np.sqrt(O*d)
        P=O*d*A@A.conj().T
        np.testing.assert_allclose(P@P,P,atol=1e-12)
        np.testing.assert_allclose(A.conj().T@A,np.eye(O*d)/(O*d),atol=1e-12)
        self.assertAlmostEqual(np.linalg.norm(P,2),1)

    def test_compression_budget(self):
        rng=np.random.default_rng(10);E=rng.normal(size=(9,3))+1j*rng.normal(size=(9,3))
        Qs=[E[i:i+3].conj().T@E[i:i+3] for i in (0,3,6)]
        np.testing.assert_allclose(sum(Qs),E.conj().T@E,atol=1e-12)
        for X in Qs:
            self.assertGreaterEqual(np.linalg.eigvalsh(X).min(),-1e-12)

    def test_curvature_both_signs(self):
        for eps in (1e-2,1e-6,1e-12):
            for a,sgn in (((.25,eps,.25),1),((eps,.25,eps),-1)):
                E=np.vstack([np.sqrt(x)*np.eye(2) for x in a]);Qm=[E[i:i+2].T@E[i:i+2] for i in (0,2,4)]
                self.assertLessEqual(np.linalg.norm(E,2),1)
                logs=[np.linalg.slogdet(X)[1] for X in Qm]
                self.assertGreater(sgn*(logs[0]-2*logs[1]+logs[2]),10)

    def test_dimension_curvature_exact_ratio(self):
        for L,t,k,A in ((10,2,3,2),(100,7,5,3),(1000,50,20,4)):
            exact=Q(comb(L-t+k-1,k-1)*comb(L+t+k-1,k-1),comb(L+k-1,k-1)**2)**A
            rhs=prod((1-Q(t,L+i)**2)**A for i in range(1,k))
            self.assertEqual(exact,rhs)
            c=log_dimension_curvature(L,t,k,A)
            bound=A*(k-1)*Q(t*t,(L+1)**2-t*t)
            self.assertLess(c,0)
            self.assertLessEqual(-c,float(bound)+1e-12)


if __name__=='__main__':
    unittest.main(verbosity=2)
