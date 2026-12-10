"""Exact toy tests and numerical singular-series diagnostics; not a prime-gap proof."""
from fractions import Fraction as Q
import math
import unittest
import numpy as np


def overlap(a,y,h,p,q):
    return max(0,min(a+y,p,q)-max(a,p-h,q-h))


def centered_energy(a,y,h,mu):
    return sum(sum(mu.get(k,0)-1 for k in range(t+1,t+h+1))**2
               for t in range(a,a+y))


def covariance_energy(a,y,h,mu):
    v=range(a+1,a+y+h)
    return sum((mu.get(p,0)-1)*(mu.get(q,0)-1)*overlap(a,y,h,p,q)
               for p in v for q in v)


def sieve(limit):
    p=np.ones(limit+1,dtype=bool);p[:2]=False
    for k in range(2,math.isqrt(limit)+1):
        if p[k]: p[k*k::k]=False
    return np.flatnonzero(p)


def singular_series(H,prime_cap=200000):
    # Truncated twin-prime product; for shifts <=H all divisor factors exact
    # in floating point provided prime_cap>=H. Infinite product not certified.
    ps=sieve(prime_cap);odd=ps[ps>2]
    C=math.exp(math.fsum(math.log1p(-1/(int(p)-1)**2) for p in odd))
    S=np.zeros(H+1);S[2::2]=2*C
    for p in odd[odd<=H]: S[2*p::2*p]*=(p-1)/(p-2)
    return S,C


def toy_removed(nmax,mu):
    erased=set();n=4
    while n*n<=nmax:
        erased.update(range(n*n+1,min((n+1)**2,nmax+1)))
        n*=2
    nu={k:v for k,v in mu.items() if k not in erased}
    return nu,erased


def tuple_sum(mu,X,shifts):
    return sum(math.prod(mu.get(k+d,0) for d in shifts) for k in range(1,X+1))


class Tests(unittest.TestCase):
    def test_centered_energy_exact(self):
        mu={k:(k*k+3*k)%11 for k in range(1,80)}
        for a,y,h in ((3,7,9),(11,4,13),(12,14,3)):
            self.assertEqual(centered_energy(a,y,h,mu),covariance_energy(a,y,h,mu))

    def test_shift_overlap_exact(self):
        for a,y,h in ((3,7,9),(11,4,13),(12,14,3)):
            for d in range(h+3):
                w=sum(overlap(a,y,h,k,k+d) for k in range(a+1,a+y+h))
                self.assertEqual(w,y*max(h-d,0))

    def test_weight_variation(self):
        for a,y,h in ((3,7,9),(11,4,13),(12,14,3)):
            for d in range(h+1):
                v=[overlap(a,y,h,k,k+d) for k in range(a-2,a+y+h+2)]
                self.assertLessEqual(sum(abs(x-z) for x,z in zip(v,v[1:])),2*min(y,max(h-d,0)))

    def test_sparse_tuple_deletion_bound_exact(self):
        N=1500;mu={k:Q((k*k+3*k)%19,7) for k in range(1,2*N+1)}
        nu,erased=toy_removed(2*N,mu);mass=sum(mu[k] for k in erased);L=max(mu.values())
        for X in (100,400,1500):
            for shifts in ((0,),(0,1),(0,7,40),(0,10,80,100)):
                diff=tuple_sum(mu,X,shifts)-tuple_sum(nu,X,shifts)
                self.assertGreaterEqual(diff,0)
                self.assertLessEqual(diff,len(shifts)*L**(len(shifts)-1)*mass)

    def test_divisor_expansion(self):
        # Finite product comparison independent of the twin-prime normalization.
        H=150;ps=[int(p) for p in sieve(H) if p>2]
        def coeff(r):
            a=Q(1)
            for p in ps:
                if r%p==0:
                    r//=p;a/=p-2
                    if r%p==0:return Q(0)
            return a if r==1 else Q(0)
        for h in range(2,H+1,2):
            direct=math.prod(Q(p-1,p-2) for p in ps if h%p==0)
            div=sum(coeff(r) for r in range(1,h+1,2) if h%r==0)
            self.assertEqual(direct,div)


def report():
    H=65536;S,C=singular_series(H)
    print('truncated C2=',format(C,'.12f'))
    print('h,raw_pair_main/h^2,centered_pair_main/(h log h),centered_pair_main/h^2')
    for h in (64,256,1024,4096,16384,65536):
        d=np.arange(1,h);raw=2*np.dot(h-d,S[1:h]);cen=2*np.dot(h-d,S[1:h]-1)
        print(f'{h},{raw/h**2:.9f},{cen/(h*math.log(h)):.9f},{cen/h**2:.9f}')
    print('This is the singular-series model only, not actual Lambda pair correlations.')


if __name__=='__main__':
    import sys
    if '--test' in sys.argv: unittest.main(argv=['test'],verbosity=2)
    else: report()
