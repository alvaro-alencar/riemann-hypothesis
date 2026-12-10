"""Finite diagnostics for sparse Katai. No asymptotic or Legendre certification."""
from fractions import Fraction as Q
from math import isqrt, log, sqrt
import unittest
import numpy as np


def primes(N):
    f=bytearray(b'\1')*(N+1); f[:2]=b'\0\0'
    for p in range(2,isqrt(N)+1):
        if f[p]: f[p*p::p]=b'\0'*((N-p*p)//p+1)
    return [p for p in range(2,N+1) if f[p]]


def liouville(N):
    v=[1]*(N+1);v[0]=0
    for p in primes(N):
        q=p
        while q<=N:
            for k in range(q,N+1,q):v[k]*=-1
            q*=p
    return v


def support_count(n,R,e=1):
    X=n*n;b=(n+1)**2
    return sum((b-1)//(e*r)-X//(e*r) for r in range(R,2*R))


def reverse_count(n,R,e=1):
    X=n*n;b=(n+1)**2
    return sum(max(0,min(2*R-1,(b-1)//(e*m))-max(R,X//(e*m)+1)+1)
               for m in range(1,(b-1)//(e*R)+1))


def energy(n,R):
    """Exact product geometry, floating point log weights and zero mode."""
    X=n*n; H=2*n+1;b=X+H
    r=np.arange(R,2*R,dtype=np.int64)
    v,w=np.polynomial.legendre.leggauss(32); v=(v+1)/2
    w=w/2*30*v*v*(1-v)**2
    J=float(w@np.log(X+H*v))
    c=np.zeros(len(r));first=X//r+1;last=(b-1)//r
    for j in range(int(max(0,np.max(last-first+1)))):
        m=first+j;mask=m<=last;x=(r[mask]*m[mask]-X)/H
        c[mask]+=30*x*x*(1-x)**2*np.log(r[mask]/m[mask])
    zero=(H/r)*(2*np.log(r)-J)
    residual=c-zero
    L=1+abs(log(R/n))
    return (int(np.count_nonzero(last>=first)),float(c@c)/(n*L*L),
            float(residual@residual)/(n*L*L),float(residual@residual)/(R*L*L))


class Tests(unittest.TestCase):
    def test_nonresonance(self):
        for K in (2,5,12):
            ps=[p for p in primes(80) if p>K]
            for p in ps:
                for q in ps:
                    for h in range(-K,K+1):
                        for k in range(-K,K+1):
                            if h and k and h*q==k*p:self.assertEqual((p,h),(q,k))

    def test_spectral_energy_bound(self):
        for a in (Q(1,8),Q(1,2),Q(1),Q(2),Q(8),Q(32)):
            s=sum((2/a**2/(1+Q(h)/a)**4 for h in range(1,201)),Q(0))
            bound=4*a*a if a<=1 else Q(2,3)/a
            self.assertLessEqual(s,bound)

    def test_weighted_katai_identity(self):
        N=300; f=liouville(N); P=[p for p in primes(23) if p>5]
        a=[Q((r*r+3*r)%13-6,7) if 100<=r<=N else Q(0) for r in range(N+1)]
        lhs=sum(f[r]*a[r]*sum(r%p==0 for p in P) for r in range(1,N+1))
        rhs=sum(f[p]*f[m]*a[p*m] for p in P for m in range(1,N//p+1))
        self.assertEqual(lhs,rhs)
        S=sum((Q(1,p) for p in P),Q(0))
        err=S*sum(f[r]*a[r] for r in range(1,N+1))-rhs
        var=sum((sum(r%p==0 for p in P)-S)**2 for r in range(1,N+1))
        self.assertLessEqual(err**2,var*sum(x*x for x in a))

    def test_sparse_count(self):
        for n in (32,128,512):
            for R in (n,2*n,4*n,8*n,16*n):
                for e in (1,2,3,7):
                    c=support_count(n,R,e)
                    self.assertEqual(c,reverse_count(n,R,e))
                    self.assertLessEqual(c,8*n)

    def test_exponent_budget(self):
        # P^2 times the correlation error is n^(5/8+o(1)).
        self.assertLess(Q(1,2)+2*Q(1,16),1)
        # B=L^(3/4): sqrt(B/L)=L^(-1/8), improves range L^(1/4).
        self.assertEqual((Q(3,4)-1)/2,-Q(1,8))
        self.assertLess(2*Q(3,4)-4,0)
        # B=L/(log L)^4: log B sqrt(B/L) <= 1/log L eventually.
        for L in (10000.,1e6,1e10):
            B=L/log(L)**4
            if B>=3:self.assertLessEqual((1+log(B))*sqrt(B/L),2/log(L))


if __name__=='__main__':
    import sys
    if '--test' in sys.argv:unittest.main(argv=['test'],verbosity=2)
    else:
        print('n,R/n,support_count,raw_energy/(n L_R^2),centered_energy/(n L_R^2),centered_energy/(R L_R^2)')
        for n in (1024,4096,16384):
            for j in (1,2,4,8,16):
                s,*v=energy(n,j*n)
                print(n,j,s,*(f'{x:.8f}' for x in v),sep=',')
        print('Finite diagnostics only; no estimate of the signed Liouville sum.')
