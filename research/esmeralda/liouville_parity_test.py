"""Exact finite identities and numerical parity-sieve diagnostics.
These tests do not certify RH or the analytic mean-square estimates.
"""
from fractions import Fraction as Q
from math import isqrt, log
import argparse
import unittest
import numpy as np


def prime_flags(limit):
    f=np.ones(limit+1,dtype=bool); f[:2]=False
    for p in range(2,isqrt(limit)+1):
        if f[p]: f[p*p::p]=False
    return f


def liouville_table(limit):
    f=prime_flags(limit); lam=np.ones(limit+1,dtype=np.int8);lam[0]=0
    for p0 in np.flatnonzero(f):
        p=int(p0);q=p
        while q<=limit:
            lam[q::q]*=-1;q*=p
    return lam,f


def divisors(k):
    a=[d for d in range(1,isqrt(k)+1) if k%d==0]
    return a+[k//d for d in a if d*d!=k]


def additive_weights(limit):
    ps=np.flatnonzero(prime_flags(limit)); ell=[0]*(limit+1);Mang=[0]*(limit+1)
    for p0 in ps:
        p=int(p0);q=p;w=p%11+1
        while q<=limit:
            Mang[q]=w
            for j in range(q,limit+1,q):ell[j]+=w
            q*=p
    return ell,Mang


def W(n,l):
    H=2*n+1;x=Q(l-n*n,H)
    return 30*x*x*(1-x)**2 if 0<x<1 else Q(0)


def statistics(n,D,lam):
    X=n*n; H=2*n+1; b=X+H
    p=q=sign=geom=0.; error2=0.
    for d in range(1,D+1):
        l=np.arange((X//d+1)*d,b,d,dtype=np.int64)
        u=(l-X)/H; w=30*u*u*(1-u)**2
        C=float(w.sum()); L=float(w@lam[l]); main=H/d
        p+=abs(C+L-main);q+=abs(C-L-main)
        sign+=abs(L);geom+=abs(C-main);error2+=L*L
    return p/H,q/H,sign/H,geom/H,error2


def report():
    print('n in [N,2N), D=floor(N^(3/4)); finite diagnostics only')
    print('N,D,mean_plus_error/H,mean_minus_error/H,mean_signed_error/H,mean_geometric_error/H,max_signed_error/H,sum_d1_signed_square/N^2')
    for N in (32,64,128,256,512,1024):
        D=int(N**.75); lam,f=liouville_table(4*N*N)
        rows=np.array([statistics(n,D,lam) for n in range(N,2*N)])
        e=0.
        for n in range(N,2*N):
            l=np.arange(n*n+1,(n+1)**2);u=(l-n*n)/(2*n+1); w=30*u*u*(1-u)**2
            e+=float(w@lam[l])**2
        print(N,D,*(f'{v:.9g}' for v in (*rows[:,:4].mean(axis=0),rows[:,2].max(),e/N**2)),sep=',')
    print('Parity separation in the largest block: exact support, not a proof of the mean-square theorem.')
    N=1024;lam,f=liouville_table(4*N*N)
    p_count=even_rough=odd_rough=0
    for n in range(N,2*N):
        z=int(n**.99)
        l=np.arange(n*n+1,(n+1)**2)
        rough=np.ones(len(l),dtype=bool)
        for p0 in np.flatnonzero(f[:z+1]):
            p=int(p0);rough[(-int(l[0]))%p::p]=False
        p_count+=int(f[l].sum())
        even_rough+=int(np.sum(rough&(lam[l]==1)))
        odd_rough+=int(np.sum(rough&(lam[l]==-1)))
    print('primes=',p_count,'even rough=',even_rough,'odd rough=',odd_rough)


class Tests(unittest.TestCase):
    def test_complete_multiplicativity(self):
        lam,f=liouville_table(10000)
        for a in range(1,100):
            for b in range(1,100):
                self.assertEqual(int(lam[a*b]),int(lam[a])*int(lam[b]))
        self.assertTrue(np.all(lam[np.flatnonzero(f)]==-1))

    def test_square_convolution(self):
        lam,_=liouville_table(600)
        for k in range(1,601):
            self.assertEqual(sum(int(lam[d]) for d in divisors(k)),int(isqrt(k)**2==k))

    def test_log_convolution(self):
        # Replace log primes by exact positive integers and extend additively.
        lam,_=liouville_table(600);ell,Mang=additive_weights(600)
        for k in range(1,601):
            self.assertEqual(sum(int(lam[d])*ell[k//d] for d in divisors(k)),
                             sum(Mang[k//(a*a)] for a in range(1,isqrt(k)+1) if k%(a*a)==0))

    def test_local_parity_models(self):
        lam,f=liouville_table(400)
        for n in (5,9,15):
            X=n*n;b=(n+1)**2
            for d in range(1,n+1):
                l=[k for k in range(X+1,b) if k%d==0]
                C=sum((W(n,k) for k in l),Q(0))
                L=sum((W(n,k)*int(lam[k]) for k in l),Q(0))
                A=[sum((W(n,k)*(1+sgn*int(lam[k])) for k in l),Q(0)) for sgn in (1,-1)]
                self.assertEqual(A,[C+L,C-L]);self.assertEqual(L,int(lam[d])*sum((W(n,k)*int(lam[k//d]) for k in l),Q(0)))
                self.assertTrue(all(1+int(lam[k])==0 for k in l if f[k]))

    def test_bilinear_separation(self):
        lam,_=liouville_table(600)
        for n in (8,12,20):
            pairs=[(r,m) for r in range(2,n) for m in range(n*n//r+1,((n+1)**2-1)//r+1)]
            difference=sum((W(n,r*m)*int(lam[r])*int(lam[m])*2*int(lam[r*m]) for r,m in pairs),Q(0))
            self.assertEqual(difference,2*sum((W(n,r*m) for r,m in pairs),Q(0)))

    def test_exponent_budget(self):
        for delta in (Q(1,2),Q(1,4),Q(1,10),Q(1,100)):
            eps=delta/4; sigma=Q(1,2)+eps/6; growth=eps/6
            self.assertEqual(4*sigma+2*growth,2+eps)
            self.assertEqual((2+eps)+(1-delta)-2*(1-delta/4),1-delta/4)
            self.assertLess(1-2*delta,1-delta/4)

    def test_rough_parity_exact(self):
        lam,f=liouville_table(4096)
        for n in (16,32,63):
            # z> (n+1)^(2/3): no product of three surviving primes.
            z=int((n+1)**.75);X=n*n;b=(n+1)**2
            if (z+1)**3<=b:continue
            ps=np.flatnonzero(f[:z+1])
            for k in range(X+1,b):
                if any(k%int(p)==0 for p in ps):continue
                self.assertEqual(int(lam[k]),-1 if f[k] else 1)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--test',action='store_true');a=p.parse_args()
    if a.test:unittest.main(argv=['test'],verbosity=2)
    else:report()
