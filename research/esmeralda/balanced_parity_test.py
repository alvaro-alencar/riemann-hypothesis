"""Exact divisor-complement checks and finite balanced-band diagnostics.
Not a numerical certification of Katai's estimate or of Legendre.
"""
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, log, prod
import argparse
import unittest


def primes(N):
    f=bytearray(b'\1')*(N+1); f[:2]=b'\0\0'
    for p in range(2,isqrt(N)+1):
        if f[p]:f[p*p::p]=b'\0'*((N-p*p)//p+1)
    return [p for p in range(2,N+1) if f[p]]


def segment(n):
    lo=n*n+1; hi=(n+1)**2
    rem=list(range(lo,hi)); fac=[{} for _ in rem]
    for p in primes(n+1):
        for k in range((lo+p-1)//p*p,hi,p):
            i=k-lo
            while rem[i]%p==0:
                fac[i][p]=fac[i].get(p,0)+1;rem[i]//=p
    for i,r in enumerate(rem):
        if r>1:fac[i][r]=1
    return fac


def divisors(f,ell):
    ps=list(f)
    for ex in product(*(range(f[p]+1) for p in ps)):
        yield prod(p**e for p,e in zip(ps,ex)),(-1)**sum(ex),sum(e*ell(p) for p,e in zip(ps,ex))


def weight(n,l,exact=False):
    u=Q(l-n*n,2*n+1) if exact else (l-n*n)/(2*n+1)
    return 30*u*u*(1-u)**2


def sums(n,D,q,ell,exact=False):
    # Entries: total A, twist B, balanced A, balanced B, short A, short B.
    out=[Q(0) if exact else 0. for _ in range(6)]
    for l,f in enumerate(segment(n),n*n+1):
        if gcd(l,q)>1:continue
        W=weight(n,l,exact); L=sum(e*ell(p) for p,e in f.items())
        parity=(-1)**sum(f.values())
        for d,sgn,ld in divisors(f,ell):
            if d>n:continue
            v=W*sgn*(L-2*ld)
            k=2 if d>D else 4
            out[0]+=v;out[1]+=parity*v;out[k]+=v;out[k+1]+=parity*v
    return out


class Tests(unittest.TestCase):
    def test_exact_complement_cut(self):
        for n in range(3,100):
            H=2*n+1;X=n*n;b=(n+1)**2
            for D in {1,n//3,n//4,n//5}:
                if D<1 or H*D>X:continue
                M=X//D
                left={(d,m) for d in range(D+1,n+1) for m in range(X//d+1,(b-1)//d+1)}
                right={(d,m) for m in range(n+1,M+1) for d in range(X//m+1,(b-1)//m+1)}
                self.assertEqual(left,right)

    def test_twisted_fold_exact(self):
        ell=lambda p:p%11+1
        for n in (8,16,31,64):
            D=n//3;M=n*n//D
            for l,f in enumerate(segment(n),n*n+1):
                L=sum(e*ell(p) for p,e in f.items());parity=(-1)**sum(f.values())
                ds=list(divisors(f,ell))
                lhs=sum(parity*s*(L-2*ld) for d,s,ld in ds if D<d<=n)
                rhs=sum(s*(2*ld-L) for m,s,ld in ds if n<m<=M)
                self.assertEqual(lhs,rhs)

    def test_parity_projection_exact(self):
        ell=lambda p:p%7+1
        for n in (12,27,53):
            for q in (1,6,30):
                v=sums(n,n//3,q,ell,True)
                ev=od=Q(0)
                for l,f in enumerate(segment(n),n*n+1):
                    if gcd(l,q)>1:continue
                    L=sum(e*ell(p) for p,e in f.items())
                    val=weight(n,l,True)*sum(s*(L-2*ld) for d,s,ld in divisors(f,ell) if n//3<d<=n)
                    if sum(f.values())%2:od+=val
                    else:ev+=val
                self.assertEqual((v[2]+v[3])/2,ev)
                self.assertEqual((v[2]-v[3])/2,od)
                self.assertEqual(v[0],v[2]+v[4]);self.assertEqual(v[1],v[3]+v[5])

    def test_katai_variance_exact(self):
        for X in (100,257,1024):
            for P in (5,13,29):
                ps=primes(P); S=sum((Q(1,p) for p in ps),Q(0))
                direct=sum((sum(k%p==0 for p in ps)-S)**2 for k in range(1,X+1))
                main=sum(X//p for p in ps)+2*sum(X//(p*q) for i,p in enumerate(ps) for q in ps[i+1:])
                self.assertEqual(direct,main-2*S*sum(X//p for p in ps)+X*S*S)
                self.assertLessEqual(direct,X*S+len(ps)**2+2*S*len(ps))

    def test_exponent_budget(self):
        # P=n^(1/16); P^2 correlations of size n^(1/2+o(1)).
        self.assertLess(Q(1,2)+2*Q(1,16),1)
        # B=L^1/4, K=L; low modes n B log B/sqrt L, high modes n B^2 log B/K.
        self.assertEqual(Q(1,4)-Q(1,2),-Q(1,4))
        self.assertEqual(2*Q(1,4)-1,-Q(1,2))


def report():
    print('Illustrative D=floor(n/4), Q=210; weights normalized by H; finite only')
    print('n,A/H,B/H,balanced_A/H,balanced_B/H,short_A/H,short_B/H,balanced_even/H,balanced_odd/H')
    for n in (128,512,2048,8192,32768,65536):
        a,b,c,d,e,f=[x/(2*n+1) for x in sums(n,n//4,210,log)]
        print(n,*(f'{v:.9g}' for v in (a,b,c,d,e,f,(c+d)/2,(c-d)/2)),sep=',')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--test',action='store_true');a=p.parse_args()
    if a.test:unittest.main(argv=['test'],verbosity=2)
    else:report()
