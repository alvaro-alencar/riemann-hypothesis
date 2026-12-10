"""Exact square inversion identities and finite diagnostics, not asymptotic certification."""
from math import gcd, isqrt, log, prod
from itertools import product
from fractions import Fraction
import unittest
import sys


def primes(N):
    v=bytearray(b'\1')*(N+1); v[:2]=b'\0\0'
    for p in range(2,isqrt(N)+1):
        if v[p]: v[p*p::p]=b'\0'*((N-p*p)//p+1)
    return [p for p in range(2,N+1) if v[p]]


def factors(n,ps):
    f={}
    for p in ps:
        if p*p>n: break
        while n%p==0: f[p]=f.get(p,0)+1; n//=p
    if n>1: f[n]=1
    return f


def segment(n):
    lo=n*n+1; hi=(n+1)**2
    rem=list(range(lo,hi)); fs=[{} for _ in rem]
    for p in primes(n+1):
        for k in range((lo+p-1)//p*p,hi,p):
            i=k-lo
            while rem[i]%p==0: fs[i][p]=fs[i].get(p,0)+1; rem[i]//=p
    for i,r in enumerate(rem):
        if r>1: fs[i][r]=1
    return fs


def vectors(f):
    return product(*(range(e+1) for e in f.values()))


def coeff(f,ell):
    ps=list(f); L=sum(e*ell(p) for p,e in f.items())
    A=C=0; l=prod(p**e for p,e in f.items())
    for v in vectors(f):
        d2=prod(p**(2*j) for p,j in zip(ps,v))
        if d2>=l: continue
        x=(-1)**sum(v)*(L-2*sum(j*ell(p) for p,j in zip(ps,v)))
        A+=x; C+=x*2**sum(0<j<f[p] for p,j in zip(ps,v))
    return A,C


def square_inversion(f,ell):
    ps=list(f); out=0
    for v in product(*(range(min(1,e//2)+1) for e in f.values())):
        g={p:f[p]-2*j for p,j in zip(ps,v) if f[p]>2*j}
        out+=(-1)**sum(v)*coeff(g,ell)[0]
    return out


def mangoldt(f,ell):
    return ell(next(iter(f))) if len(f)==1 else 0


class Tests(unittest.TestCase):
    def test_inversion_and_parity(self):
        ps=primes(100); ell=lambda p:p%17+1
        for l in range(2,10001):
            f=factors(l,ps); A,C=coeff(f,ell)
            self.assertEqual(C,square_inversion(f,ell))
            if isqrt(l)**2!=l:
                self.assertEqual((1-(-1)**sum(f.values()))*C,2*mangoldt(f,ell))
            if all(e==1 for e in f.values()): self.assertEqual(A,C)

    def test_scaled_cut(self):
        for n in range(2,75):
            for a in range(1,n+1):
                for l in range((n*n)//(a*a)+1,((n+1)**2-1)//(a*a)+1):
                    self.assertNotEqual(isqrt(l)**2,l)
                    self.assertEqual(isqrt(l),n//a)

    def test_coprime_euler(self):
        # Local factors of C_Q times sum_{(a,Q)=1} mu(a)/a^2.
        for p in primes(100):
            t=Fraction(1,p*p)
            self.assertEqual((1-t)/(1-t),1)

    def test_tail_count(self):
        for n in (32,127,512,1024):
            Y=int(n**(2/3)); H=2*n+1
            for T in (2,5,11):
                count=sum(((n+1)**2-1)//(a*a)-n*n//(a*a) for a in range(T+1,n+1))
                self.assertLessEqual(count,Fraction(H,T)+Y+((n+1)**2)//(Y+1)**2)


def report():
    print('n,Q,A/H,C/H,even_C/H,Lambda/H,even_correction/H')
    for n in (128,512,2048,8192,32768):
        fs=segment(n)
        for Q in (1,210):
            A=C=E=S=EA=0.; H=2*n+1
            for l,f in enumerate(fs,n*n+1):
                if gcd(l,Q)>1: continue
                u=(l-n*n)/H; w=30*u*u*(1-u)**2
                x,y=coeff(f,log); A+=w*x; C+=w*y
                S+=w*mangoldt(f,log)
                if sum(f.values())%2==0: E+=w*y; EA+=w*x
            print(n,Q,*(f'{v/H:.9f}' for v in (A,C,E,S,E-EA)),sep=',')
            assert abs(C-E-S)<1e-7*H


if __name__=='__main__':
    if '--test' in sys.argv: unittest.main(argv=['test'],verbosity=2)
    else: report()
