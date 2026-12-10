"""Exact cutoff-averaging identities and finite arithmetic diagnostics.
No certification of RH, sieve estimates, or prime gaps.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, log
import argparse
import random
import unittest


def moments(m):
    return Q(1,m+1)+Q(1,m+2)-Q(1,m+3)-Q(1,m+4)


def a(m):
    return moments(m+2)/moments(m)


def F(m,t):
    x=1-t; v=a(m)
    return v*x**(m+1)/(m+1)-(v+1)*x**(m+3)/(m+3)+x**(m+5)/(m+5)


def J(m,t):
    x=1-t; v=a(m)
    return v*x**(m+2)/((m+1)*(m+2))-(v+1)*x**(m+4)/((m+3)*(m+4))+x**(m+6)/((m+5)*(m+6))


def Z(m):
    return J(m,Q(0))/2


def K(m,t):
    return ((2-t)*F(m,t)-J(m,t))/(2-t)**2/Z(m)


def survival(m,t):
    return J(m,t)/((2-t)*Z(m)) if t<=1 else 0


def signed_subsets(xs):
    for j in range(len(xs)+1):
        for s in combinations(xs,j):
            yield sum(s,Q(0)),(-1)**j


def averaged(m,xs):
    # Coefficient divided by log(l), squarefree composite l.
    return -sum(sign*J(m,t) for t,sign in signed_subsets(xs) if t<=1)/(2*Z(m))


def direct(m,xs):
    return -sum(sign*(2-t)*survival(m,t) for t,sign in signed_subsets(xs) if t<=1)/2


def primes(n):
    a=bytearray(b'\x01')*(n+1);a[:2]=b'\x00\x00'
    for p in range(2,isqrt(n)+1):
        if a[p]:a[p*p::p]=b'\x00'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if a[p]]


def factor_window(n):
    lo=n*n;hi=(n+1)**2
    rem=list(range(lo+1,hi));fac=[[] for _ in rem];good=[True]*len(rem)
    for p in primes(n+1):
        for l in range((lo//p+1)*p,hi,p):
            i=l-lo-1;rem[i]//=p;fac[i].append(p)
            if rem[i]%p==0:
                good[i]=False
                while rem[i]%p==0:rem[i]//=p
    for i,r in enumerate(rem):
        if r>1:fac[i].append(r)
    return [tuple(f) if g else None for f,g in zip(fac,good)]


class Tests(unittest.TestCase):
    def test_exact_parameters(self):
        self.assertEqual(a(1),Q(59,161));self.assertEqual(a(2),Q(83,182))
        self.assertEqual(Z(1),Q(4,483));self.assertEqual(Z(2),Q(1,273))
        for m in (1,2):
            self.assertEqual(F(m,Q(0)),Z(m))
            self.assertEqual(K(m,Q(0)),0);self.assertEqual(K(m,Q(1)),0)
            self.assertEqual(survival(m,Q(0)),1);self.assertEqual(survival(m,Q(1)),0)
            for i in range(101):
                t=Q(i,100)
                self.assertGreaterEqual(K(m,t),0)
                self.assertEqual(J(m,2-t),(-1)**m*J(m,t))

    def test_average_exact(self):
        for m in (1,2):
            for parts in ((1,3),(1,2,3),(1,4,6,8),(2,3,5,7,11)):
                xs=tuple(Q(2*p,sum(parts)) for p in parts)
                self.assertEqual(averaged(m,xs),direct(m,xs))

    def test_parity_cancellation_exact(self):
        rng=random.Random(28)
        for m,js in ((1,(9,11)),(2,(10,12))):
            for j in js:
                for _ in range(3):
                    parts=[rng.randrange(1,30) for _ in range(j)]
                    xs=tuple(Q(2*p,sum(parts)) for p in parts)
                    self.assertEqual(sum(s*J(m,t) for t,s in signed_subsets(xs)),0)
                    self.assertEqual(averaged(m,xs),0)

    def test_semiprimes_exact(self):
        for m in (1,2):
            for i in range(1,11):
                x=Q(i,10)
                self.assertEqual(averaged(m,(x,2-x)),-(J(m,Q(0))-J(m,x))/(2*Z(m)))

    def test_balanced_sign_tradeoff(self):
        self.assertEqual(averaged(1,(Q(2,3),)*3),-Q(466,729))
        self.assertEqual(averaged(2,(Q(2,3),)*3),-Q(608,729))
        self.assertEqual(averaged(1,(Q(2,5),)*5),Q(4056,3125))
        self.assertEqual(averaged(2,(Q(2,5),)*5),Q(73586,78125))

    def test_exponent_budget(self):
        for eps in (Q(1,20),Q(1,100),Q(1,1000)):
            D=eps/8
            self.assertLess(1-eps/4+D,1)
            self.assertLess(Q(2,3)+D,1)
            self.assertLess(Q(2,3)+Q(1,12),1)
            self.assertGreater(2*(eps-D),eps/4)


def report():
    print('Balanced toy log factors: coefficient/log(l)')
    for j in range(2,15):
        xs=(Q(2,j),)*j
        print(j,float(averaged(1,xs)),float(averaged(2,xs)))
    print('Finite arithmetic diagnostics, rough z=n^(1/8), W=1; not asymptotic.')
    print('n,rough_squarefree_composites,m1_positive/H,m1_negative/H,m2_positive/H,m2_negative/H')
    for n in (256,1024,4096,16384):
        pos=[0.,0.];neg=[0.,0.];count=0
        for fac in factor_window(n):
            if not fac or len(fac)<2 or min(fac)**8<=n:continue
            L=sum(log(p) for p in fac);xs=tuple(2*log(p)/L for p in fac);count+=1
            for i,m in enumerate((1,2)):
                b=float(averaged(m,xs))*L
                pos[i]+=max(b,0);neg[i]+=max(-b,0)
        H=2*n+1
        print(n,count,*(f'{v/H:.9f}' for v in (pos[0],neg[0],pos[1],neg[1])),sep=',')
    # Numerical trapezoid: macroscopic negative semiprime mass as c tends to 0.
    M=20000
    for m in (1,2):
        val=log(2)+sum(float(K(m,i/M))*log(M/i) for i in range(1,M))/M
        print(f'm={m},semiprime macro mass limit c->0: {val:.9f}')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--test',action='store_true');args=p.parse_args()
    if args.test:unittest.main(argv=['test'],verbosity=2)
    else:report()
