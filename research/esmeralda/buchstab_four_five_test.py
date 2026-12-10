"""Finite tests of factor partitions, sieve bookkeeping and a balanced E5 family.
No certification of the analytic estimates, RH, or Legendre. Standard library.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, log, prod
from bisect import bisect_left, bisect_right
import argparse
import unittest


def primes(N):
    a=bytearray(b'\x01')*(N+1); a[:2]=b'\x00\x00'
    for p in range(2,isqrt(N)+1):
        if a[p]: a[p*p::p]=b'\x00'*((N-p*p)//p+1)
    return [p for p in range(2,N+1) if a[p]]


def residual_coefficients(ps,R,V):
    # coefficients of log(p), exactly integral, for squarefree products
    out=[]
    for p in ps:
        others=tuple(q for q in ps if q!=p)
        out.append(sum((-1)**r for r in range(len(others)+1)
                       for a in combinations(others,r) if prod(a)>R) if p>V else 0)
    return out


def is_exceptional(p,a,b,c,R):
    return p>R and a<b<c<=R and a*b*c>R and b*c<=R


def cofactor_box(n,R,a,b,c,P):
    # P is the threshold for the second smallest prime, not a prime itself.
    upper=min((n+1)**2//R, a*R)
    d=a if b>=P else a*b
    q=b*c if b>=P else c
    return d,q,upper


def pair_count(lo,hi,d,A,B,q1,q2):
    return sum(hi//(d*q*q2)-lo//(d*q*q2) for q in range(A,B+1) if q%q1==0)


def expanded_count(lo,hi,d,A,B,ps):
    return sum((-1)**s.count(2)*pair_count(lo,hi,d,A,B,
                         prod(p for p,j in zip(ps,s) if j!=1),
                         prod(p for p,j in zip(ps,s) if j!=0))
               for s in product(range(3),repeat=len(ps)))


def buchstab_indicator(k,z):
    return int(all(k%p for p in primes(z)))


def balanced_five(N):
    """Count a disjoint-prime family over the dyadic block; diagnostic only."""
    lo,hi=N*N,4*N*N
    # In the proof p_i in [N^.35,N^.39]. Integer fifth range is exact.
    pmin,pmax=int(N**.35+0.999999999),int(N**.39)
    small=[p for p in primes(max(2,pmax)) if p>=pmin]
    if len(small)<4:return len(small),0,0,0,0.,0.
    qmax=hi//prod(small[:4]); qs=primes(qmax)
    count=qualified=central=0; mass=0.; groups={}
    for four in combinations(small,4):
        d=prod(four)
        left=bisect_right(qs,max(lo//d,four[-1]));right=bisect_left(qs,(hi+d-1)//d)
        for q in qs[left:right]:
            l=d*q;n=isqrt(l)
            if l==n*n or not N<=n<2*N: continue
            H=2*n+1;u=Q(l-n*n,H)
            count+=1
            # The asymptotic family need not yet satisfy the cuts at finite N.
            # R=floor(n^(197/200)); comparisons below are exact.
            threshold=n**197
            if (q*four[-1])**200>threshold or prod(four[:3])**200<=threshold:
                continue
            qualified+=1
            central+=int(Q(1,10)<=u<=Q(9,10))
            w=30*float(u*u*(1-u)**2)
            v=3*log(l)*w
            mass+=v;groups[n]=groups.get(n,0.)+v
    max_ratio=max((v/(2*n+1) for n,v in groups.items()),default=0.)
    return len(small),count,qualified,central,mass/(3*N*N),max_ratio


class Tests(unittest.TestCase):
    def test_exceptional_coefficient(self):
        ps=primes(100);cases=0
        for a,b,c in combinations(ps,3):
            for R in (15,30,60,90):
                if not (c<=R and b*c<=R<a*b*c):continue
                for p in (101,103):
                    if p<=R:continue
                    for V in (2,7,13):
                        self.assertEqual(residual_coefficients((a,b,c,p),R,V),[0,0,0,-1])
                    cases+=1
        self.assertGreater(cases,0)

    def test_exceptional_partition_exact(self):
        cases=0
        for a,b,c in combinations(primes(47),3):
            for R in (30,80,150,300):
                if not (c<=R and b*c<=R<a*b*c):continue
                p=next(q for q in primes(1000) if q>R)
                l=a*b*c*p;n=isqrt(l)
                for P in (5,11,23,53):
                    d,q,upper=cofactor_box(n,R,a,b,c,P)
                    self.assertEqual(d*q,a*b*c)
                    self.assertTrue(R<d*q<=upper)
                    if b>=P:self.assertTrue(all(q%r for r in primes(P-1)))
                    cases+=1
        self.assertGreater(cases,100)

    def test_divisibility_expansion(self):
        for d in (1,5,17,77):
            for ps in ((),(2,),(2,3),(3,5,7)):
                lo,hi,A,B=100000,101001,15,300
                brute=sum(1 for q in range(A,B+1)
                         for p in range(lo//(d*q)+1,hi//(d*q)+1) if (p*q)%prod(ps)==0)
                self.assertEqual(brute,expanded_count(lo,hi,d,A,B,ps))
                density=sum(Q((-1)**s.count(2),prod(p for p,j in zip(ps,s) if j!=1)*prod(p for p,j in zip(ps,s) if j!=0))
                            for s in product(range(3),repeat=len(ps)))
                self.assertEqual(density,prod(Q(2*p-1,p*p) for p in ps))

    def test_exponent_budgets_exact(self):
        delta=Q(1,100);D=Q(1,100);K=Q(1,4);theta=Q(1,20)
        # per cofactor: N/K, first derivative-test summand, second summand;
        # summing 1/d costs logs, summing 1 costs max(number of a,number of ab).
        self.assertLess(1+2*delta-K+D,1)
        self.assertLess(Q(1,2)+delta+K/2+D+max(Q(1,3)+delta,2*theta),1)
        self.assertLess(Q(1,2)+3*delta+D/2+D,1)
        self.assertLess(2*delta+D+max(Q(1,3)+delta,2*theta),1)

    def test_buchstab_partition(self):
        for z,y in ((2,7),(5,17),(7,31)):
            middle=[p for p in primes(y) if p>z]
            for k in range(1,501):
                rhs=buchstab_indicator(k,z)-sum(int(k%p==0 and buchstab_indicator(k,p-1)) for p in middle)
                self.assertEqual(rhs,buchstab_indicator(k,y))

    def test_five_negative_coefficients(self):
        cases=0
        for ps in combinations(primes(101),5):
            # Restrict to cases with every pair below R and every triple above R.
            R=max(prod(s) for s in combinations(ps,2))
            if R>=min(prod(s) for s in combinations(ps,3)):continue
            self.assertEqual(residual_coefficients(ps,R,1),[-3]*5)
            cases+=1
            if cases>=200:break
        self.assertEqual(cases,200)

    def test_balanced_family_geometry(self):
        N=2**16;lo,hi=N*N,4*N*N
        small=[p for p in primes(int(N**.39)) if p>=N**.35]
        cases=0
        for four in combinations(small,4):
            d=prod(four)
            q=next((q for q in primes(hi//d) if q>lo//d and q>four[-1]),None)
            if q is None:continue
            l=d*q;n=isqrt(l);R=int(n**.985)
            if max(prod(s) for s in combinations(four+(q,),2))<=R<min(prod(s) for s in combinations(four+(q,),3)):
                self.assertEqual(residual_coefficients(four+(q,),R,1),[-3]*5)
                cases+=1
        self.assertGreater(cases,0)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--test',action='store_true');a=parser.parse_args()
    if a.test:unittest.main(argv=['test'],verbosity=2)
    else:
        print('N,small-primes,distinct-five-products,qualified-negative,central-80pct-of-qualified,weighted-negative-mass/(3N^2),max-per-window-ratio')
        for N in (2**16,2**18,2**20):
            print(N,*balanced_five(N),sep=',')
        print('Finite diagnostic, not a uniform estimate. Kernel beta(3,3), illustrative.')
