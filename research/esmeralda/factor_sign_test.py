"""Exact tests for residual Vaughan coefficients and counting reductions.
No test of asymptotic sieve estimates or of RH. Standard library only.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt, log, prod
import unittest


def primes(limit):
    a=bytearray(b'\x01')*(limit+1);a[:2]=b'\x00\x00'
    for p in range(2,isqrt(limit)+1):
        if a[p]: a[p*p::p]=b'\x00'*((limit-p*p)//p+1)
    return [i for i in range(2,limit+1) if a[i]]


def sfdivs(ps):
    for k in range(len(ps)+1):
        for s in combinations(ps,k):
            yield prod(s), (-1)**k


def residual(ps,R,V,ell):
    """Squarefree coefficient, with exact additive weights when ell is integer."""
    return sum(sign*sum(ell(p) for p in ps if d%p and p>V)
               for d,sign in sfdivs(ps) if d>R)


def complement_residual(ps,R,V,ell):
    if len(ps)==1: return 0
    return -sum(ell(p)*sum(sign for d,sign in sfdivs(tuple(q for q in ps if q!=p)) if d<=R)
                for p in ps if p>V)


def two_large_formula(ps,R,V,ell):
    large=tuple(p for p in ps if p>R)
    small=tuple(p for p in ps if p<=R)
    assert len(large)==2 and prod(small)<=R
    if len(small)==0:return -sum(ell(p) for p in large if p>V)
    if len(small)==1:return -ell(small[0]) if small[0]>V else 0
    return 0


def triple_formula(ps,R,V,ell):
    return sum((-1 if all(q>R for q in ps if q!=p) else
                1 if all(q<=R for q in ps if q!=p) and prod(q for q in ps if q!=p)>R else 0)*ell(p)
                for p in ps if p>V)


def pair_count(lo,hi,m,A,B,q1=1,q2=1):
    return sum(hi//(m*a*q2)-lo//(m*a*q2)
               for a in range(A,B+1) if a%q1==0)


def expanded_count(lo,hi,m,A,B,ps):
    total=0
    for choices in product(range(3),repeat=len(ps)):
        q1=prod(p for p,j in zip(ps,choices) if j!=1)
        q2=prod(p for p,j in zip(ps,choices) if j!=0)
        total+=(-1)**choices.count(2)*pair_count(lo,hi,m,A,B,q1,q2)
    return total


def factor_sf(k,ps):
    out=[]
    for p in ps:
        if p*p>k:break
        if k%p==0:
            out.append(p);k//=p
            if k%p==0:return None
    if k>1:out.append(k)
    return tuple(out)


def report(n):
    X=n*n; H=2*n+1; b=X+H
    # Toy parameters: deliberately not those used in the asymptotic proof.
    R=int(n**.85);V=int(n**.10);small=n**.25
    ps=primes(n+1)
    groups={k:0.0 for k in ('small_semiprime','two_large_semiprime','two_large_triple',
                             'remaining_semiprime','nonnegative_triple','four_no_large',
                             'other')}
    counts=dict.fromkeys(groups,0)
    for l in range(X+1,b):
        p=factor_sf(l,ps)
        if not p or len(p)==1:continue
        r=residual(p,R,V,log)
        u=(l-X)/H; W=30*u*u*(1-u)**2 # integral normalized to 1
        nlarge=sum(q>R for q in p)
        if len(p)==2:
            if min(p)<=small:cat='small_semiprime'
            elif nlarge==2:cat='two_large_semiprime'
            else:cat='remaining_semiprime'
        elif len(p)==3:
            cat='two_large_triple' if nlarge==2 else 'nonnegative_triple'
        elif len(p)==4 and nlarge==0:cat='four_no_large'
        else:cat='other'
        groups[cat]+=W*r/H;counts[cat]+=1
    return R,V,groups,counts


class Tests(unittest.TestCase):
    def test_complement_identity(self):
        ps=primes(23);ell=lambda p:p%7+1
        for j in range(1,6):
            for fac in combinations(ps,j):
                for R,V in ((5,2),(12,3),(35,7),(120,11)):
                    self.assertEqual(residual(fac,R,V,ell),complement_residual(fac,R,V,ell))

    def test_semiprime_and_triple(self):
        ps=primes(61);ell=lambda p:p%7+1
        for p,q in combinations(ps,2):
            for R,V in ((8,3),(20,5),(40,7)):
                if q>R:
                    self.assertEqual(residual((p,q),R,V,ell),-(p>V)*ell(p)-(p>R)*ell(q))
        for fac in combinations(ps,3):
            for R,V in ((8,3),(20,5),(40,7)):
                r=residual(fac,R,V,ell)
                self.assertEqual(r,triple_formula(fac,R,V,ell))
                if sum(p>R for p in fac)<=1:self.assertGreaterEqual(r,0)
                if sum(p>R for p in fac)==2:self.assertLessEqual(r,0)

    def test_two_large_exact(self):
        ps=primes(100);ell=lambda p:p%7+1
        for R,V in ((8,2),(15,3),(40,5),(60,7)):
            p,q=[x for x in ps if x>R][:2]
            for j in range(4):
                for m in combinations([x for x in ps if x<=R],j):
                    if prod(m)<=R:
                        fac=tuple(sorted(m+(p,q)))
                        self.assertEqual(residual(fac,R,V,ell),two_large_formula(fac,R,V,ell))

    def test_four_no_large_sign(self):
        # Verify sign exactly by replacing a linear combination of logs
        # by the comparison of products of integer prime powers.
        tested=0
        for fac in combinations(primes(97),4):
            for R,V in ((30,2),(60,3),(100,5)):
                if max(fac)>R or prod(fac)<=R*R*V**3:continue
                ex=[residual(fac,R,V,lambda q:int(q==p)) for p in fac]
                num=prod(p**e for p,e in zip(fac,ex) if e>0)
                den=prod(p**(-e) for p,e in zip(fac,ex) if e<0)
                self.assertGreaterEqual(num,den);tested+=1
        self.assertGreater(tested,100)

    def test_four_one_large_sign(self):
        tested=0;negative=0
        for fac in combinations(primes(67),4):
            for R,V in ((15,3),(35,5),(55,7)):
                if sum(p>R for p in fac)!=1 or prod(fac)<=R*R:continue
                small=fac[:-1];p=fac[-1]
                ex=[residual(fac,R,V,lambda q:int(q==v)) for v in fac]
                num=prod(q**e for q,e in zip(fac,ex) if e>0)
                den=prod(q**(-e) for q,e in zip(fac,ex) if e<0)
                exceptional=prod(small)>R and all(a*b<=R for a,b in combinations(small,2))
                if exceptional:
                    self.assertEqual(ex,[0,0,0,-1]);negative+=1
                else:self.assertGreaterEqual(num,den)
                tested+=1
        self.assertGreater(tested,100);self.assertGreater(negative,0)

    def test_pair_sieve_with_cofactor(self):
        for m in (1,3,7,13):
            for lo,hi in ((10000,10201),(10027,10113)):
                A,B=20,100
                for ps in ((),(2,),(2,3),(3,5,7)):
                    d=prod(ps)
                    brute=sum(1 for a in range(A,B+1)
                              for b in range(lo//(m*a)+1,hi//(m*a)+1) if a*b%d==0)
                    self.assertEqual(brute,expanded_count(lo,hi,m,A,B,ps))
                    main=sum(Q((-1)**s.count(2),prod(p for p,j in zip(ps,s) if j!=1)*prod(p for p,j in zip(ps,s) if j!=0))
                             for s in product(range(3),repeat=len(ps)))
                    self.assertEqual(main,prod(Q(2*p-1,p*p) for p in ps))

    def test_balanced_five_negative(self):
        fac=(89,97,101,103,107);R=50000
        self.assertGreater(prod(fac),R*R)
        # Choose R between pair and triple products instead.
        self.assertLess(max(prod(s) for s in combinations(fac,2)),R)
        self.assertGreater(min(prod(s) for s in combinations(fac,3)),R)
        self.assertEqual(residual(fac,R,2,lambda p:1),-15)


if __name__=='__main__':
    import sys
    if '--test' in sys.argv:unittest.main(argv=['test'],verbosity=2)
    else:
        print('Toy cuts R=n^.85, V=n^.10, small cutoff n^.25; W normalized beta(3,3).')
        for n in (128,256,512,1024,2048,4096,8192):
            R,V,groups,counts=report(n)
            print(n,R,V,','.join(f'{k}={v:.8f}({counts[k]})' for k,v in groups.items()))
