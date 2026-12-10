"""Finite tests of the factor-tail and largest-prime reductions; no RH certification."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial, gcd, isqrt, log, exp, lgamma, prod
import argparse
import unittest


def primes(n):
    flags = bytearray(b'\x01') * (n+1)
    flags[:2] = b'\x00\x00'
    for p in range(2,isqrt(n)+1):
        if flags[p]: flags[p*p::p] = b'\x00'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if flags[p]]


def subsets(ps):
    for j in range(len(ps)+1):
        for ss in combinations(ps,j):
            yield prod(ss), (-1)**j, ss


def residual(ps,R,V,ell=log):
    total=sum(ell(p) for p in ps if p>V)
    return sum(sign*(total-sum(ell(p) for p in ss if p>V))
               for d,sign,ss in subsets(ps) if d>R)


def factor_window(a,b,ps):
    rem=list(range(a+1,b+1)); fac=[[] for _ in rem]; good=[True]*len(rem)
    for p in ps:
        if p*p>b: break
        for x in range((a//p+1)*p,b+1,p):
            i=x-a-1;rem[i]//=p;fac[i].append(p)
            if rem[i]%p==0:
                good[i]=False
                while rem[i]%p==0: rem[i]//=p
    for i,r in enumerate(rem):
        if r>1:fac[i].append(r)
    return [tuple(f) if g else None for f,g in zip(fac,good)]


def largest_expansion(X,Y,ps,j,z,R,V,ell):
    total=0
    if j<2:return 0
    allowed=[p for p in ps if p>z]
    for small in combinations([p for p in allowed if p**2<=Y],j-1):
        h=prod(small)
        if h*small[-1]>=Y:continue
        for q in allowed:
            if q<=small[-1] or X>=h*q or h*q>Y:continue
            full=small+(q,)
            for i,p in enumerate(full):
                if p<=V:continue
                for d,s,_ in subsets(full[:i]+full[i+1:]):
                    if d>R:total+=s*ell(p)
    return total


def tail_majorant(c,K):
    # Normalized bound before the unknown absolute sieve constant.
    L=1+log((5/6)/c)
    lam=(32/27)*L
    ratio=(3*K+4)/(3*K+1)*lam/(K+1)
    if ratio>=1:return float('inf')
    first=exp(log(3*K+1)+K*log(lam)-lgamma(K+1))
    return (1+1/c)*first/(1-ratio)


class Tests(unittest.TestCase):
    def test_subset_fraction_exact(self):
        tested=0
        ps=(2,3,5,7,11,13,17,19,23,29,31)
        for j in range(3,10):
            for fac in combinations(ps,j):
                n=isqrt(prod(fac));k=j//3
                if n<16:continue
                self.assertTrue((n+1)**8<=n**9) # log b <= (9/4) log n
                count=sum(prod(d)**6<=n**5 for d in combinations(fac,k))
                self.assertGreaterEqual(10*count,comb(j,k));tested+=1
        self.assertGreater(tested,100)

    def test_entropy_binomial_exact(self):
        for k in range(1,100):
            self.assertGreaterEqual((3*k+1)*comb(3*k,k)*4**k,27**k)
            for r in range(3):
                j=3*k+r
                self.assertLessEqual(Q(2**j,comb(j,k)),2**r*(3*k+1)*Q(32,27)**k)

    def test_elementary_symmetric_exact(self):
        p=(3,5,7,11,13,17,19);L=sum(Q(1,q) for q in p)
        for k in range(1,len(p)+1):
            self.assertLessEqual(sum(Q(1,prod(s)) for s in combinations(p,k)),L**k/factorial(k))

    def test_residual_absolute_exact(self):
        p=(3,5,7,11,13,17,19)
        ell=lambda p:p%9+1
        for j in range(2,len(p)+1):
            for fac in combinations(p,j):
                for R,V in ((10,2),(35,5),(200,11)):
                    self.assertLessEqual(abs(residual(fac,R,V,ell)),2**j*sum(map(ell,fac)))

    def test_largest_prime_expansion_exact(self):
        ps=primes(600);ell=lambda p:p%9+1
        for X,Y in ((100,350),(400,600)):
            fs=factor_window(X,Y,ps)
            for j in (2,3,4):
                for z,R,V in ((2,15,5),(3,23,7)):
                    direct=sum(residual(f,R,V,ell) for f in fs if f and len(f)==j and min(f)>z)
                    self.assertEqual(direct,largest_expansion(X,Y,ps,j,z,R,V,ell))

    def test_moving_threshold_sandwich(self):
        ps=primes(1000);ell=lambda p:p%7+1
        for N,M in ((10,4),(20,7)):
            fs=factor_window(N*N,(N+M)**2,ps)
            for j in (2,3):
                for i in range(j):
                    others=[k for k in range(j) if k!=i]
                    for D in combinations(others,1):
                        vals=[0,0,0]
                        for l,f in zip(range(N*N+1,(N+M)**2+1),fs):
                            if not f or len(f)!=j:continue
                            for a,n in enumerate((N,isqrt(l),N+M)):
                                if min(f)**4>n and f[i]**2>n and prod(f[d] for d in D)>n:
                                    vals[a]+=ell(f[i])
                        self.assertGreaterEqual(vals[0],vals[1]);self.assertGreaterEqual(vals[1],vals[2])

    def test_error_exponents_and_tail_ratio(self):
        self.assertEqual(Q(5,6)+Q(1,12),Q(11,12))
        for j in range(2,30):
            self.assertEqual(Q(2)-Q(1,j)-1,Q(1)-Q(1,j))
        for c in (.01,.0001,.000001):
            for K in (20,50,100):
                t=tail_majorant(c,K)
                if t!=float('inf'):
                    lam=(32/27)*(1+log((5/6)/c))
                    finite=(1+1/c)*sum((3*k+1)*exp(k*log(lam)-lgamma(k+1)) for k in range(K,K+100))
                    self.assertGreaterEqual(t*(1+1e-12),finite)


def report():
    print('Bare factorial majorant (UNKNOWN absolute sieve constant omitted)')
    print('c,K,retained_factor_cap,geometric_upper_cap,majorant')
    for c in (.01,.001,.0001,.000001,.00000001):
        K=1
        while tail_majorant(c,K)>.01:K+=1
        print(f'{c:g},{K},{3*K-1},{int(2/c)},{tail_majorant(c,K):.9g}')
    print('Finite window diagnostics: c=1/8, V=n^.01, R=n^.985, unweighted. No asymptotic certification.')
    print('n,z,count,absolute/H,negative/H,absolute>=5/H,absolute>=6/H,absolute>=7/H,max_factors')
    for n in (256,1024,4096,16384,65536):
        a,b=n*n,(n+1)**2;H=b-a;z=int(n**.125);V=int(n**.01);R=int(n**.985)
        fs=factor_window(a,b,primes(n+1));mass={};neg=0.;count=0
        for fac in fs:
            if not fac or len(fac)<2 or min(fac)<=z:continue
            j=len(fac);v=residual(fac,R,V);mass[j]=mass.get(j,0.)+abs(v)
            neg+=max(-v,0.);count+=1
        cols=[n,z,count,sum(mass.values())/H,neg/H,*[sum(v for j,v in mass.items() if j>=k)/H for k in (5,6,7)],max(mass,default=0)]
        print(','.join(f'{x:.9g}' if isinstance(x,float) else str(x) for x in cols))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--test',action='store_true');a=p.parse_args()
    if a.test:unittest.main(argv=['test'],verbosity=2)
    else:report()
