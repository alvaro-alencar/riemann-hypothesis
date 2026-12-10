"""Exact identities and finite diagnostics for critical centered divisor sums.
This does not certify the asymptotics, RH, or Legendre.
"""
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, log, prod, pi
import argparse
import cmath
import unittest


def primes(N):
    a=bytearray(b'\1')*(N+1); a[:2]=b'\0\0'
    for p in range(2,isqrt(N)+1):
        if a[p]: a[p*p::p]=b'\0'*((N-p*p)//p+1)
    return [p for p in range(2,N+1) if a[p]]


def factor(k,ps):
    f={}
    for p in ps:
        if p*p>k:break
        while k%p==0:f[p]=f.get(p,0)+1;k//=p
    if k>1:f[k]=1
    return f


def divdata(f,ell):
    items=list(f.items())
    for ex in product(*(range(e+1) for p,e in items)):
        yield prod(p**a for (p,e),a in zip(items,ex)),(-1)**sum(ex),sum(ell(p)*a for (p,e),a in zip(items,ex))


def folded(l,n,f,ell):
    L=sum(e*ell(p) for p,e in f.items())
    s0=s1=full=0
    for d,sgn,ld in divdata(f,ell):
        full+=sgn*(L-ld)
        if d<=n:s0+=sgn;s1+=sgn*(L-2*ld)
    return s0,s1,full


def square_convolution(f,ell):
    odd=[p for p,e in f.items() if e%2]
    return (f[odd[0]]+1)//2*ell(odd[0]) if len(odd)==1 else 0


def lambda_f(f): return (-1)**sum(f.values())


def segment(n):
    lo=n*n+1; hi=(n+1)**2
    rem=list(range(lo,hi)); fs=[{} for _ in rem]
    for p in primes(n+1):
        for k in range((lo+p-1)//p*p,hi,p):
            i=k-lo
            while rem[i]%p==0:fs[i][p]=fs[i].get(p,0)+1;rem[i]//=p
    for i,r in enumerate(rem):
        if r>1:fs[i][r]=1
    return fs


def weight(n,l):
    u=Q(l-n*n,2*n+1)
    return 30*u*u*(1-u)**2 if 0<u<1 else Q(0)


def diagnostic(n,q):
    H=2*n+1; even=odd=prime=power=0.; s0=0.
    fs=segment(n)
    for i,f in enumerate(fs):
        l=n*n+1+i
        if gcd(l,q)>1:continue
        u=(l-n*n)/H;w=30*u*u*(1-u)**2
        a,b,c=folded(l,n,f,log)
        s0+=w*a
        if lambda_f(f)==1:even+=w*b
        else:odd+=w*b
        if len(f)==1:
            p,e=next(iter(f.items()))
            if e==1:prime+=w*log(p)
            else:power+=w*log(p)
    C=pi*pi/6*prod(1-1/p**2 for p in factor(q,primes(isqrt(q)+1)))
    return (even+odd)/H,even/H,odd/H,prime/H,power/H,(odd-prime-power)/H,s0/H,2*C,4*(C-1)


def phase_sum(n,beta,f,p,q,eta=0.5):
    # correlation on m with both pm and qm in [eta*n,n]
    lo=max(1,int(eta*n/p+0.999999999),int(eta*n/q+0.999999999));hi=min(n//p,n//q)
    return sum(cmath.exp(2j*pi*beta*n*n*(1/p-1/q)/m) for m in range(lo,hi+1))


class Tests(unittest.TestCase):
    def test_folded_exact(self):
        ell=lambda p:p%13+1;ps=primes(100)
        for n in range(2,80):
            for l in range(n*n+1,(n+1)**2):
                f=factor(l,ps);a,b,c=folded(l,n,f,ell)
                s=lambda_f(f)
                self.assertEqual((1+s)*a,0)
                self.assertEqual((1-s)*b,2*c)
                self.assertEqual(c,square_convolution(f,ell))
                for d,sgn,ld in divdata(f,ell):
                    self.assertNotEqual(d<=n,l//d<=n)

    def test_square_convolution_exact(self):
        ps=primes(100);ell=lambda p:p%7+1
        for l in range(2,3000):
            f=factor(l,ps);L=sum(e*ell(p) for p,e in f.items())
            full=sum(s*(L-ld) for d,s,ld in divdata(f,ell))
            direct=0
            for a in range(1,isqrt(l)+1):
                if l%(a*a):continue
                g=factor(l//(a*a),ps)
                if len(g)==1:direct+=ell(next(iter(g)))
            self.assertEqual(full,direct)

    def test_fixed_coprime_convolution(self):
        ps=primes(100)
        for q in (1,2,6,30,210):
            ds=[d for d in range(1,q+1) if q%d==0 and all(e==1 for e in factor(d,ps).values())]
            for l in range(1,501):
                actual=lambda_f(factor(l,ps))*int(gcd(l,q)==1)
                self.assertEqual(actual,sum(lambda_f(factor(l//d,ps)) for d in ds if l%d==0))

    def test_segment(self):
        for n in (2,10,32,100):
            ps=primes(n+1)
            self.assertEqual(segment(n),[factor(l,ps) for l in range(n*n+1,(n+1)**2)])

    def test_prime_and_semiprime(self):
        ell=lambda p:p%13+1;ps=primes(100)
        for l in range(2,3000):
            n=isqrt(l)
            if n*n==l:continue
            f=factor(l,ps);a,b,c=folded(l,n,f,ell)
            if len(f)==1 and next(iter(f.values()))==1:self.assertEqual(b,ell(next(iter(f))))
            if len(f)==2 and all(e==1 for e in f.values()):self.assertEqual(b,2*ell(min(f)))

    def test_square_representation_bound(self):
        for n in (10,50,150,500):
            H=2*n+1;Y=int(n**(2/3))
            for z in (2,3,5):
                count=sum(((n+1)**2-1)//(a*a)-n*n//(a*a) for a in range(z+1,n+1))
                self.assertLessEqual(count,Q(H,z)+Y+((n+1)**2)//(Y+1)**2)

    def test_coprime_euler_factor_exact(self):
        for q in (1,2,6,30,210):
            ps=list(factor(q,primes(isqrt(q)+1)))
            rho=prod((1-Q(1,p) for p in ps),start=Q(1))
            corr=prod((1+Q(1,p) for p in ps),start=Q(1))
            self.assertEqual(rho*corr,prod((1-Q(1,p*p) for p in ps),start=Q(1)))

    def test_parity_weighted_exact(self):
        ell=lambda p:p%5+1
        for n in (12,27,53):
            for q in (1,6,30):
                total=odd=even=square_sum=Q(0)
                for i,f in enumerate(segment(n)):
                    l=n*n+1+i
                    if gcd(l,q)>1:continue
                    _,b,c=folded(l,n,f,ell);w=weight(n,l)
                    total+=w*b;square_sum+=w*c
                    if lambda_f(f)==1:even+=w*b
                    else:odd+=w*b
                self.assertEqual(total,odd+even);self.assertEqual(odd,square_sum)


def report():
    print('n,Q,A/H,even/H,odd/H,prime/H,proper_prime_power/H,proper_square_convolution/H,A0/H,main_limit,proper_square_upper_limit')
    for n in (128,512,2048,8192,32768):
        for q in (1,30,210):
            print(n,q,*(f'{x:.9g}' for x in diagnostic(n,q)),sep=',')
    print('reciprocal phase correlation: n, abs correlation/sqrt(n); p=2,q=3,beta=1,eta=1/2')
    for n in (1024,4096,16384,65536):print(n,f'{abs(phase_sum(n,1,None,2,3))/n**0.5:.9g}',sep=',')


if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--test',action='store_true');args=a.parse_args()
    if args.test:unittest.main(argv=['test'],verbosity=2)
    else:report()
