"""Exact finite identities and illustrative rough Vaughan residuals (not a proof)."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, gcd, isqrt, log, prod
import argparse
import unittest


def primes(N):
    a=bytearray(b'\x01')*(N+1); a[:2]=b'\x00\x00'
    for p in range(2,isqrt(N)+1):
        if a[p]: a[p*p::p]=b'\x00'*((N-p*p)//p+1)
    return [i for i in range(2,N+1) if a[i]]


def factor(k,ps):
    out={}
    for p in ps:
        if p*p>k: break
        while k%p==0: out[p]=out.get(p,0)+1;k//=p
    if k>1: out[k]=1
    return out


def divisors(f):
    return [prod(p**j for p,j in zip(f,ex)) for ex in product(*(range(e+1) for e in f.values()))]


def sfdivs(f):
    return [(prod(s),(-1)**len(s)) for j in range(len(f)+1) for s in combinations(f,j)]


def tau(k,ps): return prod(e+1 for e in factor(k,ps).values())


def alpha(f,V,ell):
    return sum(ell(p) for p,e in f.items() for j in range(1,e+1) if p**j>V)


def residual(f,R,V,ell):
    return sum(s*alpha({p:e-(d%p==0) for p,e in f.items()},V,ell)
               for d,s in sfdivs(f) if d>R)


def density(d,ps): return prod(Q(2*p-1,p*p) for p in factor(d,ps))


def pair_count(X,H,A,B,q1,q2):
    return sum((X+H)//(a*q2)-X//(a*q2) for a in range(A,B+1) if a%q1==0)


def expand_pair_divisibility(d,ps):
    pf=list(factor(d,ps))
    for choices in product((0,1,2),repeat=len(pf)):
        yield (prod(p for p,j in zip(pf,choices) if j!=1),
               prod(p for p,j in zip(pf,choices) if j!=0),
               (-1)**choices.count(2))


def weight(v,k=6):
    return factorial(2*k+1)//factorial(k)**2*(v*(1-v))**k if 0<v<1 else 0


class Tests(unittest.TestCase):
    def test_divisor_dilation(self):
        ps=primes(400)
        for d in (1,2,3,6,30,210):
            f=factor(d,ps)
            for m in range(1,180):
                self.assertEqual(tau(d*m,ps),sum(s*2**(len(f)-len(factor(e,ps)))*tau(m//e,ps)
                                                for e,s in sfdivs(f) if m%e==0))

    def test_centered_sieve_derivative_exact(self):
        ps=[2,3,5,7];g={p:Q(2*p-1,p*p) for p in ps}
        states=[(s,prod(g[p] if p in s else 1-g[p] for p in ps))
                for j in range(5) for s in combinations(ps,j)]
        # Nonnegative test polynomials, including negative coefficients and covariance.
        polys=[{p*q:1 for p,q in combinations(ps,2)}, {1:1,2:-1},
               {prod(s):(-1)**len(s) for j in range(2,5) for s in combinations(ps,j)}]
        for coeff in polys:
            F=lambda s:sum(c for d,c in coeff.items() if prod(s)%d==0)
            self.assertTrue(all(F(s)>=0 for s,_ in states))
            S=sum(prob*F(s) for s,prob in states)
            self.assertEqual(S,sum(c*density(d,ps) for d,c in coeff.items()))
            h=Q(0);lower=Q(0)
            for p in ps:
                v=sum(c*density(d,ps) for d,c in coeff.items() if d%p==0)
                moment=sum(prob*F(s) for s,prob in states if p in s)
                self.assertEqual((1-g[p])*v,moment-g[p]*S)
                a=Q(p*(2*p-2),2*p-1)  # integer p substitutes for log(p)
                h+=a*v;lower-=a*g[p]*S/(1-g[p])
            self.assertGreaterEqual(h,lower)

    def test_signed_multiples_from_coprimality(self):
        ps=primes(50);w={j:Q((j*j+3*j)%17-8,5) for j in range(1,300)}
        for d in (2,3,6,30,42,210):
            expected=sum(v for j,v in w.items() if j%d==0)
            got=sum(s*sum(v for j,v in w.items() if gcd(j,e)==1) for e,s in sfdivs(factor(d,ps)))
            self.assertEqual(expected,got)

    def test_pair_sieve_expansion(self):
        ps=primes(50);X,H,A,B=10000,201,50,101
        for d in (1,2,3,6,30,42,210):
            actual=sum(1 for a in range(A,B+1) for b in range(X//a+1,(X+H)//a+1) if a*b%d==0)
            self.assertEqual(actual,sum(s*pair_count(X,H,A,B,q1,q2) for q1,q2,s in expand_pair_divisibility(d,ps)))
            self.assertEqual(density(d,ps),sum(Q(s,q1*q2) for q1,q2,s in expand_pair_divisibility(d,ps)))

    def test_square_divisor_bound(self):
        for n in (20,70,200,1000):
            X,H=n*n,2*n+1;Y=int(n**(2/3))
            for z in (3,5,11):
                count=sum((X+H-1)//(d*d)-X//(d*d) for d in range(z,Y+1))
                large=sum((X+H-1)//(d*d)-X//(d*d) for d in range(max(z,Y+1),n+1))
                self.assertLessEqual(count+large,Q(H,z-1)+Y+(X+H)//(Y+1)**2)

    def test_large_prime_cancellation_exact(self):
        ps=primes(1000);ell=lambda p:p%7+1
        for R in (8,20,40):
            p=next(p for p in ps if p>R)
            for l in range(1,R+1):
                for V in (2,5,7):
                    f=factor(l,ps);f[p]=1
                    fl=factor(l,ps)
                    target=-ell(next(iter(fl))) if len(fl)==1 and l>V else 0
                    self.assertEqual(residual(f,R,V,ell),target)


def report():
    print('Illustrative cutoffs R=floor(n^.7), V=floor(n^.2), z=7, strip exponent .08; not theorem parameters.')
    print('n,S/H,B/H,Brough/H,strip_absolute/H,rough_nonsquarefree,large_prime_composite_zero')
    for n in (128,256,512,1024,2048,4096):
        X,H=n*n,2*n+1;ps=primes(n+1);R=int(n**.7);V=int(n**.2)
        S=B=Br=strip=0.;sq=large=0
        for k in range(X+1,X+H):
            f=factor(k,ps);W=weight((k-X)/H)
            if len(f)==1:S+=W*log(next(iter(f)))
            b=residual(f,R,V,log);B+=W*b
            if min(f)<=7:continue
            Br+=W*b
            if max(f.values())>1:sq+=1
            p=max(f);l=k//p
            if p>R and f[p]==1 and l<=R and len(factor(l,ps))>=2:
                assert abs(b)<1e-10;large+=1
            for r,s in sfdivs(f):
                if r>R and n**.92<=r<=n**1.08:
                    strip+=W*alpha({p:e-(r%p==0) for p,e in f.items()},V,log)
        print(f'{n},{S/H:.8f},{B/H:.8f},{Br/H:.8f},{strip/H:.8f},{sq},{large}')


if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--test',action='store_true');args=a.parse_args()
    if args.test:unittest.main(argv=['test'],verbosity=2)
    else:report()
