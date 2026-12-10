"""Exact finite Selberg identities and arithmetic diagnostics. No asymptotic certification."""
from fractions import Fraction as Q
from math import gcd, lcm, log, isqrt, prod
from itertools import product
import unittest


def primes(N):
    a=bytearray(b'\1')*(N+1); a[:2]=b'\0\0'
    for p in range(2,isqrt(N)+1):
        if a[p]: a[p*p::p]=b'\0'*((N-p*p)//p+1)
    return [p for p in range(2,N+1) if a[p]]


def factors_sf(n):
    out=[]
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            n//=p; out.append(p)
            if n%p==0:return None
    if n>1:out.append(n)
    return out


def g(d):
    return prod((Q(2*p-1,p*p) for p in factors_sf(d)),start=Q(1))


def h(d):
    return prod((Q(2*p-1,(p-1)**2) for p in factors_sf(d)),start=Q(1))


def weights(D):
    ds=[d for d in range(1,D+1) if factors_sf(d) is not None]
    G=sum((h(d) for d in ds),Q(0))
    lam={d:(-1)**len(factors_sf(d))*h(d)/g(d)*sum((h(m) for m in ds if m<=D//d and gcd(m,d)==1),Q(0))/G for d in ds}
    return lam,G


def C(lo,hi,A,B,q1,q2):
    return sum(hi//(a*q2)-lo//(a*q2) for a in range(A,B+1) if a%q1==0)


def Cdiv(lo,hi,A,B,d):
    ps=factors_sf(d)
    return sum((-1)**s.count(2)*C(lo,hi,A,B,prod(p for p,j in zip(ps,s) if j!=1),prod(p for p,j in zip(ps,s) if j!=0)) for s in product(range(3),repeat=len(ps)))


def root(C):
    lo,hi=.8,1.
    for _ in range(70):
        x=(lo+hi)/2
        if 1+log((2-x)/x)>C(x):hi=x
        else:lo=x
    return (lo+hi)/2


def diagnostic(n,theta_num=9,theta_den=10):
    # Exact cutoff p>n^(theta_num/theta_den); finite diagnostics only.
    ps=primes((n+1)**2); pset=set(ps); H=2*n+1; X=n*n
    A=next((p for p in ps if p<=n and p**theta_den>n**theta_num),n+1)
    cnt=0
    for p in ps:
        if p<A:continue
        if p>n:break
        cnt+=sum(q in pset for q in range(X//p+1,(X+H-1)//p+1))
    return A,cnt,cnt/(H/(2*log(n)))


class Tests(unittest.TestCase):
    def test_optimal_weights(self):
        for D in (2,3,8,16,30):
            w,G=weights(D)
            self.assertEqual(w[1],1)
            self.assertTrue(all(abs(v)<=1 for v in w.values()))
            self.assertEqual(sum(w[d]*w[e]*g(lcm(d,e)) for d in w for e in w),1/G)
            for r in w:
                y=sum(w[d]*g(d) for d in w if d%r==0)
                self.assertEqual(y,(-1)**len(factors_sf(r))*h(r)/G)

    def test_euler_local(self):
        for p in primes(100):
            x=h(p)
            a=(Q(1),x-Q(2,p),Q(1,p*p)-2*x/p,x/(p*p))
            self.assertEqual(sum(a),1)
            for k in range(8):
                self.assertEqual(sum(a[j]*Q(k-j+1,p**(k-j)) for j in range(min(k,3)+1)),(1,x)[k] if k<=1 else 0)

    def test_product_divisibility(self):
        for lo,hi,A,B in ((100,121,6,10),(10000,10201,60,100),(10027,10113,60,100)):
            for d in (1,2,6,15,30,42):
                actual=sum(1 for a in range(A,B+1) for b in range(lo//a+1,hi//a+1) if a*b%d==0)
                self.assertEqual(actual,Cdiv(lo,hi,A,B,d))
                ps=factors_sf(d)
                self.assertEqual(g(d),sum(Q((-1)**s.count(2),prod(p for p,j in zip(ps,s) if j!=1)*prod(p for p,j in zip(ps,s) if j!=0)) for s in product(range(3),repeat=len(ps))))

    def test_pointwise_sieve_majorant(self):
        for D in (3,8,15,30):
            w,_=weights(D); P=prod(primes(D))
            for k in range(1,400):
                v=sum(t for d,t in w.items() if k%d==0)
                self.assertGreaterEqual(v*v,int(gcd(k,P)==1))

    def test_exponent_budgets(self):
        for eta in (Q(1,1000),Q(1,100),Q(1,20)):
            d=Q(1,4)-eta
            for theta in (Q(2,3),Q(9,10),Q(99,100)):
                for x in (Q(2,3)+4*d/3,Q(1,2)+2*d,4*d,1-theta+2*d):
                    self.assertLess(x,1)

    def test_threshold(self):
        C=lambda t:64*(1-t)
        t=root(C)
        self.assertTrue(.983<t<.985)
        self.assertGreater(1+log((2-.99)/.99)-C(.99),.37)


if __name__=='__main__':
    import sys
    if '--test' in sys.argv:unittest.main(argv=['test'],verbosity=2)
    else:
        for D in (10,30,100,300,1000):
            G=sum((h(d) for d in range(1,D+1) if factors_sf(d) is not None),Q(0))
            print('G',D,float(G),float(G)/(.5*log(D)**2))
        for t in (.95,.98,.985,.99,.995):
            print('theta',t,'our bound',64*(1-t),'Buchstab',1+log((2-t)/t),'Ross announced',8/3*log((2-t)/(5*t-4)))
        print('our threshold',root(lambda t:64*(1-t)))
        print('Ross announced threshold',root(lambda t:8/3*log((2-t)/(5*t-4))))
        for n in (64,128,256,512,1024):print('finite',n,*diagnostic(n))
