"""Finite diagnostics for smoothed Vaughan decomposition. No RH or gap certification."""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
import math
import unittest
import numpy as np


def tables(N):
    spf=np.arange(N+1,dtype=np.int32)
    for p in range(2,math.isqrt(N)+1):
        if spf[p]==p:
            v=spf[p*p::p]; ix=np.arange(p*p,N+1,p,dtype=np.int32)
            v[v==ix]=p
    ps=np.flatnonzero(spf==np.arange(N+1));ps=ps[ps>=2]
    mu=np.ones(N+1,dtype=np.int8);mu[0]=0
    lam=np.zeros(N+1);lam[ps]=np.log(ps)
    for p0 in ps:
        p=int(p0);mu[p::p]*=-1
        if p*p<=N:
            mu[p*p::(p*p)]=0
            r=p*p
            while r<=N:lam[r]=math.log(p);r*=p
    return spf,mu,lam


def divisor_function(spf):
    @lru_cache(maxsize=None)
    def divisors(n):
        if n==1:return (1,)
        p=int(spf[n]);e=0
        while n%p==0:n//=p;e+=1
        return tuple(d*p**j for d in divisors(n) for j in range(e+1))
    return divisors


def parts(k,U,V,R,mu,lam,div,ell=math.log):
    ds=div(k)
    i1=sum(int(mu[d])*ell(k//d) for d in ds if d<=U)
    i2=sum(int(mu[d])*lam[m] for d in ds if d<=U for m in div(k//d) if m<=V)
    def alpha(m):return sum(lam[d] for d in div(m) if d>V)
    short=sum(int(mu[r])*alpha(k//r) for r in ds if U<r<=R)
    long=sum(int(mu[r])*alpha(k//r) for r in ds if r>max(U,R))
    return i1-i2,short,long


def weight(v,k=6):
    return math.factorial(2*k+1)//math.factorial(k)**2*(v*(1-v))**k if 0<v<1 else 0


def mass_log(n,k=6):
    x,h=n*n,2*n+1
    v,w=np.polynomial.legendre.leggauss(40);v=(v+1)/2
    return float(h*np.dot(w/2,[weight(t,k)*math.log(x+h*t) for t in v]))


def density(q):return Q(sum(math.gcd(j,q)==1 for j in range(q)),q)


def models(n,U,V,R,q,mu,lam):
    h=2*n+1;j=mass_log(n);rho=float(density(q))
    v=sum(lam[d]/d for d in range(1,V+1) if math.gcd(d,q)==1)
    def model(lo,hi):
        return rho*math.fsum(int(mu[d])/d*(j-h*math.log(d)-h*v)
                            for d in range(lo,hi+1) if math.gcd(d,q)==1)
    return model(1,U),model(U+1,R)


def diagnostics(n,U,V,R,q,mu,lam,div):
    a,b=n*n,(n+1)**2; h=b-a
    total=np.zeros(4)
    for k in range(a+1,b):
        if math.gcd(k,q)!=1:continue
        total+=weight((k-a)/h)*np.array((*parts(k,U,V,R,mu,lam,div),lam[k]))
    return total


def matching_model(n):
    a,h=n*n,2*n+1;ms=list(range((n+3)//4,n//3+1));ms=ms[:len(ms)//2*2]
    rows=[]
    for i,m in enumerate(ms):
        r=(2*a+h+m)//(2*m);sgn=1 if i%2==0 else -1
        rows.append((m,r,sgn))
    return rows


class Tests(unittest.TestCase):
    def test_vaughan_exact_integer_prime_weights(self):
        spf,mu,lam=tables(400);div=divisor_function(spf)
        integer_lam=[0 if not lam[k] else int(spf[k])%7+1 for k in range(401)]
        ell=lambda k:sum(integer_lam[d] for d in div(k))
        for U,V in ((1,1),(2,5),(7,3),(13,11)):
            for k in range(1,401):
                i,b,c=parts(k,U,V,U+5,mu,integer_lam,div,ell)
                self.assertEqual(i+b+c+(integer_lam[k] if k<=V else 0),integer_lam[k])

    def test_coprime_mobius_convolution(self):
        spf,mu,_=tables(500);div=divisor_function(spf)
        for q in (1,2,6,30,210):
            for n in range(1,501):
                def smooth(d):
                    while d>1 and math.gcd(d,q)>1:d//=math.gcd(d,q)
                    return d==1
                self.assertEqual(sum(int(mu[n//d]) for d in div(n) if smooth(d)),int(mu[n])*(math.gcd(n,q)==1))

    def test_rational_kernel_and_density(self):
        for k in range(2,9):
            norm=math.factorial(2*k+1)//math.factorial(k)**2
            self.assertEqual(norm*sum(Q((-1)**j*math.comb(k,j),k+j+1) for j in range(k+1)),1)
        for q in (1,2,6,30,210):
            self.assertEqual(density(q),math.prod(Q(p-1,p) for p in (2,3,5,7) if q%p==0))

    def test_smooth_partition_and_zero_mode(self):
        spf,mu,lam=tables(129**2);div=divisor_function(spf)
        for n in (16,32,64,128):
            for q in (1,6,30):
                U,V,R=7,3,11
                t=diagnostics(n,U,V,R,q,mu,lam,div)
                self.assertAlmostEqual(sum(t[:3]),t[3],places=8)
                J=mass_log(n);h=2*n+1;rho=float(density(q))
                direct=rho*(sum(int(mu[d])/d*(J-h*math.log(d)) for d in range(1,U+1) if math.gcd(d,q)==1)
                    -h*sum(int(mu[d])*lam[e]/(d*e) for d in range(1,U+1) for e in range(1,V+1) if math.gcd(d*e,q)==1))
                self.assertAlmostEqual(models(n,U,V,R,q,mu,lam)[0],direct,places=9)

    def test_matching_obstruction_exact(self):
        for n in (48,120,1000,2048):
            a,h=n*n,2*n+1;rows=matching_model(n)
            self.assertEqual(len({r for m,r,s in rows}),len(rows))
            run=0
            for m,r,s in sorted(rows,key=lambda x:x[1]):
                run+=s;self.assertLessEqual(abs(run),1)
                self.assertGreater(r,h)
                self.assertTrue(a<r*m<a+h)
                self.assertTrue(Q(2,5)<Q(r*m-a,h)<Q(3,5))
                self.assertFalse(a<r*(m+1)<a+h or a<r*(m-1)<a+h)
            self.assertEqual(run,0)
            val=sum(2*weight(Q(m*r-a,h)) for m,r,s in rows if s==1)
            self.assertGreater(val,Q(n,30))


def report():
    ns=(32,64,128,256,512,1024,2048)
    spf,mu,lam=tables((ns[-1]+1)**2);div=divisor_function(spf)
    print('n,U,V,R,q,TypeI/H,modelI/H,TypeII_small/H,modelSmall/H,TypeII_large/H,prime_mass/H')
    for n in ns:
        U,V,R=int(n**.6),int(n**.2),int(n**.7);h=2*n+1
        for q in (1,30):
            a,b,c,d=diagnostics(n,U,V,R,q,mu,lam,div)/h
            m1,m2=np.array(models(n,U,V,R,q,mu,lam))/h
            print(f'{n},{U},{V},{R},{q},{a:.8f},{m1:.8f},{b:.8f},{m2:.8f},{c:.8f},{d:.8f}')
    print('Finite floating-point data, toy cutoffs. No test of uniform asymptotics.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--test',action='store_true');a=p.parse_args()
    if a.test:unittest.main(argv=['test'],verbosity=2)
    else:report()
