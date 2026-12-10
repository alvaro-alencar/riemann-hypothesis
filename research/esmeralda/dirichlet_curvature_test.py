"""Checks for the high-height Dirichlet reduction; not a proof of Legendre."""
import math
import unittest
import argparse
import numpy as np
from scipy.integrate import quad


def green(v,s):
    return 0.5*math.sinh(2*max(0.,s-abs(v)))


def phi(t,v,w):
    return math.exp(-abs(t-v)-abs(t-w))


def second(f,t,s):
    return 2*math.cosh(2*s)*f(t)-f(t-s)-f(t+s)


def pair_kernel(t,s,v,w):
    return second(lambda z:phi(z,v,w),t,s)


def kernel_green(t,s,v,w):
    a,b=sorted((v,w));lo=max(a,t-s);hi=min(b,t+s)
    integral=quad(lambda z:green(z-t,s),lo,hi,points=[t] if lo<t<hi else None)[0] if lo<hi else 0.
    return math.exp(a-b)*(4*integral+2*green(a-t,s)+2*green(b-t,s))


def H(d,U,T):
    return 2*(T*np.sinc(T*d/np.pi)-U*np.sinc(U*d/np.pi))


def pole(t,u):
    return np.exp((.5-1j*u)*t)*(1/(1.5-1j*u)+1/(.5+1j*u))


def mangoldt(limit):
    sieve=np.ones(limit+1,dtype=bool);sieve[:2]=False
    for p in range(2,math.isqrt(limit)+1):
        if sieve[p]: sieve[p*p::p]=False
    vals=np.zeros(limit+1)
    for p in np.flatnonzero(sieve):
        q=int(p)
        while q<=limit:
            vals[q]=math.log(p);q*=int(p)
    return vals


def report(n,vals):
    # beta=2, p=1/4; finite examples use U>=1.
    X=n*(n+1);t=math.log(X);T=n*math.log(n)**.25
    s=math.log(T)**-1.5;U=max(1.,n/math.log(n)**5)
    lo=t-s/2;hi=t+s/2
    k=np.arange(math.ceil(math.exp(lo)),math.floor(math.exp(hi))+1)
    a=vals[k]/np.sqrt(k)
    ids=np.floor((np.log(k)-lo)*2*T).astype(int)
    mass=np.bincount(ids,weights=a)
    offdiag=max(0.,float(mass@mass-a@a))
    # Ordered, distinct pairs in the same log-bin. Both endpoints in central half-window.
    lower=4*math.sinh(s)*math.exp(-1/(2*T))*(T-U)*math.cos(.5)*offdiag
    # Exact diagonal term for the raw high-height curvature (not divided by 2*pi).
    k=np.arange(math.ceil(X*math.exp(-s)),math.floor(X*math.exp(s))+1)
    d=np.maximum(0.,s-np.abs(np.log(k)-t))
    diag=float(4*(T-U)*np.dot(vals[k]**2/k,np.sinh(2*d)))
    return n,T,U,s,diag/(n*s),lower/(n*s),lower/(X*s*s)


class Tests(unittest.TestCase):
    def test_pole_integral(self):
        for t,u in ((0,1),(2,3),(4,7)):
            for part in (np.real,np.imag):
                f=lambda z:part(np.exp((.5-1j*u)*(t+z)-abs(z)))
                val=quad(f,-100,0,epsabs=1e-9)[0]+quad(f,0,100,epsabs=1e-9,limit=500)[0]
                self.assertAlmostEqual(val,part(pole(t,u)),places=7)

    def test_green_identity(self):
        for t in (0.,.7):
            for s in (.03,.4,1.):
                for v in (-2.,-.15,0.,.1,.8,2.):
                    for w in (-2.,-.1,0.,.2,.9,2.):
                        self.assertAlmostEqual(pair_kernel(t,s,v,w),kernel_green(t,s,v,w),places=11)
                        self.assertGreaterEqual(kernel_green(t,s,v,w),0.)

    def test_support_diagonal_straddlers(self):
        for s in (.1,.5,1.):
            self.assertAlmostEqual(pair_kernel(0,s,s+1,s+2),0,places=12)
            self.assertAlmostEqual(pair_kernel(0,s,-s-1,-s-2),0,places=12)
            self.assertAlmostEqual(pair_kernel(0,s,-s-1,s+1),4*math.sinh(s)**2*math.exp(-2*(s+1)),places=12)
            for v in (-2.,0.,.05,.3,2.):
                self.assertAlmostEqual(pair_kernel(0,s,v,v),4*green(v,s),places=12)

    def test_height_transform(self):
        for d in (0.,.01,.5,2.):
            self.assertAlmostEqual(float(H(d,3,14)),2*quad(lambda u:math.cos(u*d),3,14)[0],places=11)

    def test_pair_energy_curvature(self):
        v=np.array([-.8,-.15,0.,.3,1.1]);a=np.array([1.2,2.,-.4,3.,.7])
        U,T=2.,9.;t,s=.05,.3
        def energy(z):
            b=a*np.exp(-abs(z-v))
            return 2*quad(lambda u:abs(np.dot(b,np.exp(-1j*u*v)))**2,U,T,epsabs=1e-10)[0]
        val=sum(a[i]*a[j]*H(v[i]-v[j],U,T)*pair_kernel(t,s,v[i],v[j]) for i in range(len(v)) for j in range(len(v)))
        self.assertAlmostEqual(val,second(energy,t,s),places=9)

    def test_inner_bin_lower_bound(self):
        t,s,T,U=3.,.25,20.,2.
        for v in np.linspace(t-s/2,t+s/2,21):
            for w in np.linspace(t-s/2,t+s/2,21):
                if abs(v-w)<=1/(2*T):
                    lower=4*math.sinh(s)*math.exp(-1/(2*T))*(T-U)*math.cos(.5)
                    self.assertGreaterEqual(pair_kernel(t,s,v,w)*H(v-w,U,T)+1e-10,lower)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--test',action='store_true');a=p.parse_args()
    if a.test: unittest.main(argv=['test'],verbosity=2)
    else:
        ns=(32,64,128,256,512,1024)
        vals=mangoldt(math.ceil(ns[-1]*(ns[-1]+1)*math.exp(.1))+1)
        print('n,T,U,s,diag/(ns),near-pair lower/(ns),near-pair lower/(Xs^2)')
        for n in ns: print(','.join(f'{v:.9g}' for v in report(n,vals)))
        print('Finite raw Dirichlet terms only; no full off-diagonal sum or zeta certificate.')
