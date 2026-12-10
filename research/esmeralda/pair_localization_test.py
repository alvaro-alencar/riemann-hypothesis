"""Finite diagnostics for the three-cut Montgomery identity (not a proof of RH/Legendre)."""
import argparse
import math
import unittest
import numpy as np
from scipy.integrate import quad


def spectral(t, gammas):
    return np.sum(np.exp(1j*np.asarray(gammas)*t))


def correlation(t, gammas):
    g=np.asarray(gammas, dtype=float)
    d=g[:,None]-g[None,:]
    return float(np.sum(4*np.cos(t*d)/(4+d*d)))


def combined_kernel(v,s):
    return 2*math.cosh(2*s)*math.exp(-2*abs(v))-math.exp(-2*abs(v-s))-math.exp(-2*abs(v+s))


def local_kernel(v,s):
    return 2*math.sinh(2*max(0.,s-abs(v)))


def three_cuts(t,s,gammas):
    f=correlation(t,gammas)
    return (2*f-correlation(t-s,gammas)-correlation(t+s,gammas))+4*math.sinh(s)**2*f


def local_integral(t,s,gammas):
    return quad(lambda v: local_kernel(v,s)*abs(spectral(t+v,gammas))**2,-s,s,points=[0],epsabs=1e-10,limit=300)[0]


def local_energy(t,L,gammas):
    return quad(lambda v: abs(spectral(t+v,gammas))**2,-L,L,epsabs=1e-10,limit=300)[0]


def polynomial_kernel(k,v):
    c=math.exp(math.lgamma(k+1.5)-math.lgamma(k+1)-0.5*math.log(math.pi))
    return c*max(0.,1-v*v)**k if abs(v)<=1 else 0.


def parameters(n,beta):
    assert n>1 and beta>1
    p=(beta-1)/4
    k=2+math.ceil(1/p)
    T=n*math.log(n)**p
    L=math.log1p(1/n)
    s=math.log(T)**(-(beta+1)/2)
    return T,L,s,k,p


class Tests(unittest.TestCase):
    def test_kernel_identity_and_support(self):
        for s in (.02,.3,1.):
            for v in np.linspace(-2,2,161):
                self.assertAlmostEqual(combined_kernel(v,s),local_kernel(v,s),places=12)
                self.assertGreaterEqual(local_kernel(v,s),0)

    def test_lorentzian_fourier_transform(self):
        for d in (0,1.2,4.5,10):
            q=2*quad(lambda v:math.exp(-2*v)*math.cos(d*v),0,20,epsabs=1e-11)[0]
            self.assertAlmostEqual(q,4/(4+d*d),places=10)

    def test_three_cut_and_local_bound(self):
        g=np.array([-25.010858,-21.02204,-14.134725,14.134725,21.02204,25.010858,25.010858])
        for t in (0.,1.2,6.5):
            for s in (.05,.2,.7):
                d=three_cuts(t,s,g); q=local_integral(t,s,g)
                self.assertAlmostEqual(d,q,places=9)
                L=s/2
                self.assertLessEqual(local_energy(t,L,g),d/(2*math.sinh(2*(s-L)))+1e-9)

    def test_normalized_polynomial_and_weighted_cauchy(self):
        g=np.array([-4.,-2.,2.,4.,8.])
        t,L=3.,.15
        for k in (2,4,6,12):
            w=lambda v: polynomial_kernel(k,v)
            self.assertAlmostEqual(quad(w,-1,1)[0],1.,places=12)
            a=quad(lambda v:w(v)*spectral(t+L*v,g).real,-1,1)[0]
            b=quad(lambda v:w(v)*spectral(t+L*v,g).imag,-1,1)[0]
            norm2=quad(lambda v:w(v)**2,-1,1)[0]
            self.assertLessEqual(a*a+b*b,norm2/L*local_energy(t,L,g)+1e-10)

    def test_logarithmic_exponents(self):
        for beta in (1.1,1.5,2.,3.,5.):
            T,L,s,k,p=parameters(10**8,beta)
            self.assertGreater(s,2*L)
            self.assertLessEqual(1-p*(k-1),-p+1e-12)
            self.assertAlmostEqual((p+(1-beta)/2)/2,-p/2)


def report(count):
    import mpmath as mp
    mp.mp.dps=25
    positive=np.array([float(mp.zetazero(i).imag) for i in range(1,count+1)])
    g=np.r_[-positive,positive]
    print(f'{count} supplied positive ordinates + conjugates; height {positive[-1]:.9f}; finite diagnostic only')
    print('n,s,three_cut,integral,abs_residual,energy_on_half_width,bound')
    for n in (16,32,64,128):
        t=math.log(n*(n+1));L=math.log1p(1/n);s=4*L
        d=three_cuts(t,s,g);q=local_integral(t,s,g)
        energy=local_energy(t,L,g);bound=d/(2*math.sinh(2*(s-L)))
        print(f'{n},{s:.9f},{d:.9f},{q:.9f},{abs(d-q):.3g},{energy:.9f},{bound:.9f}')
    print('The finite sums neither certify the full tail nor test the conjectural uniform error.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--test',action='store_true');p.add_argument('--zeros',type=int,default=24)
    a=p.parse_args()
    if a.test: unittest.main(argv=['test'],verbosity=2)
    else: report(a.zeros)
