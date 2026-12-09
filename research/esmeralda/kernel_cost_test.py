"""Numerical comparison of fixed-shape Fourier costs (not a proof).
Uses NumPy and SciPy. Run: python kernel_cost_test.py --test or --report.
Coefficients G12: O'Neill et al., 24 Nov 2026, Sec. 4.2, p.13.
https://charlesponeill.com/maths-releases/legendre/legendre.pdf
"""
import argparse
import math
import unittest
import numpy as np
from scipy.integrate import quad, simpson

W = np.array([462994,232962,17574,-31174,472,7016,-1460,-974,377,-20,3,-11], dtype=float)/1e6
K = 2.0
ODD = 2*np.arange(len(W))+1


def g12(s):
    s=np.asarray(s,dtype=float)
    return np.where(abs(s)<=K,np.sum(W*np.cos(np.pi*s[...,None]*ODD/(2*K)),axis=-1),0.)


def f12(y):
    # Integral of cos times exponential, in a form with no removable poles.
    z=2*K*np.asarray(y,dtype=float)[...,None]
    return K*np.sum(W*(np.sinc(z+ODD/2)+np.sinc(z-ODD/2)),axis=-1)


def triangle(s):
    return np.maximum(0.,1-abs(np.asarray(s,dtype=float)))


def ftriangle(y):
    return np.sinc(y)**2


def cost_estimate(F,T=16,step=1/4000):
    # A numerical estimate of the integral on [-T,T], not directed rounding.
    y=np.linspace(0,T,round(T/step)+1)
    return float(2*simpson(abs(F(y)),x=y))


def g12_tail_bound(T=16):
    # Analytic estimate from expanding the rational transform, paper p.14.
    assert 8*T>max(ODD)
    l0=1-(max(ODD)/(8*T))**2
    signed=abs(sum((-1.)**np.arange(len(W))*ODD*W))
    c2=signed/(8*math.pi)
    c4=sum(ODD**3*abs(W))/(512*math.pi*l0)
    return 2*(c2/T+c4/(3*T**3))


def scale(n,alpha):
    # Geometric centre and half log-width for consecutive alpha-th powers.
    D=alpha/2*math.log1p(1/n)
    P=D*math.exp(alpha/4*(math.log(n)+math.log(n+1)))
    return D,P


class Tests(unittest.TestCase):
    def test_transform_against_quadrature(self):
        for G,F,S in [(g12,f12,2),(triangle,ftriangle,1)]:
            for y in (0,.025,.125,.375,1.,2.875,4.2):
                q=2*quad(lambda s:float(G(s))*math.cos(2*math.pi*y*s),0,S,epsabs=1e-12)[0]
                self.assertAlmostEqual(q,float(F(y)),places=11)

    def test_removable_poles(self):
        for k,w in zip(ODD,W):
            self.assertAlmostEqual(float(f12(k/(4*K))),K*w,places=12)

    def test_cost_and_rescaling(self):
        norm=cost_estimate(f12)
        bound=g12_tail_bound()
        self.assertTrue(.7657<norm<.765870)
        self.assertTrue(bound<4.1e-6)
        # F_new(y)=F12(y/2) when G_new(s)=2 G12(2s).
        rescaled=cost_estimate(lambda y:f12(y/2),T=32)
        self.assertAlmostEqual(rescaled,2*norm,places=8)
        self.assertTrue(rescaled/float(f12(0))>1.5)

    def test_asymptotic_scale(self):
        n=10**10
        D,P=scale(n,2)
        self.assertAlmostEqual(P,1.,places=10)
        _,P2=scale(n,2.2)
        self.assertAlmostEqual(P2/(1.1*n**.1),1.,places=10)
        self.assertGreater(math.log(1/D),P)


def report():
    norm=cost_estimate(f12)
    mass=float(f12(0));tail=g12_tail_bound()
    print(f'G12 F(0)={mass:.12f}; abs Fourier integral [-16,16]={norm:.12f}')
    print(f'Analytic two-sided tail upper bound (floating evaluation)={tail:.12g}')
    print(f'G12 leading ratio approx={norm/mass:.9f}; shrunk to support [-1,1] ratio approx={2*norm/mass:.9f}')
    print(f'G12 G(0)={float(g12(0)):.6f}; max sampled on shoulders={float(max(g12(np.linspace(1,2,4001)))):.9f}')
    print('Triangle: F(0)=1, L1(F)=1 (exact), log moment=1-gamma-log(2*pi)')
    print('n,D*sqrt(a) alpha=2,D*sqrt(a) alpha=2.2,log(1/D) alpha=2')
    for n in (10**3,10**6,10**10,10**14,10**20):
        D,P=scale(n,2);_,P2=scale(n,2.2)
        print(f'{n},{P:.9f},{P2:.9f},{math.log(1/D):.9f}')
    print('Quadrature is diagnostic, not an independent certified proof of Lemma 19.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--test',action='store_true');p.add_argument('--report',action='store_true');a=p.parse_args()
    if a.test: unittest.main(argv=['test'],verbosity=2)
    else: report()
