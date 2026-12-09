"""Diagnostics for the spectral energy reduction; not a proof or a tail certificate."""
import math
import unittest
import argparse
import numpy as np
from scipy.integrate import quad


def parameters(n):
    return math.log(n*(n+1)), math.log1p(1/n)


def weighted(n, gammas):
    u,L=parameters(n)
    g=np.asarray(gammas,dtype=float)
    return np.sum(np.sinc(g*L/(2*np.pi))**2*np.exp(1j*g*u))


def high_via_endpoints(n,gammas):
    u,L=parameters(n)
    g=np.asarray(gammas,dtype=float)
    H=lambda t: np.sum(np.exp(1j*g*t)/g**2)
    return (2*H(u)-H(2*math.log(n))-H(2*math.log(n+1)))/L**2


def low_via_integral(n,gammas):
    u,L=parameters(n)
    g=np.asarray(gammas,dtype=float)
    f=lambda v: (1-abs(v))*np.sum(np.exp(1j*g*(u+L*v)))
    return complex(sum(quad(lambda v:f(v).real,a,b,epsabs=1e-11)[0] for a,b in [(-1,0),(0,1)]),
                   sum(quad(lambda v:f(v).imag,a,b,epsabs=1e-11)[0] for a,b in [(-1,0),(0,1)]))


def mangoldt(limit):
    p=np.ones(limit+1,dtype=bool);p[:2]=False
    for k in range(2,math.isqrt(limit)+1):
        if p[k]: p[k*k::k]=False
    vals=np.zeros(limit+1)
    for k in np.flatnonzero(p):
        r=int(k)
        while r<=limit:
            vals[r]=math.log(k);r*=int(k)
    return p,vals


def inferred(n,p,vals):
    u,L=parameters(n);a=n*n;b=(n+1)**2;c=n*(n+1)
    k=np.arange(a+1,b,dtype=float)
    w=n/np.sqrt(k)*np.maximum(0,1-np.abs(np.log(k/c))/L)
    S=float(np.dot(vals[a+1:b],w));P=float(np.dot(vals[a+1:b]*p[a+1:b],w))
    z=L/4;M=n*math.sqrt(c)*L*(math.sinh(z)/z)**2
    V=quad(lambda t: math.exp(-L*(t+1)/2)*(1-abs(t))*L/((c*math.exp(L*t))**2-1),-1,1,points=[0])[0]
    C=(M-V-S)/(2*n*L)
    return C,P


class Tests(unittest.TestCase):
    def test_low_identity(self):
        for n in (2,16,100):
            g=[14.134725,21.02204,25.010858,14.134725]
            self.assertAlmostEqual(abs(weighted(n,g)-low_via_integral(n,g)),0,places=9)

    def test_high_identity(self):
        for n in (2,16,100):
            g=[101.5,209.3,501.7,101.5]
            self.assertAlmostEqual(abs(weighted(n,g)-high_via_endpoints(n,g)),0,places=9)

    def test_log_windows_and_sample_spacing(self):
        for N in (8,64,512):
            for n in range(N,2*N-1):
                u,L=parameters(n);v,M=parameters(n+1)
                self.assertAlmostEqual(u+L,v-M,places=12)
                self.assertGreater(v-u,1/(2*N))
                self.assertGreater(2*math.log(n+1)-2*math.log(n),1/(2*N))
                self.assertGreaterEqual(L,1/(2*N))

    def test_gap_energy_on_artificial_data(self):
        # An empty interval in an artificial nonnegative sequence forces a large inferred C.
        p,v=mangoldt(101**2)
        for n in (8,32,100):
            vals=v.copy();vals[n*n+1:(n+1)**2]=0
            C,P=inferred(n,p,vals)
            self.assertEqual(P,0)
            self.assertGreater(C,n/3)


def report():
    p,v=mangoldt(1024**2)
    for N in (16,32,64,128,256,512):
        rows=np.array([inferred(n,p,v) for n in range(N,2*N)])
        C=rows[:,0];n=np.arange(N,2*N)
        print(f'N={N:3d} count={len(C)} energy={sum(C*C):.8f} max(C/n)={max(C/n):.8f} C>=n/3: {sum(C>=n/3)} true-prime gaps: {sum(rows[:,1]==0)}')
    print('C inferred from arithmetic under RH, not independently summed over zeros; finite data only.')


if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--test',action='store_true');args=a.parse_args()
    if args.test: unittest.main(argv=['test'],verbosity=2)
    else: report()
