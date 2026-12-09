"""Finite spectral diagnostics, not a proof. Requires mpmath.
python log_spectral_test.py --test
python log_spectral_test.py --zeros 80 --max-n 30
"""
import argparse
import math
import unittest
import mpmath as mp


def params(n):
    assert n >= 2
    return n*n, (n+1)**2, n*(n+1), math.log1p(1/n)


def kernel(n, t):
    a,b,c,L=params(n)
    if not a<t<b:
        return 0.0
    return math.sqrt(a/t)*max(0.0,1-abs(math.log(t/c))/L)


def mellin(n,s):
    c=n*(n+1)
    L=mp.log(mp.mpf(n+1)/n)
    z=(mp.mpc(s)-mp.mpf('0.5'))*L/2
    H=1 if z==0 else (mp.sinh(z)/z)**2
    return n*mp.power(c,mp.mpc(s)-mp.mpf('0.5'))*L*H


def main_term(n):
    _,_,c,L=params(n)
    z=L/4
    return n*math.sqrt(c)*L*(math.sinh(z)/z)**2


def sinc2(z):
    return 1.0 if z==0 else (math.sin(z)/z)**2


def spectral_sum(n,gammas):
    _,_,c,L=params(n)
    return math.fsum(sinc2(L*g/2)*math.cos(g*math.log(c)) for g in gammas)


def trivial_term(n):
    _,_,c,_=params(n)
    L=mp.log(mp.mpf(n+1)/n)
    return float(mp.quad(lambda v: mp.exp(-L*(v+1)/2)*(1-abs(v))*L /
                   ((mp.mpf(c)*mp.exp(L*v))**2-1),[-1,0,1]))


def power_budget(n):
    _,b,_,_=params(n)
    return math.log(b)*math.fsum(1/k for k in range(3,(b-1).bit_length()))


def mangoldt(limit):
    sieve=bytearray(b'\x01')*(limit+1)
    sieve[:2]=b'\x00\x00'
    for p in range(2,math.isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p]=b'\x00'*((limit-p*p)//p+1)
    vals=[0.0]*(limit+1)
    for p in range(2,limit+1):
        if sieve[p]:
            k=p
            while k<=limit:
                vals[k]=math.log(p)
                k*=p
    return sieve,vals


def diagnostics(n,sieve,vals,gammas):
    a,b,c,L=params(n)
    M=main_term(n); V=trivial_term(n)
    S=math.fsum(vals[k]*kernel(n,k) for k in range(a+1,b))
    P=math.fsum(vals[k]*kernel(n,k) for k in range(a+1,b) if sieve[k])
    C=spectral_sum(n,gammas)
    inferred=(M-V-S)/(2*n*L) # assumes RH; inferred from arithmetic, not independent
    threshold=(M-V-power_budget(n))/(2*n*L)
    return dict(n=n,main=M,arithmetic=S,prime_weight=P,finite_sum=C,
                inferred_sum=inferred,threshold=threshold,residual=abs(C-inferred))


class Tests(unittest.TestCase):
    def test_support(self):
        for n in (2,5,10,30):
            a,b,c,L=params(n)
            for t in range(a-1,b+2):
                w=kernel(n,t)
                self.assertTrue(0<=w<=1)
                self.assertEqual(w>0,a<t<b)

    def test_mellin_quadrature(self):
        with mp.workdps(35):
            for n in (2,10,30):
                a,b,c,L=params(n)
                L=mp.log(mp.mpf(n+1)/n)
                for s in (1,mp.mpc('0.5','14.134725'),mp.mpc('0.7','42'),-2):
                    F=mp.quad(lambda v: n*mp.power(c,s-mp.mpf('0.5'))*L*
                         (1-abs(v))*mp.exp((s-mp.mpf('0.5'))*L*v),[-1,0,1])
                    self.assertLess(abs(F-mellin(n,s)),mp.mpf('1e-25')*max(1,abs(F)))

    def test_phase_and_main(self):
        for n in (2,10,100):
            a,b,c,L=params(n)
            self.assertAlmostEqual(main_term(n),float(mp.re(mellin(n,1))),places=10)
            for g in (14.134725,21.02204,200):
                self.assertAlmostEqual(float(mp.re(mellin(n,mp.mpc(.5,g)))),
                    n*L*spectral_sum(n,[g]),places=10)
        self.assertLess(abs(main_term(10000)/10000-1),1e-7)

    def test_prime_power_and_trivial_terms(self):
        sieve,vals=mangoldt(101**2)
        for n in range(2,101):
            a,b,c,L=params(n)
            proper=math.fsum(vals[k]*kernel(n,k) for k in range(a+1,b) if not sieve[k])
            self.assertLessEqual(proper,power_budget(n)+1e-12)
        for n in (2,10,30):
            a,b,c,L=params(n)
            V=trivial_term(n)
            self.assertTrue(0<V<=(b-a)/(a*(a*a-1)))
            self.assertAlmostEqual(V,float(mp.re(sum(mellin(n,-2*k) for k in range(1,20)))),places=12)


def run(max_n,zeros):
    mp.mp.dps=25
    gammas=[float(mp.zetazero(j).imag) for j in range(1,zeros+1)]
    sieve,vals=mangoldt((max_n+1)**2)
    rows=[diagnostics(n,sieve,vals,gammas) for n in range(2,max_n+1)]
    print(f'n=2..{max_n}; {len(rows)} windows; {zeros} supplied line zeros; last gamma={gammas[-1]:.6f}')
    for n in sorted(set([2,min(5,max_n),min(10,max_n),min(20,max_n),max_n])):
        r=rows[n-2]
        print('n={n:3d} M={main:.6f} S={arithmetic:.6f} C_T={finite_sum:.6f} C_inferred={inferred_sum:.6f} threshold={threshold:.6f} residual={residual:.6f}'.format(**r))
    print('max abs residual:',f'{max(r["residual"] for r in rows):.6f}')
    print('positive true-prime weight:',sum(r['prime_weight']>0 for r in rows),'/',len(rows))
    print('No tail certificate; inferred C assumes RH and uses the arithmetic sum.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--test',action='store_true')
    parser.add_argument('--zeros',type=int,default=80)
    parser.add_argument('--max-n',type=int,default=30)
    args=parser.parse_args()
    if args.test:
        unittest.main(argv=['test'],verbosity=2)
    else:
        if not 2<=args.max_n<=1000 or not 1<=args.zeros<=500:
            parser.error('use 2<=max-n<=1000 and 1<=zeros<=500')
        run(args.max_n,args.zeros)
