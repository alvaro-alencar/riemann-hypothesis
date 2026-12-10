"""Localized Selberg energy and sparse-deletion diagnostics (not a proof)."""
import math
import unittest
import numpy as np


def overlap(a, y, h, p, q):
    return max(0, min(a+y, p, q)-max(a, p-h, q-h))


def pair_energy(a, y, h, weights):
    # Exact integer/rational arithmetic if the supplied weights are exact.
    items = [(p, w) for p, w in weights.items() if a < p < a+y+h]
    s1 = sum(w*overlap(a,y,h,p,p) for p,w in items)
    s2 = sum(w*v*overlap(a,y,h,p,q) for p,w in items for q,v in items)
    return y*h*h-2*h*s1+s2


def discrete_energy(a, y, h, weights):
    return sum((sum(w for p,w in weights.items() if t<p<=t+h)-h)**2
               for t in range(a,a+y))


def prime_weights(limit):
    sieve = np.ones(limit+1, dtype=bool)
    sieve[:2] = False
    for p in range(2, math.isqrt(limit)+1):
        if sieve[p]:
            sieve[p*p::p] = False
    weights = np.zeros(limit+1)
    weights[sieve] = np.log(np.flatnonzero(sieve))
    return weights


def diagnostics(n, prefix):
    a = n*n
    h, y = n+1, n
    t = np.arange(a,a+y)
    errors = prefix[t+h]-prefix[t]-h
    local = float(errors@errors)
    return local/(y*h*h), int(np.count_nonzero(np.diff(prefix[a:(n+1)**2])))


def deletion(n, weights):
    a,b = n*n,(n+1)**2
    h,y = n+1,n
    X = a+y
    before = np.cumsum(weights[:b+1])
    removed = weights[:b+1].copy()
    removed[:a+1] = 0
    removed[b:] = 0
    mass = float(removed.sum())
    rem = np.cumsum(removed)
    t = np.arange(1,X)
    e = before[t+h]-before[t]-h
    d = rem[t+h]-rem[t]
    j0, j1 = float(e@e),float((e-d)@(e-d))
    diff_energy = float(d@d)
    assert diff_energy <= h*mass**2*(1+1e-12)
    local_after,_ = diagnostics(n,before-rem)
    return local_after, mass, j0, j1, diff_energy/(h*X)


class Tests(unittest.TestCase):
    def test_overlap(self):
        for p in range(1,15):
            for q in range(1,15):
                self.assertEqual(overlap(2,5,4,p,q),sum(t<p<=t+4 and t<q<=t+4 for t in range(2,7)))

    def test_pair_formula(self):
        weights={k:(k*k+3*k)%11 for k in range(1,80)}
        for a,y,h in ((3,7,9),(11,4,13),(12,14,3)):
            self.assertEqual(pair_energy(a,y,h,weights),discrete_energy(a,y,h,weights))

    def test_gap_witness_and_optimum(self):
        for n in range(2,30):
            a,b=n*n,(n+1)**2
            weights={k:1 for k in range(a-5,b+6) if not a<k<b}
            for h in (1,n,n+1,2*n):
                y=b-a-h
                self.assertEqual(discrete_energy(a,y,h,weights),y*h*h)
            self.assertEqual(max(h*(b-a-h) for h in range(1,b-a)),n*(n+1))

    def test_deletion_bound(self):
        removed={2:3,5:7,11:2,20:4}
        for h in range(1,20):
            actual=sum(sum(w for p,w in removed.items() if t<p<=t+h)**2 for t in range(-h,21))
            self.assertLessEqual(actual,h*sum(removed.values())**2)

    def test_mask_primes(self):
        weights=prime_weights(129**2)
        for n in (8,16,32,64,128):
            local,mass,j0,j1,budget=deletion(n,weights)
            self.assertAlmostEqual(local,1,places=10)
            self.assertGreater(mass,0)
            self.assertGreaterEqual(budget,0)
            self.assertLessEqual(abs(math.sqrt(j1)-math.sqrt(j0)),math.sqrt(n+1)*mass+1e-9)


def report():
    weights=prime_weights(2048**2)
    prefix=np.cumsum(weights)
    rows=[(n,*diagnostics(n,prefix)) for n in range(16,2048)]
    print('n=16..2047:',len(rows),'windows; prime gaps:',sum(p==0 for n,r,p in rows))
    for N in (16,32,64,128,256,512,1024):
        subset=[(r,n) for n,r,p in rows if N<=n<2*N]
        r,n=max(subset)
        print(f'block {N}: max local energy/gap threshold={r:.9f} at n={n}')
    print('n,local ratio after deletion,removed mass,global J before,global J after,perturbation L2^2/(hX)')
    for n in (64,128,256,512,1024):
        print(n,','.join(f'{v:.9g}' for v in deletion(n,weights)),sep=',')


if __name__=='__main__':
    import sys
    if '--test' in sys.argv:
        unittest.main(argv=['test'],verbosity=2)
    else:
        report()
