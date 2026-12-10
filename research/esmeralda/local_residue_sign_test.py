"""Finite exact identities and diagnostics for stages 36--37 (not a proof of Legendre)."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, log, pi, prod
import argparse
import unittest


def factors(k):
    f = {}
    p = 2
    while p*p <= k:
        while k % p == 0:
            f[p] = f.get(p, 0) + 1
            k //= p
        p += 1 if p == 2 else 2
    if k > 1:
        f[k] = 1
    return f


def local_density(p, k, c):
    c %= p**k
    if c == 0:
        return F(1, p**(2*((k+1)//2)))
    a = 0
    while c % p == 0:
        c //= p
        a += 1
    return F(p+1, p**(k+1)) if a % 2 == 0 else F(0)


def density(q, c):
    return prod((local_density(p, k, c) for p, k in factors(q).items()), start=F(1))


def local_euler(p, k, c):
    a = 0
    while a < k and c % p**(a+1) == 0:
        a += 1
    t = F(sum((-1)**j for j in range(min(a+1, k))))
    if a == k:
        t += F((-1)**k, 1+F(1,p))
    return t*(1+F(1,p))/p**k


def progression(d, q, c):
    g = gcd(d, q)
    if c % g:
        return None
    h = q//g
    return (0 if h == 1 else (c//g)*pow(d//g, -1, h) % h, h)


def centered(logs, exps=None):
    if exps is None:
        exps = [1]*len(logs)
    L = sum(a*e for a,e in zip(logs,exps))
    return sum((-1)**sum(js)*max(0,L-2*sum(j*a for j,a in zip(js,logs)))
               for js in product(*(range(e+1) for e in exps)))


def four_formula(logs):
    a,b,c,d = sorted(logs)
    return -4*max(0,min(a,F(a+b+c+d,2)-d))


def six_formula(logs):
    L = sum(logs)
    return 2*L-sum(abs(L-2*sum(logs[i] for i in S))
                   for S in combinations(range(6),3) if 0 in S)


def primes(n):
    a = bytearray(b'\1')*(n+1); a[:2] = b'\0\0'
    for p in range(2,isqrt(n)+1):
        if a[p]: a[p*p::p] = b'\0'*((n-p*p)//p+1)
    return [p for p in range(2,n+1) if a[p]]


def segment(n):
    lo=n*n+1; hi=(n+1)**2
    rem=list(range(lo,hi)); fs=[{} for _ in rem]
    for p in primes(n+1):
        for k in range((lo+p-1)//p*p,hi,p):
            i=k-lo
            while rem[i]%p==0: fs[i][p]=fs[i].get(p,0)+1; rem[i]//=p
    for i,r in enumerate(rem):
        if r>1: fs[i][r]=1
    return fs


def report():
    print('n,A(0..11)/H for q=12; E210/H decomposed into squarefree Omega=2,4,6,>=8 and nonsquarefree')
    print('residue limits:',','.join(f'{pi*pi/3*float(density(12,c)):.8f}' for c in range(12)))
    for n in (512,2048,8192,32768,65536):
        H=2*n+1; res=[0.]*12; sectors=[0.]*5; c6=0; pos6=0.
        for i,f in enumerate(segment(n)):
            l=n*n+1+i; u=(i+1)/H; w=30*u*u*(1-u)**2
            a=centered([log(p) for p in f],list(f.values()))
            res[l%12]+=w*a/H
            k=sum(f.values())
            if gcd(l,210)>1 or k%2: continue
            if any(e>1 for e in f.values()): j=4
            elif k==2: j=0
            elif k==4: j=1
            elif k==6: j=2; c6+=1; pos6+=w*max(a,0)/H
            else: j=3
            sectors[j]+=w*a/H
        print(n,'res',','.join(f'{x:.8f}' for x in res))
        print(n,'sectors',','.join(f'{x:.8f}' for x in sectors),'total',f'{sum(sectors):.8f}', 'six_count',c6,'six_positive',f'{pos6:.8f}')
    ps=[11,13,17,19,23,29]; l=prod(ps)
    print('six example',l,isqrt(l),centered([log(p) for p in ps]),log(l))


class Tests(unittest.TestCase):
    def test_progression(self):
        for q in range(1,25):
            for d in range(1,40):
                for c in range(q):
                    r=progression(d,q,c)
                    self.assertEqual([m for m in range(q) if d*m%q==c],
                                     [] if r is None else [m for m in range(q) if m%r[1]==r[0]])

    def test_euler(self):
        for p,k in [(2,1),(2,2),(2,5),(3,3),(5,2),(7,2)]:
            for c in range(p**k): self.assertEqual(local_density(p,k,c),local_euler(p,k,c))

    def test_square_mixture(self):
        for p,k in [(2,4),(3,3),(5,2),(7,1)]:
            q=p**k; m=(k+1)//2; units=[u for u in range(q) if gcd(u,q)==1]
            mass=[F(0) for _ in range(q)]
            mass[0]=F(1,p**(2*m))
            for j in range(m):
                prob=(1-F(1,p*p))*F(1,p**(2*j))/len(units)
                for u in units: mass[p**(2*j)*u%q]+=prob
            self.assertEqual(mass,[local_density(p,k,c) for c in range(q)])

    def test_crt_and_units(self):
        for q in (1,2,4,12,30,36,210):
            self.assertEqual(sum(density(q,c) for c in range(q)),1)
            self.assertEqual(sum(density(q,c) for c in range(q) if gcd(c,q)==1),
                             prod((1-F(1,p*p) for p in factors(q)),start=F(1)))

    def test_four_sign(self):
        for a in combinations_with_replacement(range(1,13),4):
            self.assertEqual(centered(a),four_formula(a))
            self.assertLessEqual(centered(a),0)

    def test_six_sign(self):
        for a in combinations_with_replacement(range(11,14),6):
            self.assertEqual(centered(a),six_formula(a))
            self.assertGreaterEqual(centered(a),72)
        self.assertEqual(centered([1]*6),12)

    def test_large_prime_even(self):
        for exps in ((1,),(3,),(1,2),(1,1,1),(2,3),(1,1,3)):
            logs=list(range(2,2+len(exps))); big=sum(a*e for a,e in zip(logs,exps))+1
            odd=[i for i,e in enumerate(exps) if e%2]
            expected=(exps[odd[0]]+1)*logs[odd[0]] if len(odd)==1 else 0
            self.assertEqual(centered(logs+[big],list(exps)+[1]),expected)

    def test_segment(self):
        for n in (10,40,91):
            self.assertEqual(segment(n),[factors(l) for l in range(n*n+1,(n+1)**2)])

    def test_exact_real_six_example_geometry(self):
        ps=[11,13,17,19,23,29]; l=prod(ps); n=isqrt(l)
        self.assertLess(n*n,l); self.assertLess(l,(n+1)**2)
        self.assertEqual(gcd(l,210),1); self.assertLess(max(ps),n)
        self.assertGreater(centered([log(p) for p in ps]),log(l))


if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--test',action='store_true'); a=p.parse_args()
    if a.test: unittest.main(argv=['test'],verbosity=2)
    else: report()
