"""Exact finite identities and diagnostics for square-window bilinear estimates.
No numerical test of RH or of an asymptotic theorem.
"""
from fractions import Fraction as Q
from math import isqrt, log, exp, sqrt, ceil, prod
import argparse
import unittest
import numpy as np


def prime_flags(limit):
    f=np.ones(limit+1,dtype=bool); f[:2]=False
    for p in range(2,isqrt(limit)+1):
        if f[p]: f[p*p::p]=False
    return f


def tables(limit):
    f=prime_flags(limit); ps=np.flatnonzero(f)
    spf=np.arange(limit+1,dtype=np.int32)
    lam=np.ones(limit+1,dtype=np.int8); lam[0]=0
    Mang=np.zeros(limit+1)
    for p0 in ps:
        p=int(p0); q=p
        if p*p<=limit:
            v=spf[p*p::p]; idx=np.arange(p*p,limit+1,p,dtype=np.int32)
            np.copyto(v,p,where=v==idx)
        while q<=limit:
            lam[q::q]*=-1; Mang[q]=log(p); q*=p
    return f,spf,lam,Mang


def dyadic_cover(lo,hi,D):
    # inclusive integer interval in [1,D], dyadic blocks of 1-based indices
    assert 1<=lo<=hi<=D
    out=[]; x=lo-1
    while x<hi:
        length=1
        while x%(2*length)==0 and x+2*length<=hi:
            length*=2
        out.append((x+1,x+length)); x+=length
    return out


def w_exact(n,k):
    x=Q(k-n*n,2*n+1)
    return 30*x*x*(1-x)**2 if 0<x<1 else Q(0)


def deleted_gaps(limit):
    a=4
    while a*a<=limit:
        yield a
        a*=2


def overlap_range(n,r,a):
    # integer m strictly in both the removed window and the scaled window
    lo=max(a*a+1,n*n//r+1)
    hi=min((a+1)**2-1,((n+1)**2-1)//r)
    return lo,hi


def affected_rows(N,r,a):
    # candidate rows; the exact overlap_range check discards excess endpoints
    lo=max(N,isqrt(r*a*a)-1)
    hi=min(2*N-1,isqrt(r*(a+1)**2)+1)
    return range(lo,hi+1)


def deletion_matrix(N,weights=None):
    # normalized column sqrt(r)*loss; use unit weights if weights=None
    mat=np.zeros((N,2*N))
    for r in range(1,2*N+1):
        for a in deleted_gaps(4*N*N//r):
            for n in affected_rows(N,r,a):
                lo,hi=overlap_range(n,r,a)
                if lo>hi:continue
                if weights is None:
                    loss=hi-lo+1
                else:
                    m=np.arange(lo,hi+1,dtype=np.int64)
                    x=(r*m-n*n)/(2*n+1)
                    loss=float(weights[m]@(30*x*x*(1-x)**2))
                mat[n-N,r-1]+=sqrt(r)*loss
    return mat


def semiprime_windows(N,f,spf):
    # two exact exponent bands: (1/4,3/4] and (1/2,1]
    rows=[]
    for n in range(N,2*N):
        l=np.arange(n*n+1,(n+1)**2,dtype=np.int64)
        p=spf[l].astype(np.int64); q=l//p
        good=(p<q)&f[q]
        p=p[good]; l=l[good]
        x=(l-n*n)/(2*n+1); w=30*x*x*(1-x)**2
        norm=(2*n+1)/(2*log(n))
        p4=p**4
        rows.append((w[(p4>n)&(p4<=n**3)].sum()/norm,
                     w[(p*p>n)&(p<=n)].sum()/norm))
    return np.array(rows)


def model(a,b):
    return log(b/(2-b))-log(a/(2-a))


class Tests(unittest.TestCase):
    def test_dyadic_cover(self):
        for D in (1,2,3,7,16,31,64):
            for lo in range(1,D+1):
                for hi in range(lo,D+1):
                    cover=dyadic_cover(lo,hi,D)
                    self.assertEqual([r for a,b in cover for r in range(a,b+1)],list(range(lo,hi+1)))
                    self.assertLessEqual(len(cover),2*D.bit_length())
                    for a,b in cover:
                        k=b-a+1; self.assertEqual(k&(k-1),0); self.assertEqual((a-1)%k,0)

    def test_maximal_dyadic_inequality_exact(self):
        for D in (7,15,32):
            vals=[Q((r*r+7*r)%19-9,r) for r in range(1,D+1)]
            all_dyadic=[]; k=1
            while k<=D:
                all_dyadic.extend((a,a+k-1) for a in range(1,D-k+2,k));k*=2
            rhs=2*D.bit_length()*sum((sum(vals[a-1:b],Q(0))**2 for a,b in all_dyadic),Q(0))
            lhs=max(sum(vals[a-1:b],Q(0))**2 for a in range(1,D+1) for b in range(a,D+1))
            self.assertLessEqual(lhs,rhs)

    def test_gaussian_gram_rows(self):
        for D in (8,32,100):
            f=np.log(np.arange(1,D+1));delta=f[:,None]-f[None,:]
            for T in (D/2,D,2*D):
                G=np.exp(-(T*delta)**2/4)
                self.assertLessEqual(float(G.sum(axis=1).max()),1+2*sqrt(np.pi)*D/T+1e-12)

    def test_bilinear_identity_exact(self):
        _,_,lam,_=tables(31**2)
        for n in (8,16,30):
            for lo,hi in ((1,3),(2,7),(4,12)):
                a={r:Q((-1)**r,r) for r in range(lo,hi+1)}
                direct=sum((a[r]*int(lam[m])*w_exact(n,r*m)
                            for r in a for m in range(n*n//r+1,((n+1)**2-1)//r+1)),Q(0))
                by_l=sum((w_exact(n,l)*sum((a[r]*int(lam[l//r]) for r in a if l%r==0),Q(0))
                          for l in range(n*n+1,(n+1)**2)),Q(0))
                self.assertEqual(direct,by_l)

    def test_sparse_support_and_exact_counts(self):
        for N in (8,16,32):
            A=deletion_matrix(N)
            erased=set(m for a in deleted_gaps(4*N*N) for m in range(a*a+1,(a+1)**2))
            for n in range(N,2*N):
                for r in range(1,2*N+1):
                    v=sum(m in erased for m in range(n*n//r+1,((n+1)**2-1)//r+1))
                    self.assertAlmostEqual(A[n-N,r-1],sqrt(r)*v,places=10)
            # A complete removed square-window at the first row, for N a power of two.
            self.assertEqual(A[0,0],2*N)

    def test_row_column_budgets(self):
        for N in (16,32,64,128,256):
            A=deletion_matrix(N)
            for R in (2**k for k in range((2*N).bit_length())):
                if R>2*N:continue
                block=A[:,R-1:min(2*R-1,2*N)]
                # Generous absolute constants, finite diagnostic, not the proof.
                self.assertLessEqual(float(block.sum(axis=1).max()),32*(N/sqrt(R)+R))
                self.assertLessEqual(float(block.sum(axis=0).max()),32*N)
            self.assertLessEqual(float(A.sum(axis=1).max()),128*N)
            self.assertLessEqual(float(A.sum(axis=0).max()),32*N)
            if N<=64:
                self.assertLessEqual(float(np.linalg.norm(A,2)),sqrt(float(A.sum(axis=1).max()*A.sum(axis=0).max()))+1e-9)

    def test_semiprime_geometry_and_model(self):
        f,spf,_,_=tables(65**2)
        for n in (10,20,40,64):
            for l in range(n*n+1,(n+1)**2):
                p=int(spf[l]); q=l//p
                if p<q and f[q]: self.assertTrue(p<=n<q)
        self.assertAlmostEqual(model(.25,.75),log(4.2))
        self.assertAlmostEqual(model(.5,1),log(3))

    def test_prime_power_removal_bound(self):
        f,_,_,Mang=tables(129**2)
        for n in (16,32,64,128):
            for a in (.25,.5):
                terms=[]
                for p in np.flatnonzero(f[:n+1]):
                    if p<=n**a:continue
                    for q in range(n*n//int(p)+1,((n+1)**2-1)//int(p)+1):
                        if not f[q] and Mang[q]>0:terms.append(q)
                self.assertTrue(all(q>n and q<=(n+1)**2/n**a for q in terms))
                self.assertLessEqual(max((terms.count(q) for q in set(terms)),default=0),3)


def report():
    print('N,band1_mean,band1_max_abs_error,band2_mean,band2_max_abs_error,deleted_row_bound/(N log N),deleted_col_bound/(N log N),deleted_gap_mass/H')
    print('Model bands: (1/4,3/4] =',model(.25,.75),'; (1/2,1] =',model(.5,1))
    for N in (64,128,256,512,1024):
        f,spf,lam,Mang=tables(4*N*N)
        rows=semiprime_windows(N,f,spf)
        A=deletion_matrix(N,Mang); norm=N*log(N)
        print(N,*(f'{v:.9g}' for v in (rows[:,0].mean(),max(abs(rows[:,0]-model(.25,.75))),
                    rows[:,1].mean(),max(abs(rows[:,1]-model(.5,1))),A.sum(axis=1).max()/norm,
                    A.sum(axis=0).max()/norm,A[0,0]/(2*N+1))),sep=',')
    print('Finite diagnostics only. The deleted distribution is artificial, not an arithmetic prime sequence.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--test',action='store_true');a=p.parse_args()
    if a.test:unittest.main(argv=['test'],verbosity=2)
    else:report()
