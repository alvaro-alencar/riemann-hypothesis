"""Macroscopic residual model: exact lattice checks and numerical quadrature.
Not a uniform estimate in short intervals, not a proof of RH or Legendre.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, log, prod, factorial
import argparse
import unittest
import numpy as np


def lattice(m, K, sign):
    """exp(sign*sum_{j>=m} x^j/j), coefficients through K."""
    a=[Q(1)]; C=[Q(1)]
    for j in range(1,K+1):
        v=sign*C[j-m]/j if j>=m else Q(0)
        a.append(v); C.append(C[-1]+v)
    return a,C


def truncated_model(m,K,J):
    a,_=lattice(m,K,-1); _,C=lattice(m,K,1)
    return sum((a[i]*C[K-i] for i in range(J+1,K+1)),Q(0))


def continuous(m,U):
    """Stable trapezoidal method for the delay integral equations, step 1/m.
    rho via u rho(u)=int_{u-1}^u rho; P via P'=omega, u omega(u)=P(u-1).
    Numerical, not interval arithmetic.
    """
    K=max(m,int(np.ceil(U*m)))+1; h=1/m
    rho=np.ones(K+1); C=np.ones(K+1); om=np.zeros(K+1)
    om[m]=1.
    for i in range(m+1,K+1):
        rho[i]=h*(0.5*rho[i-m]+np.sum(rho[i-m+1:i]))/(i*h-h/2)
        om[i]=C[i-m]/(i*h)
        C[i]=C[i-1]+h*(om[i-1]+om[i])/2
    return np.arange(K+1)*h,rho,om,C


def model(c,r=.985,v=.01,m=400):
    U=(2-max(c,v))/c; R=r/c
    if U<=R:return 0.,0.
    if R<1:raise ValueError('this implementation assumes R>=1')
    t,rho,om,C=continuous(m,U)
    # trapezoidal integral with fractional endpoints and the same grids
    u=np.r_[R,t[(t>R)&(t<U)],U]
    f=np.interp(u-1,t,rho)/u*np.interp(U-u,t,C)
    ans=-float(np.trapezoid(f,u)) if hasattr(np,'trapezoid') else -float(np.trapz(f,u))
    return ans,(1+U-R)/factorial(int(R))


def spf_table(N):
    a=np.arange(N+1,dtype=np.int32)
    for p in range(2,isqrt(N)+1):
        if a[p]==p:
            v=a[p*p::p]; ix=np.arange(p*p,N+1,p,dtype=np.int32); mask=(v==ix);v[mask]=p
    return a


def factor_sf(l,spf,z):
    fac=[]
    while l>1:
        p=int(spf[l]);l//=p
        if p<=z or l%p==0:return None
        fac.append(p)
    return fac


def coeff(ps,R,V):
    # exactly integral coefficient of each log p
    return [-sum((-1)**len(s) for k in range(len(ps)) for s in combinations([q for q in ps if q!=p],k)
                 if prod(s)<=R) if p>V else 0 for p in ps] if len(ps)>1 else [0]


def exact_cut(n,a,b):
    v=int(n**(a/b)); target=n**a
    while (v+1)**b<=target:v+=1
    while v**b>target:v-=1
    return v


def macro(N):
    """Moving cuts z=n^1/4,R=n^.985,V=n^.01, unweighted block only."""
    spf=spf_table(4*N*N); pos=neg=0.; count=0; by={}
    for n in range(N,2*N):
        z=exact_cut(n,1,4);R=exact_cut(n,197,200);V=exact_cut(n,1,100)
        val=0.
        for l in range(n*n+1,(n+1)**2):
            if int(spf[l])<=z:continue
            ps=factor_sf(l,spf,z)
            if not ps or len(ps)==1:continue
            b=sum(a*log(p) for a,p in zip(coeff(ps,R,V),ps));count+=1
            if b>0:pos+=b
            else:neg-=b
            val+=b
        by[n]=val/(2*n+1)
    norm=3*N*N
    return count,pos/norm,neg/norm,(pos-neg)/norm,min(by.values()),max(by.values())


class Tests(unittest.TestCase):
    def test_lattice_inverse_exact(self):
        for m in (1,2,3,5,8):
            A,_=lattice(m,30,-1);B,_=lattice(m,30,1)
            for j in range(31):self.assertEqual(sum(A[i]*B[j-i] for i in range(j+1)),int(j==0))

    def test_lattice_signs(self):
        for m in (1,2,3,7):
            A,C=lattice(m,60,-1)
            self.assertTrue(all(x<=0 for x in A[1:]));self.assertTrue(all(x>=0 for x in C))
            self.assertTrue(all(x>=y for x,y in zip(C,C[1:])))

    def test_truncated_convolution_exact(self):
        for m in (2,3,5):
            A,_=lattice(m,40,-1);_,B=lattice(m,40,1)
            for J in range(0,40):
                tail=truncated_model(m,40,J)
                self.assertEqual(tail,1-sum(A[i]*B[40-i] for i in range(J+1)))
                self.assertLessEqual(tail,0)

    def test_continuous_first_interval_and_positivity(self):
        t,rho,om,C=continuous(500,8)
        q=(t>=1)&(t<=2)
        self.assertLess(max(abs(rho[q]-(1-np.log(t[q])))),3e-6)
        np.testing.assert_allclose(om[q],1/t[q],atol=1e-12)
        self.assertTrue(np.all(rho>=0));self.assertTrue(np.all(np.diff(rho)<=1e-12));self.assertTrue(np.all(om<=1+1e-12))

    def test_model_convergence_and_bound(self):
        for c in (.4,.25,.125,.0625):
            a,b=model(c,m=200);a2,b2=model(c,m=800)
            self.assertLess(a,0);self.assertLess(abs(a2),b2)
            self.assertLess(abs(a2-a),max(1e-11,abs(a2)*.003))

    def test_factor_identity_and_cut(self):
        for ps in ((3,7),(3,7,11),(3,7,11,13),(3,7,11,13,17)):
            for R in (5,13,50,150):
                for V in (1,5,8):
                    a=coeff(ps,R,V)
                    b=[sum((-1)**len(s) for k in range(len(ps)) for s in combinations([q for q in ps if q!=p],k) if prod(s)>R) if p>V else 0 for p in ps]
                    self.assertEqual(a,b)
        for n in (16,128,1024,9999):
            for a,b in ((1,4),(197,200),(1,100)):
                q=exact_cut(n,a,b);self.assertTrue(q**b<=n**a<(q+1)**b)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--test',action='store_true');p.add_argument('--macro',action='store_true');a=p.parse_args()
    if a.test:unittest.main(argv=['test'],verbosity=2)
    else:
        print('c, r/c, signed macroscopic limit (numerical), analytic upper bound on magnitude')
        for c in (.4,.3,.25,.2,.125,.1,.0625,.05,.025):
            print(f'{c},{.985/c:.6g},{model(c,m=800)[0]:.12g},{model(c,m=800)[1]:.12g}')
        if a.macro:
            print('N,count,positive/Hblock,negative/Hblock,signed/Hblock,min_unweighted_window/H,max_unweighted_window/H')
            for N in (32,64,128,256,512):print(N,*macro(N),sep=',')
