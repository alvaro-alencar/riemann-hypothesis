from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
rng=Random(142)
def coeff(w,e):
    T=sum(x*y for x,y in zip(w,e))
    return sum((-1)**sum(js)*abs(T-2*sum(x*y for x,y in zip(w,js))) for js in product(*(range(k+1) for k in e)))//2
def tau(x,p,q): return max(0,min(2*p,p+q-abs(x)))
def residual(w,h,odd):
    rows=[[(x*(2*k-(4 if o else 2)*j),1 if o else (-1)**j) for j in range((k if o else 2*k)+1)] for x,k,o in zip(w,h,odd)]
    return [(sum(s for s,c in row),prod(c for s,c in row)) for row in product(*rows)]
def exp_coeff(ps,es):
    t=prod(p**e for p,e in zip(ps,es)); result=F(1)
    for js in product(*(range(e+1) for e in es)):
        d=prod(p**j for p,j in zip(ps,js))
        if d*d<t:result*=F(t,d*d)**((-1)**sum(js))
    return result
def exp_tau(x,p,q): return max(F(1),min(F(p*p),F(p*q)/max(x,1/x)))
def exp_residual(ps,h,odd):
    rows=[[(F(p)**(2*k-(4 if o else 2)*j),1 if o else (-1)**j) for j in range((k if o else 2*k)+1)] for p,k,o in zip(ps,h,odd)]
    return [(prod(s for s,c in row),prod(c for s,c in row)) for row in product(*rows)]
def run():
    stats=dict(geometry=0,overlap=0,local_checks=0,outside=0,nonzero_local=0,positive=0,zero=0,arith=0,arith_overlap=0,arith_local=0,arith_outside=0)
    for it in range(1200):
        j=2+2*(it%5); w=sorted(rng.randint(1,40) for _ in range(j))+[rng.randint(1,25) for _ in range(2)]; odd=[1]*j+[0,0]
        h=[int(rng.randrange(9)==0) for _ in range(j)]+[rng.randrange(2) for _ in range(2)]
        if not any(h):h[j]=1
        stats['overlap']+=int(any(h[:j])); D=prod(2*k+1 for k in h); m=prod(k+1 for k,o in zip(h,odd) if o); K=2*sum(x*k for x,k in zip(w,h)); R=residual(w,h,odd); p,q=w[:2]; knots=[-p-q,p-q,q-p,p+q]; delta=0
        for bits in product(range(2),repeat=j-2):
            x=sum((2*b-1)*v for b,v in zip(bits,w[2:j])); J=sum(c*(tau(x+s,p,q)-tau(x,p,q)) for s,c in R)
            assert abs(J)<=D*K;stats['local_checks']+=1
            if all(abs(x-k)>=K for k in knots):assert J==0;stats['outside']+=1
            stats['nonzero_local']+=int(J!=0);delta+=(-1)**sum(bits)*J
        assert delta==coeff(w,[2*k+o for k,o in zip(h,odd)])-m*coeff(w,odd)
        stats['geometry']+=1;stats['positive']+=int(delta>0);stats['zero']+=int(delta==0)
    primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89]
    for it in range(120):
        j=2+2*(it%4); ps=rng.sample(primes,j+2);ps=sorted(ps[:j])+ps[j:];odd=[1]*j+[0,0];h=[0]*j+[rng.randrange(2),rng.randrange(2)];h[j if it%2==0 else rng.randrange(j)]=1
        stats['arith_overlap']+=int(any(h[:j])); a=prod(p**k for p,k in zip(ps,h));D=prod(2*k+1 for k in h);m=prod(k+1 for k,o in zip(h,odd) if o);R=exp_residual(ps,h,odd);p,q=ps[:2];knots=[F(1,p*q),F(p,q),F(q,p),F(p*q)];b=prod(ps[2:j]);pred=F(1)
        for bits in product(range(2),repeat=j-2):
            U=prod(p for p,k in zip(ps[2:j],bits) if k); x=F(U,b//U); base=exp_tau(x,p,q);loc=prod((exp_tau(x*s,p,q)/base)**c for s,c in R)
            assert F(1,a**(2*D))<=loc<=a**(2*D)
            if all(x/k>=a*a or x/k<=F(1,a*a) for k in knots):assert loc==1;stats['arith_outside']+=1
            pred*=loc**((-1)**sum(bits));stats['arith_local']+=1
        actual=exp_coeff(ps,[2*k+o for k,o in zip(h,odd)])/exp_coeff(ps,odd)**m
        assert actual==pred,(ps,h,actual,pred)
        stats['arith']+=1
    return stats
if __name__=='__main__':print(run())
