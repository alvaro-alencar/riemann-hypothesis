"""Stage 08: finite checks of the weight and curvature algebra, not a Lean proof."""
from fractions import Fraction as Q
from math import fsum, log1p
import unittest


def rows(columns, rank, last=0):
    return tuple(last + sum(columns.get(h, 0) for h in range(i+1, rank))
                 for i in range(rank))


def target_columns(columns, kept, rank):
    return {h: kept.get(h, 0)+columns.get(h+1, 0)-kept.get(h+1, 0)
            for h in range(1, rank-1)}


def second(f, x, d):
    return f(x-d)-2*f(x)+f(x+d)


def main_curvature(x, d):
    u=d/x
    return x*((1-u)*log1p(-u)+(1+u)*log1p(u))


def factorial_curvature(x, d):
    assert 0 < d < x
    return fsum(log1p(d/(x-d+i)) for i in range(1, d+1))


def factorial_error_budget(x, d):
    return log1p(Q(d*d, x*x-d*d))


def mul(p,q):
    out={}
    for a,c in p.items():
        for b,e in q.items():
            key=tuple(i+j for i,j in zip(a,b))
            out[key]=out.get(key,0)+c*e
    return out


def evaluate(p,v):
    def prod(xs):
        a=Q(1)
        for x in xs: a*=x
        return a
    return sum((c*prod(x**i for x,i in zip(v,k)) for k,c in p.items()), Q(0))


class Tests(unittest.TestCase):
    def test_common_branch_weight(self):
        for rank in (5,7,10):
            kept={h:h//2 for h in range(2,rank-1)}
            fixed={h:h+2 for h in range(2,rank)}
            baseline=None
            for order in (3,8,13):
                col={1:order, **fixed}
                source=rows(col,rank,last=-2)
                target=rows(target_columns(col,kept,rank),rank-1,last=-2)
                self.assertTrue(all(source[i]>=target[i]>=source[i+1]
                                    for i in range(rank-1)))
                if baseline is None: baseline=(target,sum(source)-sum(target)-order)
                self.assertEqual((target,sum(source)-sum(target)-order),baseline)

    def test_scalar_characters_distinct(self):
        # At scalar 2I in GL(k), different homogeneous degrees differ.
        for d in (1,2,7):
            for l in (1,5,15):
                self.assertNotEqual(2**l,2**(l+d))
                self.assertEqual(Q(2**l)*Q(2**d),Q(2**(l+d)))

    def test_graded_multiplication_and_evaluation(self):
        p={(2,0):Q(3,5),(1,1):Q(-2,7),(0,2):Q(1,3)}
        q={(3,0):Q(1)}
        pq=mul(p,q)
        self.assertTrue(all(sum(k)==5 for k in pq))
        v=(Q(2,3),Q(-4,5))
        self.assertEqual(evaluate(pq,v),evaluate(p,v)*evaluate(q,v))
        self.assertEqual(evaluate(pq,(Q(1),Q(0))),evaluate(p,(Q(1),Q(0))))

    def test_factorial_curvature_envelope(self):
        for n in (2,4,9,30,100):
            for b in (2,10,40):
                lo=b*n*n; hi=b*(n+1)**2
                mid=(lo+hi)//2; d=(hi-lo)//2
                j=main_curvature(mid,d)
                got=factorial_curvature(mid,d)
                err=factorial_error_budget(mid,d)
                self.assertGreaterEqual(got+1e-9,j-err)
                self.assertLessEqual(got,j+1e-9)

    def test_normalized_archimedean_curvature(self):
        # Dividing by b: J(n) with error <= log(mid^2/(lo*hi))/b.
        for n in (4,10,30,100):
            z=Q(n*n+(n+1)**2,2); h=Q(2*n+1,2)
            J=main_curvature(float(z),float(h))
            for b in (2,20):
                mid=int(b*z); d=int(b*h)
                got=factorial_curvature(mid,d)/b
                self.assertLessEqual(abs(J-got),factorial_error_budget(mid,d)/b+1e-10)
        self.assertLess(abs(main_curvature(10000+100.5,100.5)-1),1e-4)

    def test_curvature_balance(self):
        # Algebraic proxy with toy local mass U, no automorphic forms.
        A,B,phi=Q(11),Q(3),Q(8)
        for U in (Q(0),Q(1,9),Q(3,7)):
            J=Q(97,100)
            far=(A/B-1/phi)*J
            self.assertEqual(A/B*J-(U+far),J/phi-U)


if __name__=='__main__':
    unittest.main(verbosity=2)
