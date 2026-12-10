"""Finite checks of spectral fourth-moment identities and an artificial resonance model.
Dependencies: NumPy, SciPy. Not a proof about the actual zeta zeros.
"""
import argparse
import math
import unittest
import numpy as np
from scipy.integrate import quad
from scipy.special import lambertw


def counting_main(t):
    t = np.asarray(t, dtype=float)
    return t / (2 * np.pi) * np.log(t / (2 * np.pi * np.e))


def quantiles(cap):
    k = np.arange(1, int(np.floor(counting_main(cap))) + 1, dtype=float)
    return 2 * np.pi * k / lambertw(k / np.e).real


def band(n):
    logn = math.log(n)
    return n / logn**2, n * logn**2


def aligned(gammas, n):
    lo, hi = band(n)
    mask = (gammas >= lo) & (gammas <= hi)
    shifted = gammas.copy()
    step = 2 * np.pi / math.log(n * (n + 1))
    shifted[mask] = step * np.rint(gammas[mask] / step)
    return shifted, mask


def spectral(n, gammas):
    L = math.log1p(1 / n)
    u = math.log(n * (n + 1))
    return np.sum(np.sinc(gammas * L / (2 * np.pi))**2 * np.exp(1j * gammas * u))


def gaussian_fourth(gammas, center):
    sums = (gammas[:, None] + gammas[None, :]).ravel()
    delta = sums[:, None] - sums[None, :]
    return math.sqrt(2 * math.pi) * float(np.sum(np.exp(-delta**2 / 2) * np.cos(center * delta)))


class Tests(unittest.TestCase):
    def test_quantile_count(self):
        t = quantiles(10000)
        k = np.arange(1, len(t) + 1)
        np.testing.assert_allclose(counting_main(t), k, rtol=2e-13, atol=1e-11)

    def test_alignment_and_count_discrepancy(self):
        for n in (64, 256, 1024):
            _, hi = band(n)
            t = quantiles(2 * hi)
            v, mask = aligned(t, n)
            u = math.log(n * (n + 1))
            self.assertTrue(np.all(np.cos(v[mask] * u) > 1 - 1e-12))
            self.assertLessEqual(np.max(abs(v - t)), np.pi / u + 1e-9)
            samples = np.sort(np.concatenate([v, t]))
            count = np.searchsorted(np.sort(v), samples, side='right')
            self.assertLess(np.max(abs(count - counting_main(samples))), 4)
            self.assertGreater(spectral(n, v).real / (n * math.log(n)), 0.2)

    def test_tent_average_and_jensen(self):
        g = np.array([1.2, 7.5, 14.1, 14.1, 21.0])
        for n in (8, 32, 128):
            u, L = math.log(n * (n + 1)), math.log1p(1 / n)
            f = lambda v: np.sum(np.exp(1j * g * (u + L * v)))
            avg = complex(quad(lambda v: (1 - abs(v)) * f(v).real, -1, 1, points=[0])[0],
                          quad(lambda v: (1 - abs(v)) * f(v).imag, -1, 1, points=[0])[0])
            self.assertAlmostEqual(abs(avg - spectral(n, g)), 0, places=10)
            moment = quad(lambda v: (1 - abs(v)) * abs(f(v))**4, -1, 1, points=[0])[0]
            self.assertLessEqual(abs(avg)**4, moment + 1e-10)

    def test_gaussian_fourth_identity(self):
        g = np.array([1.25, 2.5, 2.5, 4.75])
        for center in (0, 1, 3.5, 8):
            expected = quad(lambda v: math.exp(-v*v/2) * abs(np.sum(np.exp(1j*g*(center+v))))**4,
                            -12, 12, epsabs=1e-9, limit=300)[0]
            self.assertAlmostEqual(gaussian_fourth(g, center), expected, places=8)

    def test_unsigned_quadruple_lower_bound(self):
        g = quantiles(100)
        pair = (g[:, None] + g[None, :]).ravel()
        counts = np.bincount(np.floor(pair).astype(int))
        # Ordered pairs in each bin produce near-additive ordered quadruples.
        self.assertGreaterEqual(int(counts @ counts), len(pair)**2 / len(counts) - 1e-8)


def report():
    print('Finite, separately aligned artificial spectra; cutoff=2*n*log(n)^2.')
    print('n,ordinates,aligned,baseline_C/n,aligned_C/n,aligned_C/(n log n),max_count_deviation')
    for n in (64, 128, 256, 512, 1024, 2048):
        _, hi = band(n)
        t = quantiles(2 * hi)
        v, mask = aligned(t, n)
        a, b = spectral(n, t).real, spectral(n, v).real
        samples = np.sort(np.concatenate([v, t]))
        dev = np.max(abs(np.searchsorted(np.sort(v), samples, side='right') - counting_main(samples)))
        print(f'{n},{len(t)},{sum(mask)},{a/n:.8f},{b/n:.8f},{b/(n*math.log(n)):.8f},{dev:.8f}')
    print('Not zeta zeros; no independent certified tail or arithmetic identity.')


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--test', action='store_true')
    args = p.parse_args()
    if args.test:
        unittest.main(argv=['test'], verbosity=2)
    else:
        report()
