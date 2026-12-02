"""Sharper refutation test for polynomials multiaffine in r-variables: for random rational points, check
Delta_ab = d_a P d_b P - P d_a d_b P >= 0 (Branden's criterion; necessary for real stability)."""
import sys, random
from fractions import Fraction as Fr
from mvlib import *
from final import gen, mono, C
def delta_test(m, trials, seed=0):
    R = random.Random(seed)
    vs = sorted({v for k in m for v in k}, key=str)
    ma = [v for v in vs if max(k.count(v) for k in m) == 1]
    worst = None
    for _ in range(trials):
        sc = R.choice([1, 3, 10, 40])
        pt = {v: Fr(R.randint(-12 * sc, 12 * sc), R.randint(1, 12)) for v in vs}
        a, b = R.sample(ma, 2)
        S = [0, 0, 0, 0]
        for k, c in m.items():
            val = Fr(c); idx = 0
            for v in k:
                if v == a: idx |= 1
                elif v == b: idx |= 2
                else: val *= pt[v]
            S[idx] += val
        d = S[1] * S[2] - S[0] * S[3]
        if d < 0: return (a, b, pt, d)
    return None
if __name__ == '__main__':
    for n in (3, 4, 5):
        W = list(gen(n, 1, n))
        for name in ('E1 r_top|t', 'E2 {xx,yxD}:R|t', 'E1m s|t_bottom'):
            m = mono(W, C[name])
            r = delta_test(m, {3: 60000, 4: 30000, 5: 6000}[n], seed=n)
            print('diag n=%d %-20s: %s' % (n, name, 'no violation' if r is None else 'REFUTED %s' % (r,)), flush=True)
