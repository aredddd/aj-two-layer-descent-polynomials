"""Phase diagram on the lattice (a,b,c)=(j-1, k-j+1, n-k): which refinements survive (Delta test + line test)?
 full = BHVW descent-top variables for ALL descents (z_u for descent u>v), E1 = r_top | t scalar, T = r scalar | t_top."""
from mvlib import *
from final import gen, mono
from delta import delta_test
cands = {'full': {'xx': 'zL', 'yxU': 'zL', 'yxD': 'zL', 'yy': 'zL'},
         'E1': {'xx': 'rL', 'yxU': 'tS', 'yxD': 'tS', 'yy': 'tS'},
         'T': {'xx': 'rS', 'yxU': 'tL', 'yxD': 'tL', 'yy': 'tL'}}
for n in (3, 4, 5):
    for k in range(0, n + 1):
        for j in range(1, k + 2):
            if k + n - j + 1 < 3: continue
            W = list(gen(k, j, n)); out = []
            for name, c in cands.items():
                m = mono(W, c)
                ma = [v for v in {v for kk in m for v in kk} if len(v) > 1]
                bad = (delta_test(m, 4000 if len(m) < 3000 else 1500, seed=k * 10 + j) if len(ma) >= 2 else None) or line_test(m, 150, seed=5)
                out.append('%s:%s' % (name, 'ok' if bad is None else 'X'))
            print('n=%d (a,b,c)=(%d,%d,%d) |W|=%d  %s' % (n, j - 1, k - j + 1, n - k, len(W), ' '.join(out)), flush=True)
