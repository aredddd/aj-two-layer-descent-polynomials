"""Independent confirmation that E1 (r_a = xx-descent with top x_a, t = other descents) is NOT stable on the diagonal n=5:
restrict to r_2=3/5, r_3=-11/7, t=-1/10 (real values), leaving a bilinear form A + B r4 + C r5 + D r4 r5 with BC-AD<0,
then exhibit a line (r4,r5) = (p+s*mu, q+s*nu), mu,nu>0, on which the quadratic in s has negative discriminant.
Also n<=4: exhaustive-ish Delta sampling finds no violation."""
from fractions import Fraction as Fr
from final import gen, mono, C
m = mono(list(gen(5, 1, 5)), C['E1 r_top|t'])
pt = {('r', (0, 2)): Fr(3, 5), ('r', (0, 3)): Fr(-11, 7), ('t',): Fr(-1, 10)}
a, b = ('r', (0, 4)), ('r', (0, 5))
S = [Fr(0)] * 4
for k, c in m.items():
    v = Fr(c); i = 0
    for x in k:
        if x == a: i |= 1
        elif x == b: i |= 2
        else: v *= pt[x]
    S[i] += v
A, B, Cc, D = S
print('A,B,C,D =', A, B, Cc, D, ' BC-AD =', B * Cc - A * D)
best = None
for p in range(-40, 41):
    for q in range(-40, 41):
        for mu, nu in ((1, 1), (1, 2), (2, 1), (1, 5), (5, 1)):
            P, Q = Fr(p, 4), Fr(q, 4)
            c2 = D * mu * nu; c1 = B * mu + Cc * nu + D * (P * nu + Q * mu); c0 = A + B * P + Cc * Q + D * P * Q
            disc = c1 * c1 - 4 * c2 * c0
            if disc < 0 and (best is None or disc < best[0]): best = (disc, P, Q, mu, nu, (c0, c1, c2))
print('line with non-real roots: disc=%s  (P,Q,mu,nu)=(%s,%s,%s,%s) for (r4,r5)=(P+mu*s, Q+nu*s), quadratic coeffs low->high %s' % best)
