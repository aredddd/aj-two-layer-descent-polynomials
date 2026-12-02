# Two-layer AJ descent polynomials: reduction to the diagonal and real-rootedness when the shorter layer is small

**Status.** This note was produced with heavy AI assistance (Claude) and has **not been peer reviewed**.
Sections 3 and 4 contain complete proofs. Section 5 is computer-assisted (exact rational arithmetic).
Sections 7 and 8 are conjectures and negative results backed only by exact computation in the stated ranges.
The general conjecture is **not** proved here. Corrections are welcome.

## 1. Problem and results

Fix m, n ≥ 1 and letters x_1, …, x_m, y_1, …, y_n, ordered x_1 < ⋯ < x_m < y_1 < ⋯ < y_n.

* A **chain word** is a permutation of all m+n letters in which x_i stands to the left of y_i for every i ≤ min(m,n).
* A **bad gap** is a pair of adjacent letters x_s y_t (in this order) with t < s.
* A **valid word** is a chain word without bad gaps.
* D_{m,n}(t) = Σ t^{des(w)} over valid words w, where des counts adjacent pairs ab with a > b.

Examples: D_{2,2} = 4t + t², D_{2,3} = 9t + 15t² + 2t³, D_{3,2} = t + 12t² + 2t³, D_{3,3} = 3t + 37t² + 20t³ + t⁴.

This is the case of k = 2 layers of the open problem "Real-rootedness of multi-alphabet AJ descent polynomials",
posed by P. Alexandersson for k layers of arbitrary sizes as issue 2587 of the repository PerAlexandersson/RealRooted
(opened 2026-11-17; still open when checked on 2026-12-01). The conjecture says that the descent polynomial has only
real roots. We treat only k = 2. "AJ" refers to the word model, which for equal layer sizes comes from the
border-strip decompositions of Alexandersson and Jordan [AJ]; that paper contains neither the descent polynomials nor
the conjecture.

**Previously recorded** (all on the issue page, comments of 2026-11-21, described there as not yet refereed):
real-rootedness for the shapes (1,n), (m,1) and (2,n) (as special cases of k-layer families); the insertion recurrence
for the largest letter entering the last layer, which is also the starting point of our Section 3; and exact
root checks for the diagonal shapes (n,n), n ≤ 8, and further unspecified tuples. Note that (m,2), treated in
Corollary C below, is the mirror shape of the known (2,n) and is not implied by it.

**Theorem A** (Section 3). Fix m ≥ 1. Let Q_{m,m}(a,b,r) be the polynomial defined in Section 3. If r ↦ Q_{m,m}(a,b,r)
has only real roots for all real a, b, then D_{m,n} has only real roots for every n ≥ m.

**Theorem B** (Section 4). Fix n ≥ 1. Let F_{n,n}(r,t) = Σ r^{xx(w)} t^{des(w) − xx(w)} over valid words of shape (n,n),
where xx(w) is the number of adjacent pairs x_i x_j with i > j. If F_{n,n} is stable (nonvanishing when Im r > 0 and
Im t > 0), then D_{m,n} has only real roots for every m ≥ n.

**Corollary C** (hand proof). D_{m,2} has only real roots for every m ≥ 2. (F_{2,2} = r + 3t + rt.)

**Theorem E** (computer-assisted, Section 5). The hypothesis of Theorem A holds for m ≤ 8 and the hypothesis of
Theorem B holds for n ≤ 11. Consequently D_{m,n} has only real roots whenever min(m,n) ≤ 8, and also whenever
m ≥ n and n ≤ 11.

To our knowledge Theorems A, B, E and Corollary C (for m ≥ 3) are new; we searched the sources listed at the end of
Section 9 on 2026-12-01 and cannot exclude unpublished work. Theorems A and B are conditional statements: their
hypotheses are open for general m, n.

So both off-diagonal halves of the two-layer problem are reduced to a statement about the diagonal shapes (n,n).
The hypothesis of Theorem A is equivalent to stability of Q_{m,m} (Section 3).
We could not prove the diagonal statement for general n. Sections 7 and 8 record what we found while trying.

Independently of the theorems, D_{m,n} was checked by exact Sturm sequences to have only real, simple roots
for all shapes with m + n ≤ 18.

## 2. Conventions

A polynomial P in several complex variables is **stable** if P ≠ 0 whenever all variables have positive imaginary
part. The zero polynomial is not called stable. A real univariate polynomial is stable iff all its roots are real.
We use the following standard facts (see e.g. [W], [BB]).

* (S1) If P(z_1,…,z_k) is stable then so are ∂P/∂z_1 (if nonzero), the specialization of z_1 to a real number
  (if nonzero), and the diagonal specialization P(z,z,z_3,…).
* (S2) (Gårding [G]) Let P be homogeneous of degree d in k real variables and let e be a vector with P(e) > 0.
  If s ↦ P(v + s e) has only real roots for every real vector v, then P is **hyperbolic** in direction e, the connected
  component Γ of {P ≠ 0} containing e is an open convex cone, and P(v + i w) ≠ 0 for all real v and all w ∈ Γ.

"Real-rooted" allows the zero polynomial only where explicitly said.

## 3. The case n ≥ m: adding the largest y

For a chain word of shape (m,n) every adjacent pair is exactly one of: a descent; a bad gap; neither
(call it a *good ascent*; note that a bad gap is an ascent). Put

H_{m,n}(t,u,w) = Σ over chain words of t^{#descents} u^{#good ascents} w^{#bad gaps},

a homogeneous polynomial of degree d = m + n − 1 with nonnegative coefficients, and D_{m,n}(t) = H_{m,n}(t,1,0).

**Lemma 3.1.** If n ≥ m then H_{m,n+1} = (t + u) H_{m,n} + t u (∂_t + ∂_u + ∂_w) H_{m,n}.

*Proof.* Since n + 1 > m, the letter y_{n+1} has no partner, so chain words of shape (m,n+1) are exactly the chain
words of shape (m,n) with y_{n+1} inserted in any of the m+n+1 positions. It is the largest letter. Inserted at the
front it creates one descent. Inserted at the end it creates one ascent, which is good: a bad gap x_s y_{n+1} would
need n + 1 < s ≤ m. Inserted between adjacent letters p, q it replaces the pair pq (of any of the three types) by the
good ascent p y_{n+1} and the descent y_{n+1} q. Summing over positions gives the formula. ∎

The hypothesis n ≥ m is necessary: the identity fails for every n < m tested.

**Lemma 3.2.** Let G_{m,n}(a,b,r) = H_{m,n}(a + r, b + r, r) = Σ_k c_k(a,b) r^k. For n ≥ m,
G_{m,n+1} = ∂_r [ (r + a)(r + b) G_{m,n} ].

*Proof.* ∂_r G = ((∂_t + ∂_u + ∂_w)H)(a+r, b+r, r), so Lemma 3.1 gives
G_{m,n+1} = (a + b + 2r) G + (a + r)(b + r) ∂_r G. ∎

**Lemma 3.3.** Let Q_{m,n}(a,b,r) = Σ_k c_k(a,b) r^{k+1}/(k+1)!. For n ≥ m,
Q_{m,n+1} = r (1 + a ∂_r)(1 + b ∂_r) Q_{m,n}.

*Proof.* Lemma 3.2 reads c⁺_k = (k+1)[c_{k−1} + (a+b) c_k + ab c_{k+1}], hence
Q⁺ = Σ_k [c_{k−1} + (a+b) c_k + ab c_{k+1}] r^{k+1}/k!. On the other hand
r Q = Σ c_{k−1} r^{k+1}/k!, r ∂_r Q = Σ c_k r^{k+1}/k!, r ∂_r² Q = Σ c_{k+1} r^{k+1}/k!. ∎

Properties of Q = Q_{m,n} used below:

* (Q1) Q is homogeneous of degree m + n in (a,b,r) with nonnegative coefficients, because H is homogeneous of degree
  m + n − 1 with nonnegative coefficients.
* (Q2) The coefficient of r^{m+n} is H(1,1,1)/(m+n)! > 0, a constant (H(1,1,1) is the number of chain words). So the degree in r
  does not depend on (a,b), and Q(0,0,1) > 0.
* (Q3) The coefficient of r^1 is c_0(a,b) = H_{m,n}(a,b,0). In particular [r^1] Q_{m,n}(t,1,r) = D_{m,n}(t).

**Lemma 3.4** (Hermite–Poulain, special case). If f ≢ 0 is a real polynomial with only real roots and a is real, then
f + a f′ and r f have only real roots.

*Proof.* Let a ≠ 0, deg f = N, and let f have k distinct real roots. Then f + a f′ = a e^{−r/a} (e^{r/a} f)′ has degree
N. The function g = e^{r/a} f has the same zeros as f, so g′ has N − k zeros at the multiple roots of f (counted with
multiplicity), at least k − 1 zeros strictly between consecutive distinct roots (Rolle), and at least one more zero
beyond the extreme root on the side where e^{r/a} → 0 (to the left if a > 0, to the right if a < 0), since g → 0
there. That is N real zeros. ∎

**Proof of Theorem A.** Assume r ↦ Q_{m,m}(a,b,r) is real-rooted for all real a, b. By Lemmas 3.3 and 3.4 the same
holds for Q_{m,n}, every n ≥ m. By (Q1), (Q2) and (S2), Q_{m,n} is hyperbolic in direction e = (0,0,1). By (Q1), Q > 0 on the
open positive orthant, which is connected and contains points (ε, ε, 1) joined to e inside {Q > 0} (by (Q1), (Q2));
so the positive orthant lies in the cone Γ, and Q_{m,n} is stable. By (S1), ∂_r Q_{m,n} at r = 0, b = 1 is stable or
zero; by (Q3) it equals D_{m,n}(a), which is not zero (the word x_m ⋯ x_1 y_1 ⋯ y_n is valid). Hence D_{m,n} is
real-rooted. ∎

The same argument shows that the hypothesis of Theorem A holds if and only if Q_{m,m} is stable.

The seed m = 1: H_{1,1} = u, Q_{1,1} = b r + r²/2, which is real-rooted in r. For m ≥ 2 we have no hand proof of the
hypothesis; see Section 5.

## 4. The case m ≥ n: adding the largest x

Let m ≥ n. To a valid word of shape (m,n) append a virtual letter x_0, smaller than all letters, at the right end,
and define

Θ_{m,n}(r,t) = Σ over valid words of r^{#(x→x descents)} t^{#(other descents)},

where descents are counted in the extended word and an x→x descent is an adjacent pair x_i x_j with i > j ≥ 0.
The virtual letter creates exactly one extra descent in every word, so

(4.1) Θ_{m,n}(t,t) = t · D_{m,n}(t).

In a valid word of shape (n,n) the last letter is a y (each x_i precedes y_i), so the extra descent is of type y→x and

(4.2) Θ_{n,n}(r,t) = t · F_{n,n}(r,t).

For m > n the polynomial Θ_{m,n}/t is *not* the plain bivariate generating function F_{m,n}(r,t) without the virtual
letter; the latter is not stable in general: F_{3,2} = r + r² + 8rt + 3t² + rt² + r²t, and u ↦ F_{3,2}(1/3 + u, u) has
non-real roots.

**Lemma 4.1.** For m ≥ n, Θ_{m+1,n} = E_{m+1} Θ_{m,n}, where E_c = c r + r(1 − r) ∂_r.

*Proof.* Since m + 1 > n, the letter x_{m+1} has no partner; it is the largest x. A pair x_{m+1} y_t is a bad gap for
every t (t ≤ n < m+1). Hence in a valid extended word the successor of x_{m+1} is one of x_0, …, x_m, and deleting
x_{m+1} leaves a valid word (the new adjacent pair ends in an x, so it is not a bad gap). Conversely x_{m+1} may be
inserted immediately before any of the m + 1 letters x_0, …, x_m of a valid extended word of shape (m,n). Let x′ be
that letter and p its predecessor (if any). After insertion, x_{m+1} x′ is an x→x descent, and p x_{m+1} is a y→x
descent if p is a y and an ascent if p is an x. Before insertion, p x′ was: a y→x descent if p is a y (it stays, one
r is gained); an x→x descent if p = x_i with i larger than the index of x′ (it is lost, one is gained: no change);
an ascent or absent otherwise (one r is gained). So if the word has k descents of type x→x, the k slots before the
bottoms of these descents keep the weight and the other m + 1 − k slots multiply it by r:
r^k ↦ k r^k + (m + 1 − k) r^{k+1} = E_{m+1} r^k, with the exponent of t unchanged. ∎

Also deg_r Θ_{m,n} ≤ m, since the bottoms of x→x descents are distinct letters among x_0, …, x_{m−1}.

**Lemma 4.2.** Let c ≥ 0 be an integer and f ≢ 0 a univariate complex polynomial of degree ≤ c without zeros in the open upper half-plane 𝓗.
Then T f := c f + (1 − r) f′ has no zeros in 𝓗, unless f = A (r − 1)^c, in which case T f = 0.

*Proof.* Write f = A ∏_{j=1}^{d} (r − ρ_j) with Im ρ_j ≤ 0, d ≤ c. For r ∈ 𝓗,

T f / f = c + (1 − r) Σ_j 1/(r − ρ_j) = (c − d) + Σ_j (1 − ρ_j)/(r − ρ_j).

A term with ρ_j = 1 vanishes. For ρ_j ≠ 1 put λ_j = 1/(1 − ρ_j); then Im λ_j ≤ 0 and
(1 − ρ_j)/(r − ρ_j) = 1/(1 + (r − 1) λ_j). The summand c − d is c − d copies of 1/(1 + (r − 1)·0). So
T f / f = Σ_i 1/μ_i with μ_i = 1 + (r − 1) λ_i, where the λ_i run over a multiset Λ of points of the closed lower
half-plane (the λ_j with ρ_j ≠ 1, and c − d zeros). Λ is empty exactly when f = A(r − 1)^c. Otherwise, if T f(r) = 0
then Σ_i \bar μ_i / |μ_i|² = 0, so 0 is a convex combination of the μ_i, that is, −1 = (r − 1) λ for some convex
combination λ of Λ. Then λ ≠ 0, Im λ ≤ 0, and r − 1 = −1/λ has Im ≤ 0, contradicting r ∈ 𝓗. (No μ_i vanishes:
μ_i = (r − ρ_i)/(1 − ρ_i) ≠ 0.) ∎

**Lemma 4.3.** If Θ(r,t) is stable and deg_r Θ ≤ c − 1, then E_c Θ is stable.

*Proof.* Fix t_0 ∈ 𝓗. Then f = Θ(·, t_0) has no zero in 𝓗 (in particular f ≠ 0) and degree < c, so f is not of the
form A(r − 1)^c. By Lemma 4.2, T f has no zero in 𝓗, hence neither has E_c f = r · T f. ∎

**Proof of Theorem B.** Assume F_{n,n} is stable. Then Θ_{n,n} = t F_{n,n} is stable. By Lemma 4.1, Lemma 4.3 with
c = m + 1 and deg_r Θ_{m,n} ≤ m, induction gives that Θ_{m,n} is stable for all m ≥ n. By (S1) the diagonal
Θ_{m,n}(t,t) = t D_{m,n}(t) is stable, i.e. real-rooted. ∎

(Lemma 4.3 also follows from the Borcea–Brändén characterization [BB]: the symbol
E_c[(r + w)^c] = c r (1 + w)(r + w)^{c−1} is stable.)

**Proof of Corollary C.** The five valid words of shape (2,2) give F_{2,2} = r + 3t + rt (and F_{2,2}(t,t) = D_{2,2}).
If r(1 + t) = −3t with Im t > 0, then r = −3 + 3/(1 + t) has negative imaginary part. So F_{2,2} is stable and
Theorem B applies. Likewise F_{1,1} = 1 recovers the known case (m,1). ∎

## 5. Computer-assisted seeds

All computations use exact integer or rational arithmetic (Python 3 standard library only).

**Criterion 5.1 (one-parameter families).** Let p_s(u) = Σ_{k=0}^{d} γ_k(s) u^k with γ_d a nonzero constant, and let
Δ(s) be the discriminant of p_s in u, Δ ≢ 0. If Δ has no real root and p_{s_0} has d real simple roots for one real
s_0, then p_s has d real simple roots for every real s. (The number of real roots of a polynomial of fixed degree with
nonzero discriminant is locally constant.) The same variable names are reused below with unrelated meanings in each
paragraph.

**Seed for Theorem A.** By homogeneity Q_{m,m}(a,b,r) = b^{2m} Q_{m,m}(a/b, 1, r/b) for b ≠ 0, and the case b = 0
follows from the case b ≠ 0 by continuity of roots (the degree in r is constant by (Q2)). So it suffices that
p_s(r) = Q_{m,m}(s,1,r)/r, of degree d = 2m − 1 in r with constant leading coefficient, is real-rooted for every real
s. Criterion 5.1 applies with s_0 = 0; deg Δ ≤ d(d − 1).

**Seed for Theorem B.** Let P = F_{n,n}, of total degree d, with homogenization P_h(r,t,z). P has nonnegative
coefficients, so P_h(1,1,0) > 0. If u ↦ P(a + u, u) has only real roots for every real a,
then u ↦ P_h(v + u(1,1,0)) has only real roots for every real v (translate, rescale z, and pass to the limit z → 0
using the constant leading coefficient), so P_h is hyperbolic in direction (1,1,0) by (S2); the open positive orthant
lies in its cone as in Section 3; hence P_h is stable, and so is P = P_h(r,t,1) by (S1). Criterion 5.1 is applied to
p_a(u) = P(a + u, u).

**How Δ is certified.** Δ(s) is obtained by exact interpolation from Sylvester-matrix discriminants at integer nodes
(degree bound d(d−1) from weighted homogeneity; extra nodes are used as a check). In the commands of Section 9, "Δ has no real root" is proved by Descartes' rule of signs with Vincent-type bisection
on (0,∞) and (−∞,0) together with Δ(0) ≠ 0; `scripts/mycert.py` does the same with a Sturm sequence for the smaller
cases. The sample p_{s_0} is tested by a Sturm sequence.

**Results.**

| Seed | Certified range | deg Δ in the largest case |
|---|---|---|
| Q_{m,m}(s,1,r)/r real-rooted for all real s | m = 1, …, 8 | 210 |
| F_{n,n}(r,t) stable | n = 2, …, 11 (n = 1 trivial) | 200 |

In every case Δ has no real root at all. The generating polynomials are produced by a dynamic program that agrees
with brute-force enumeration from the definition for m + n ≤ 9; the recurrences of Sections 3 and 4, started from the
diagonal, reproduce the directly computed D_{m,n} for all shapes with m + n ≤ 16.

The programs in `scripts/` were written from scratch by a separate reviewing run that was asked to find errors in
the original programs and arguments; the originals (different code, different certificate method for Theorem B) are in
`exploration/round1_lineA`, `round1_lineB`, `round1_lineD` and agree on their ranges (m ≤ 7, n ≤ 8 and n ≤ 11). The
table gives the range certified by `scripts/`. This is still not a formal verification.

## 6. Two further exact statements

**Proposition 6.1 (mirror symmetry).** Reversing a word and exchanging x_i ↔ y_{n+1−i} is an involution on valid
words of shape (n,n) that preserves the number of descents; it exchanges x→x descents with y→y descents and fixes the
number of y→x descents.

*Proof.* The letter map is order-reversing, and reversal composed with an order-reversing relabelling preserves
descents. "x_i before y_i" becomes "x_{n+1−i} before y_{n+1−i}". A bad gap x_s y_t (t < s) becomes x_{n+1−t} y_{n+1−s},
again a bad gap. ∎

**Proposition 6.2 (level formula).** Let N = m + n and H_{m,n}(t,w) = H_{m,n}(t,1,w). Then

H_{m,n}(t,w) / (1 − t)^{N+1} = Σ_{k≥1} t^{k−1} Φ_{m,n}(k, (w − t)/(1 − t)),

where Φ_{m,n}(k,u) = Σ u^{#bad levels} over pairs of maps α: [m] → [k], β: [n] → [k] with α_i ≤ β_i for i ≤ min(m,n),
and a level c is bad if α_i = c = β_j for some i > j. Hence D_{m,n}(t) = H_{m,n}(t,0) corresponds to u = −t/(1 − t).
For n ≥ m, Φ_{m,n} = k^{n−m} Φ_{m,m}.

*Proof.* t^{des}/(1 − t)^{N+1} counts placements of k − 1 bars (weight t each) in the N + 1 gaps of a word, including
both ends, with at least one bar in every descent. The bars cut the word into k increasing blocks; record the block
index of each letter as α, β. A word with bars is the same as a pair (α,β): inside a block the letters are sorted,
x's first; the chain condition is α_i ≤ β_i. An ascent gap carries j ≥ 0 bars; for a bad gap write its total weight
w Σ_j t^j = w/(1 − t) = u + t/(1 − t) with u = (w − t)/(1 − t), i.e. weight u for a bad gap without bars and the
ordinary bar weight otherwise. A bad gap without bars sits inside one block c, between its largest x and smallest y,
which happens iff c is a bad level. The last statement holds because y_j with j > m can never make a level bad. ∎

## 7. Conjectures

Everything in this section is supported only by exact computation in the stated range. The working scripts and their
outputs are in `exploration/` (unpolished; directory given after each item); they were not independently re-checked,
except that Conjecture 7.2 was spot-checked by a separate brute-force program for words of at most 7 letters. Write f ≪ g if f and g are
real-rooted and f′g − f g′ ≤ 0 on the real line.

**Conjecture 7.1 (diagonal seeds).** F_{n,n}(r,t) is stable for every n, and Q_{n,n}(a,b,r) is real-rooted in r for
all real a, b. By Theorems A and B this implies the two-layer conjecture. (Certified for n ≤ 11, resp. n ≤ 8.)

**Conjecture 7.2 (a larger family).** For integers p ≥ 1, q ≥ 1 and c ≤ min(p,q), where c ≤ 0 is allowed, let U(p;c,q)(t) be the descent polynomial of
valid words on x_1..x_p, y_c..y_q (same order, the chain condition for every index carried by both an x and a y, bad
gaps x_s y_t with t < s); U(m;1,n) = D_{m,n}. Then every U(p;c,q) is real-rooted and
U(p;c,q) ≪ U(p+1;c,q) ≪ t·U(p;c,q). The mirror map of Proposition 6.1 extends to this family and exchanges "add the
largest x" with "add the smallest y". (Tested for all triples with at most 14 letters: 1300 step tests, no failure; `round2_lineF`.)
In particular D_{m,n} ≪ D_{m+1,n} ≪ t D_{m,n} (tested for m + n ≤ 17).

**Conjecture 7.3.** The polynomial F(r,t) (x→x descents versus the other descents) is stable on every class of
Conjecture 7.2. (Exact certificates for the 52 classes with letters x_1..x_k, y_j..y_n, 1 ≤ j ≤ k + 1 ≤ n + 1, n ≤ 5; for j = k + 1
no index is matched and the words are all permutations, where stability is known; `round2_lineE`.)

**Conjecture 7.4 (level-wise interlacing across the diagonal).** Let p_n(k,t) = [r^k] F_{n,n}(r,t)/(1 − r)^n, a
polynomial in k and t. Then p_n(k+1,·) ≪ p_n(k,·) for every real k ≥ 0, and p_n(k,·) ≪ p_{n+1}(k,·) ≪ t·p_n(k,·) for every real k > 0.
(For n ≤ 8: certified for all such k by showing that a resultant has no root in the range; for n ≤ 13: sampled values
of k; `round2_lineK`.) With the other natural
normalization (1 − r)^{n+1} the statement fails at k = 1/2 for n = 10 (`round2_lineH`). We do not know how to pass from this to
stability of F_{n,n}; note that F_{n,n} and F_{n+1,n+1} themselves are not in proper position.

**Conjecture 7.5.** Let Y(x) = Σ_{n≥0} F_{n,n}(r,t) x^{n+1}/(n!(n+1)!) (with the convention F_{0,0} = 1), let g be its
compositional inverse in x, and G_k(r,t) = k!(k−1)! [y^k] g. Then G_k is stable for all k ≥ 3, and
(t − 1) G_k(t,t) interlaces G_{k+1}(t,t). (Certified for k ≤ 9; sampled to k = 15; `round2_lineJ`.) At r = t = 1 this is the theorem of [AJ] that the
number of valid words D_{n,n}(1) = 1, 5, 61, 1379, 49946, … (OEIS A115047, Weil–Petersson volumes) has generating
function inverse to √y J_1(2√y).

Observed: D_{m,n} ≪ D_{m,n+1} ≪ t D_{m,n} holds for m ≤ n (m + n ≤ 17). For m > n it can fail; the smallest failure
is (3,2) → (3,3), and 18 of the pairs with m + n ≤ 17 fail (`round2_lineF`).

## 8. What does not work

These are recorded to save others time. Items 3, 4, 6 and the n = 5 statement in item 1 rest on explicit exact
counterexamples; the other items are negative searches: we found nothing in the finite search space described, which
is specified exactly only by the scripts (`exploration/round2_lineE` for item 1, `lineF` for 2, `lineG` for 3 and 6,
`lineH` for 4, `lineJ` and `lineK` for 5–7).

1. **One variable per letter.** The refinement of F_{n,n} with a separate variable for each x→x descent top is stable
   for n ≤ 4 and unstable at n = 5. All other per-letter encodings we tried fail by n = 4.
2. **Interlacing families from local statistics.** Splitting D_{n,n} by the last letter, first letter, the position
   or the neighbours of the extreme letters, and about 60 similar statistics never gives an interlacing sequence with
   three or more parts beyond (3,3) or (4,4).
3. **Zig-zag (n,n) → (n,n+1) → (n+1,n+1).** With the operators of Sections 3 and 4 lifted to a common refinement
   by adjacency types, applying both gives the generating function of shape (n+1,n+1) *plus* the words in which
   y_{n+1} precedes x_{n+1}. Every identification of variables that carries D is unstable already at (2,2).
4. **Removing a matched pair.** Removing (x_{n+1}, y_{n+1}) from a valid word need not leave a valid word
   (x_3 x_1 x_2 y_3 y_1 y_2 ↦ x_1 x_2 y_1 y_2); the same happens for the smallest pair. An exact recurrence across the
   diagonal step exists on a level-state refinement of Φ, but that object is not stable in any multivariate form
   we tried.
5. **Linear recurrences.** No relation F_{n+1,n+1} = L F_{n,n} with L a differential operator of order ≤ 3 with
   low-degree polynomial coefficients (also depending on n), no low-order recurrence in the level variable including
   summation operators, and no low-degree algebraic differential equation for the series Y of Conjecture 7.5.
6. **Root-location arguments on the level side.** The coefficient polynomials of Φ_{n,n}(k,u) in k are not
   real-rooted for n ≥ 4, and p_n(k,t) is not stable in (k,t).
7. The slice F_{n,n}(0,t), which has F_{n,n}(0,1) = n!(n+1)!/2^n, is not an s-Eulerian polynomial for any of the
   natural s-sequences.

## 9. Reproducing the computations

```bash
python3 scripts/brute.py 9
```

Brute-force check of every identity of Sections 3 and 4 for all shapes with m + n ≤ 9.

```bash
python3 scripts/mycert2.py A 2 8
```

Certificates for the seed of Theorem A (a few seconds).

```bash
python3 scripts/mycert2.py B 2 11
```

Certificates for the seed of Theorem B (a few minutes).

```bash
python3 scripts/dcheck.py 18
```

Direct Sturm test of D_{m,n} for all shapes with m + n ≤ 18 (three to four minutes).

```bash
python3 scripts/extra.py 16
```

The recurrences of Sections 3 and 4, started from the diagonal, reproduce D_{m,n} for m + n ≤ 16.

```bash
python3 scripts/mycert.py selftest 0 0
```

Negative controls: the certifier must reject three non-stable inputs and accept r + 3t + rt.

The file `out_cert.txt` is the log of the certificate commands. The dynamic program in `scripts/ref_lib.py` is compared
with brute force by `scripts/mycert.py` (for 2m ≤ 9) and `scripts/dcheck.py`.

Prior-work search (2026-12-01, read-only): issue 2587 and the issues, pull requests and recent commits of
PerAlexandersson/RealRooted; the repository 1337isnot1337/solved-conjectures; GitHub-wide search; arXiv; aixiv.online;
symmetricfunctions.com. An unpublished manuscript mentioned on the issue page could not be consulted.

## References

* [AJ] P. Alexandersson, L. Jordan, Enumeration of border-strip decompositions and Weil–Petersson volumes,
  J. Integer Seq. 22 (2019), Article 19.4.5; arXiv:1805.09778.
* [BB] J. Borcea, P. Brändén, The Lee–Yang and Pólya–Schur programs. I. Linear operators preserving stability,
  Invent. Math. 177 (2009), 541–569.
* [G] L. Gårding, An inequality for hyperbolic polynomials, J. Math. Mech. 8 (1959), 957–965.
* [W] D. G. Wagner, Multivariate stable polynomials: theory and applications, Bull. Amer. Math. Soc. 48 (2011), 53–84.
* Problem source: PerAlexandersson/RealRooted, issue 2587, "Real-rootedness of multi-alphabet AJ descent polynomials".
