"""Mean-field check for growth amplitudes in a flat 4D slab. Under a minute.
1. The mean of lambda(w, m) = sum_j C(w-m, j) t_(j+m), for independent Poisson w-m and m, is exp(-mu) T(V).
2. Response of the mean number of maximal points in the past of a layer at height H when one point is added a time s below it:
   mu'(s) = C H (4a + 3a ln a - 3a^2), a = s/H, C = 2 pi sqrt(6), for large H. Compared with direct integration."""
import numpy as np, os, sys
from math import comb, factorial
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../phases-of-flat-sprinklings/code"))
import slab4d as S

rng = np.random.default_rng(1); t = [1, .7+.3j, -.4j, .2]           # complex couplings, the rest zero
lam = np.vectorize(lambda u, m: sum(comb(u, j)*t[j+m] for j in range(min(u, 3-m)+1)) if m < 4 else 0j)
V, mu = 3., 1.2; x = lam(rng.poisson(V-mu, 400000), rng.poisson(mu, 400000))
print("mean of lambda:", x.mean().round(4), "  exp(-mu) T(V):", np.round(np.exp(-mu)*sum(a*V**k/factorial(k) for k, a in enumerate(t)), 4))

S.F = lambda s: np.exp(-s); S.Fp = lambda s: np.exp(-s)              # now the functional is the number of links
C = 2*np.pi*6**.5
for H in (15, 30, 60):
    h = .05*H/15
    def full(T, H):                                                  # pairs() needs the new point in either half
        d = T; e = H-T; lo, hi = min(d, e), max(d, e)
        return S.one(d)+S.one(e)-S.pairs(0, lo, d, H)-S.pairs(lo, hi, d, H)-S.pairs(hi, H, d, H)
    print(f"H = {H}: (a, integral, formula)", [(a, round(float(full((1-a)*H, H+h)-full((1-a)*H, H-h))/(2*h)/(C*H), 3), round(float(4*a+3*a*np.log(a)-3*a*a), 3)) for a in (.1, .3, .5, .7, .9)])
