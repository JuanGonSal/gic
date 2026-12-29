"""Checks of Proposition 1 with exact algebra. Seconds.
A causal set is a tuple of pasts, as bit masks, in a natural labelling. g[n] is the amplitude of a birth
unrelated to all n existing points. Covariance, the sum rule and Bell causality fix every other birth."""
import itertools, sympy as sp
from functools import lru_cache

def downsets(P):
    n = len(P); return [A for A in range(1 << n) if all(not A >> i & 1 or not P[i] & ~A for i in range(n))]

@lru_cache(None)
def canon(P):
    """same tuple for isomorphic causal sets"""
    n = len(P); groups = {}
    for i in range(n): groups.setdefault((bin(P[i]).count("1"), sum(P[j] >> i & 1 for j in range(n))), []).append(i)
    best = None
    for pr in itertools.product(*[itertools.permutations(groups[k]) for k in sorted(groups)]):
        o = [i for g in pr for i in g]; pos = {v: k for k, v in enumerate(o)}
        t = tuple(sum(1 << pos[j] for j in range(n) if P[i] >> j & 1) for i in o)
        if best is None or t < best: best = t
    return best

def dN(P, A, c):
    """change of sum c[k] N_k when a point with past A is born"""
    s = 0
    for i in range(len(P)):
        if A >> i & 1:
            k = sum(1 for j in range(len(P)) if A >> j & 1 and P[j] >> i & 1); s += c[k] if k < len(c) else 0
    return s

def maximal(P, A): return sum(1 for i in range(len(P)) if A >> i & 1 and not any(A >> j & 1 and P[j] >> i & 1 for j in range(len(P))))

if __name__ == "__main__":
    g = [sp.Integer(1)]+list(sp.symbols("g1:5")); memo = {}
    def birth(P, A):
        idx = [i for i in range(len(P)) if A >> i & 1]
        if not idx: return g[len(P)]
        B = tuple(sum(1 << idx.index(j) for j in range(len(P)) if P[i] >> j & 1) for i in idx)
        return g[len(P)]/g[len(B)]*full(B)
    def full(B):
        """birth above every point of B: 1 minus all the others"""
        k = canon(B)
        if k not in memo: memo[k] = sp.factor(1-sum(birth(B, A) for A in downsets(B) if A != (1 << len(B))-1))
        return memo[k]
    chain, P = (0, 1, 3), (0, 0, 3)
    print("birth above all three points:  chain", full(chain), "  P", full(P), "  equal:", sp.simplify(full(chain)-full(P)) == 0)
    for name, c in (("2D, n - 2N0 + 4N1 - 2N2", (-2, 4, -2)), ("4D, n - N0 + 9N1 - 16N2 + 8N3", (-1, 9, -16, 8))):
        print(name, "  change in chain:", 1+dN(chain, 7, c), "  in P:", 1+dN(P, 7, c))
    level = {()}
    for n in range(4): level = {canon(Q+(A,)) for Q in level for A in downsets(Q)}
    seen = {}; ok = True
    for Q in level: m = maximal(Q, 15); ok &= sp.simplify(seen.setdefault(m, full(Q))-full(Q)) == 0
    print(len(level), "causal sets with 4 points; the full birth depends only on the number of maximal points:", ok)
    e = sp.symbols("e"); q = 1-e; k = e/q
    f2 = lambda m: q**m*(1-2*k*m+k**2*m*(m-1)/2); f4 = lambda m: q**m*(1-9*k*m+8*k**2*m*(m-1)-sp.Rational(4, 3)*k**3*m*(m-1)*(m-2))
    print("smeared c1 - c2:  2D", sp.factor(-4*e**2*(f2(1)-f2(2))), "   4D, divided by 4/sqrt(6)*e^(3/2):", sp.factor(-(f4(1)-f4(2))))
