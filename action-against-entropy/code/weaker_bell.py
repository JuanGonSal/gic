"""Growth amplitudes psi = m exp(i(S - gamma_n)), m > 0, with covariance, the Markov sum rule and a weakened Bell causality.
Given m up to n points, the values at n + 1 points solve a linear problem. About 1 minute; with the argument 6, several minutes.
  regions:  Bell causality only when the other points are unrelated to both pasts (Proposition 4)
  pasts:    Bell causality only between births whose pasts are not empty (Proposition 3)
  full:     Bell causality
Prints how many of the sampled solutions extend to the next size, and the number of free parameters."""
import sys, itertools, numpy as np
from scipy.optimize import linprog
from growth import downsets, canon, dN
from growth_lp import coefficients
N = int(sys.argv[1]) if len(sys.argv) > 1 else 5
level = [None, [(0,)]]; births = {}
for n in range(1, N):
    for P in level[n]: births[P] = [(A, canon(P+(A,))) for A in downsets(P)]
    level.append(sorted({q for P in level[n] for _, q in births[P]}))

def restrict(P, U, A):
    idx = [i for i in range(len(P)) if U >> i & 1]; pos = {v: k for k, v in enumerate(idx)}
    f = lambda B: sum(1 << pos[i] for i in idx if B >> i & 1)
    return canon(tuple(f(P[i]) for i in idx)+(f(A),))

def bell(rule):
    out = {}
    for n in range(1, N):
        out[n] = set()
        for P in level[n]:
            for (A, a), (B, b) in itertools.combinations(births[P], 2):
                U = A | B; others = [e for e in range(n) if not U >> e & 1]
                if not others: continue
                keep = {"regions": all(not P[e] & U for e in others), "pasts": bool(A and B), "full": True}[rule]
                if keep: out[n].add((a, b, restrict(P, U, A), restrict(P, U, B)))
    return out

rng = np.random.default_rng(0)
def extend(n, m, c, pairs):
    X = level[n+1]; ix = {q: i for i, q in enumerate(X)}; M = len(X); rows = []
    for P in level[n]:                                   # last two unknowns: the common complex factor of the sum rule
        r = np.zeros(M+2, complex)
        for A, q in births[P]: r[ix[q]] += np.exp(1j*dN(P, A, c))
        r[M], r[M+1] = -m[P], -1j*m[P]; rows += [r.real, r.imag]
    for a, b, a0, b0 in pairs[n]:
        if a == b and a0 == b0: continue
        r = np.zeros(M+2); s = m[a0]+m[b0]; r[ix[a]] += m[b0]/s; r[ix[b]] -= m[a0]/s; rows.append(r)
    A = np.array(rows); A /= np.maximum(abs(A).max(1), 1e-300)[:, None]; free = M+1-np.linalg.matrix_rank(A, tol=1e-9)
    Ae = np.c_[np.r_[A, [np.r_[np.ones(M), 0, 0]]], np.zeros(len(A)+1)]; be = np.r_[np.zeros(len(A)), 1]
    G = np.zeros((M, M+3)); G[:, :M] = -np.eye(M); G[:, -1] = 1; bounds = [(0, None)]*M+[(None, None)]*2
    s = linprog(np.r_[np.zeros(M+2), -1], G, np.zeros(M), Ae, be, bounds+[(None, 1)], method="highs")
    if s.status or s.x[-1] < 1e-9: return free, None
    x = s.x[:M].copy(); w = 1.
    for _ in range(6):                                   # a random interior point
        t = linprog(np.r_[rng.normal(size=M), 0, 0, 0], G, np.zeros(M), Ae, be, bounds+[(0, 1)], method="highs")
        if not t.status: a = rng.exponential()/2; x += a*t.x[:M]; w += a
    return free, dict(zip(X, x/w))

for d, e in ((2, 1), (4, 1), (2, .1), (4, .03)):
    c = coefficients(d, e); print(f"{d}D e = {e}:  sin c0 = {np.sin(c[0]):.4f}, sin c1 = {np.sin(c[1]):.4f}")
    for rule in ("regions", "pasts", "full"):
        pairs = bell(rule); alive = [{(0,): 1.}]; T = 30 if N < 6 else 8; text = []
        for n in range(1, N):
            new = []; F = set()
            for _ in range(T):
                m = alive[rng.integers(len(alive))]; free, x = extend(n, m, c, pairs); F.add(free)
                if x: new.append({**m, **x})
            text.append(f"n = {n+1}: {len(new)}/{T}, free {max(F)}")
            if not new: break
            alive = new
        print(f"   {rule:8s}", " | ".join(text), flush=True)
