"""Without Bell causality: positive factors m(C) for all causal sets with up to N = 5 points such that
psi = m exp(i(S - gamma_n)) obeys covariance and the Markov sum rule. For given constants this is a linear program;
the constants are searched. Several minutes. e = 1 is the unsmeared action."""
import numpy as np
from collections import Counter
from scipy.optimize import linprog, minimize
from growth import downsets, canon, dN
N = 5; level = [[(0,)]]; births = {}
for n in range(1, N):
    for P in level[-1]: births[P] = Counter((canon(P+(A,)), A) for A in downsets(P))
    level.append(sorted({Q for P in level[-1] for Q, _ in births[P]}))
C = [P for l in level for P in l]; ix = {P: i for i, P in enumerate(C)}; M = len(C)

def coefficients(d, e):
    if e == 1: return 2*np.array([-2, 4, -2.]) if d == 2 else 4/6**.5*np.array([-1, 9, -16, 8.])
    k = e/(1-e); m = np.arange(4.)
    if d == 2: return -4*e*e*(1-e)**m*(1-2*k*m+k*k*m*(m-1)/2)
    return -4/6**.5*e**1.5*(1-e)**m*(1-9*k*m+8*k*k*m*(m-1)-4/3*k**3*m*(m-1)*(m-2))

def system(c, gamma):
    A = []
    for P in births:
        r = np.zeros(M, complex); r[ix[P]] = -1
        for (Q, a), mult in births[P].items(): r[ix[Q]] += mult*np.exp(1j*(dN(P, a, c)-gamma[len(P)-1]))
        A += [r.real, r.imag/max(abs(r.imag).max(), 1e-300)]
    return np.array(A)

def violation(c, gamma, low):
    A = system(c, gamma); k = len(A)
    R = linprog(np.r_[np.zeros(M), np.ones(2*k)], A_eq=np.c_[A, np.eye(k), -np.eye(k)], b_eq=np.zeros(k), bounds=[(1, 1)]+[(low, None)]*(M-1)+[(0, None)]*(2*k))
    return (R.fun, R.x[:M]) if R.status == 0 else (9, None)

if __name__ == "__main__":
    print("causal sets:", [len(l) for l in level])
    rng = np.random.default_rng(1)
    for d in (2, 4):
        for e in (1, .5, .1):
            c = coefficients(d, e); scale = .5*abs(c).max(); best = 9
            for attempt in range(60):
                r = minimize(lambda x: violation(c, x, 1e-5)[0], rng.normal(size=N-1)*scale*np.arange(1, N)*rng.choice([.3, 1, 2]), method="Nelder-Mead", options=dict(maxiter=250)); best = min(best, r.fun)
                if r.fun < 1e-9: break
            m = violation(c, r.x, 1e-5)[1]
            if best < 1e-9:   # remove the rounding error left by the solver
                A = np.r_[system(c, r.x), [np.eye(M)[0]]]; b = np.r_[np.zeros(len(A)-1), 1]; m = m+m*np.linalg.lstsq(A*m, b-A@m, rcond=None)[0]
                print(f"{d}D e = {e}: found, smallest m = {m.min():.1e}, largest violation = {abs(A@m-b).max():.0e}", flush=True)
            else: print(f"{d}D e = {e}: not found, best violation {best:.1e}", flush=True)
