"""Exact mean <N_k> at finite N for constant curvature, by quadrature over pairs of points.
Does not use the theorem. Prints (curved - flat)/N, to be compared with -I(Theta)."""
import numpy as np
from scipy.special import gammaln
from constant_curvature import closed_form

def mean_Nk(N, T, ns=24, panels=40, q=16, kmax=2):
    e = np.tanh(T)
    s, ws = np.polynomial.legendre.leggauss(ns); s, ws = (s+1)/2, ws/2
    g, wg = np.polynomial.legendre.leggauss(q)
    X = 36.0; edges = np.linspace(0, X, panels+1); d = X/panels/2
    x = (edges[:-1, None] + d*(g+1)).ravel(); wx = np.tile(wg*d, panels)
    a = np.exp(-x)                          # logarithmic widths of the interval
    S, U = np.meshgrid(s, s, indexing="ij"); W = np.outer(ws, ws)
    r = np.zeros(kmax+1)
    for A, wi in zip(a, wx):
        B = a[:, None, None]
        u1 = 2*(1-A)*S - 1; u2 = u1 + 2*A
        v1 = 2*(1-B)*U - 1; v2 = v1 + 2*B
        d1 = 1 - e*u1*v1; d2 = 1 - e*u2*v2
        if T:
            Z = 4*T/e; mu = np.log1p(e*4*A*B/(d1*d2))/(e*Z)   # mass of the interval
        else:
            Z = 4.0; mu = A*B*np.ones_like(d1*d2)
        J = 16*A*B*(1-A)*(1-B)/(d1*d2)**2/Z**2*W*(wi*wx)[:, None, None]
        L = np.log1p(-np.minimum(mu, 1-1e-16)); lm = np.log(mu)
        for k in range(kmax+1):
            r[k] += (J*np.exp(gammaln(N+1) - gammaln(k+1) - gammaln(N-1-k) + k*lm + (N-2-k)*L)).sum()
    return r

if __name__ == "__main__":
    for N in (20000, 200000):
        flat = mean_Nk(N, 0)
        for T in (1.0, -1.0):
            diff = (mean_Nk(N, T) - flat)/N
            print(f"N={N} Theta={T:+.0f}  k=0,1,2: " + "  ".join(f"{z:+.5f}" for z in diff)
                  + f"   limit {-closed_form(abs(T)):+.5f}", flush=True)
