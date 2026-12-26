"""Exact identity for the 2d Benincasa-Dowker combination E = <N - 2 N0 + 4 N1 - 2 N2>, any N >= 2:

    E = 1 - N(N-1) [ int H^2 M (1-H)^(N-2) dy  +  int int h(y) V^2 L Theta''(V) dx dy ]

H: distribution function of h, V: mass of the interval [x,y], M = d_u d_v ln H (at y),
L = d_u d_v ln V (at x), Theta''(w) = 3 f' + w f'', f = (1-w)^(N-2).
Checked with a non-symmetric polynomial density, where Gauss quadrature converges very fast."""
import numpy as np, sympy as sp
u, v, a, b, s, t = sp.symbols("u v a b s t")          # x = (u,v), y = (a,b)
h = lambda p, q: (1 + sp.Rational(1, 2)*p*q + sp.Rational(1, 3)*p**2*q - sp.Rational(1, 4)*p*q**2)
Z = sp.integrate(h(u, v), (u, 0, 1), (v, 0, 1))
hh = h(u, v)/Z
H = sp.expand(sp.integrate(h(s, t)/Z, (s, 0, u), (t, 0, v)))
at = lambda p, q: H.subs({u: p, v: q}, simultaneous=True)
F = sp.cancel(sp.expand(at(a, b) - at(u, b) - at(a, v) + at(u, v))/((a-u)*(b-v)))   # V = (a-u)(b-v) F
F0 = sp.cancel(H/(u*v))
mixed = lambda G: sp.diff(G, u, v)/G - sp.diff(G, u)*sp.diff(G, v)/G**2
fh, fH, fF = (sp.lambdify(z, e, "numpy") for z, e in (((u, v), hh), ((u, v), H), ((u, v, a, b), F)))
fL, fM = sp.lambdify((u, v, a, b), mixed(F), "numpy"), sp.lambdify((u, v), mixed(F0), "numpy")
h4 = sp.log(hh)
limit = 1 + float((h4.subs({u: 0, v: 0}) + h4.subs({u: 1, v: 1}) - h4.subs({u: 0, v: 1}) - h4.subs({u: 1, v: 0})))/2

def both_sides(N, q):
    x, w = np.polynomial.legendre.leggauss(q); x, w = (x+1)/2, w/2
    A, B, P, Q = np.meshgrid(x, x, x, x, indexing="ij")            # x = (A P, B Q) lies below y = (A, B)
    W = np.einsum("i,j,k,l->ijkl", w, w, w, w)*A*B
    U_, V_ = A*P, B*Q
    V = (A-U_)*(B-V_)*fF(U_, V_, A, B); n = N-2
    f, f1, f2 = (1-V)**n, -n*(1-V)**(n-1), n*(n-1)*(1-V)**(n-2)
    pair = W*fh(U_, V_)*fh(A, B)
    lhs = N + N*(N-1)*(pair*(-2*f + 4*n*V*(1-V)**(n-1) - n*(n-1)*V**2*(1-V)**(n-2))).sum()
    G, K = np.meshgrid(x, x, indexing="ij"); Hy = fH(G, K)
    t1 = (np.outer(w, w)*Hy**2*fM(G, K)*(1-Hy)**n).sum()
    t2 = (W*fh(A, B)*V**2*fL(U_, V_, A, B)*(3*f1 + V*f2)).sum()
    return lhs, 1 - N*(N-1)*(t1 + t2)

if __name__ == "__main__":
    for N in (4, 10, 40, 160):
        l, r = both_sides(N, 40)
        print(f"N={N:4d}  definition {l:.12f}   identity {r:.12f}   difference {l-r:.1e}")
    print(f"limit N -> infinity: {limit:.6f}")
