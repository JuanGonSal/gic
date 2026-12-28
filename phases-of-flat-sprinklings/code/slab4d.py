"""Slab [0,H] x T^3 of flat 4D spacetime: no joint, two spacelike faces.
Units: smoothing length = 1, density 1/eps. Mean effect on the action of adding
one point at depth d is c*sqrt(eps)*g(d), with
  g = 1 - int_past F(V) - int_future F(V) - int int F'(V),   c = 4/sqrt(6).
Prints g far from the second face, c^2 int g^2 per face, and the predicted
variance at a fixed number of points for the slabs simulated by slab4d.c.

  gcc -O3 -march=native -fopenmp slab4d.c -o slab4d -lm
  ./slab4d 1000 8000 1      (points, sprinklings, H; the side is 2H)
  python3 slab4d.py         (about 1 minute)
"""
import numpy as np
c = 4/6**.5; K = np.pi/24                      # interval volume = K tau^4
F  = lambda s: np.exp(-s)*(1-9*s+8*s*s-4/3*s**3)
Fp = lambda s: np.exp(-s)*(-10+25*s-12*s*s+4/3*s**3)

def panels(a, b, h, n):
    if b <= a: return np.zeros(0), np.zeros(0)
    e = np.linspace(a, b, max(1, int(np.ceil((b-a)/h)))+1); x, w = np.polynomial.legendre.leggauss(n)
    d = (e[1:]-e[:-1])[:, None]
    return (e[:-1, None]+d*(x+1)/2).ravel(), (d*w/2).ravel()

TM = 4.4; X, W = panels(0, 1, .1, 16)
def cone(t):
    """proper time, radius and weight 4 pi r^2 dr at time separation t"""
    big = (t <= TM)[:, None]; t = t[:, None]; s, k = np.sin(np.pi*X/2), np.cos(np.pi*X/2)
    tau = np.where(big, t*s, TM*X); r = np.where(big, t*k, np.sqrt(np.maximum(t*t-tau*tau, 0)))
    return tau, r, 4*np.pi*r*tau*np.where(big, t*k*np.pi/2, TM)*W

def lens(a, b, r, tau):
    """volume of the intersection of balls of radii a and b at distance r"""
    t = a+b; m = np.minimum(a, b)
    v = np.pi*(tau**2/(t+r))**2*(r*r+2*r*t-3*(a-b)**2)/(12*np.maximum(r, 1e-300))
    return np.where(r <= abs(a-b), 4/3*np.pi*m**3, v)

def one(d):
    t, w = panels(0, d, .05, 6); tau, r, q = cone(t)
    return (w[:, None]*q*F(K*tau**4)).sum()

def pairs(a, b, d, H):
    t, w = panels(a, b, .05, 6); x, wx = np.polynomial.legendre.leggauss(6); tot = 0.
    for i in range(0, len(t), 400):
        T = t[i:i+400]; tau, r, q = cone(T); T = T[:, None]
        lo, hi = np.maximum(0, T-(H-d)), np.minimum(d, T)
        A, B, v = np.clip((T-r)/2, lo, hi), np.clip((T+r)/2, lo, hi), 0.
        for p, u in ((lo, A), (A, B), (B, hi)):
            for xi, wi in zip((x+1)/2, wx/2):
                s = p+(u-p)*xi; v = v+wi*(u-p)*lens(s, T-s, r, tau)
        tot += (w[i:i+400, None]*q*Fp(K*tau**4)*v).sum()
    return tot

def g(d, H):
    d = min(d, H-d)
    return 1-one(d)-one(H-d)-pairs(0, d, d, H)-pairs(d, H-d, d, H)-pairs(H-d, H, d, H)

if __name__ == "__main__":
    for d in (.5, .7, 1, 1.5, 2, 3, 4, 5, 6, 8, 10): print(f"g({d}) = {g(d, 40):.5f}")
    y, w = panels(0, 10, .5, 6); G = np.array([g(d, 40) for d in y])
    print("c^2 int g^2 per face:", c*c*(w*G*G).sum(), " beyond depth 2:", c*c*(w*G*G)[y > 2].sum(), " beyond 3:", c*c*(w*G*G)[y > 3].sum())
    for H in (1, 1.3):
        y, w = panels(0, H/2, .25, 8); G = np.array([g(d, H) for d in y]); a, b = 2*(w*G*G).sum(), 2*(w*G).sum()
        print(f"H = {H}: variance {c*c*8*H**3*a:.3f} (Poisson), {c*c*8*H**3*(a-b*b/H):.3f} (fixed number)")
