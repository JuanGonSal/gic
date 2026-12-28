"""Mean number of links of the first element of a 1+1 de Sitter interval of proper time tau (curvature radius 1).
Compares ln N + gamma + ln[eps/(Theta (1+eps)^2)] with the exact mean at finite N and with random sprinklings.
tau = 5 is the case simulated by Bolognesi and Lamb, arXiv:1407.1649, figure 9."""
import numpy as np
tau = 5.0
eps = np.tanh(tau/4)**2; Theta = np.arctanh(eps)
term = np.log(eps/(Theta*(1+eps)**2))

def exact_mean(N, panels=60, q=16):
    g, w = np.polynomial.legendre.leggauss(q); X = 40.0; d = X/panels/2
    t = (np.linspace(0, X, panels+1)[:-1, None] + d*(g+1)).ravel(); w = np.tile(w*d, panels)
    a, b = np.meshgrid(2*np.exp(-t), 2*np.exp(-t), indexing="ij")          # distances to the lower corner
    U, V = a-1, b-1; Z = 4*Theta/eps
    H = np.log1p(eps*a*b/((1-eps)*(1-eps*U*V)))/(eps*Z)
    H = np.minimum(H, 1-1e-15)
    return N*(np.outer(w, w)*a*b/(1-eps*U*V)**2/Z*np.exp((N-1)*np.log1p(-H))).sum()

def sprinkled(N, runs, rng):
    out = []
    for _ in range(runs):
        t = np.tanh(Theta*(2*rng.random(N)-1))
        z = 1/(1+t) + (1/(1-t) - 1/(1+t))*rng.random(N)
        v = ((1-1/z)/t)[np.argsort(t)]
        m = np.minimum.accumulate(v); out.append(1 + (m[1:] < m[:-1]).sum())
    return np.mean(out), np.std(out)/runs**.5

if __name__ == "__main__":
    rng = np.random.default_rng(7)
    print(f"curvature term = {term:.4f}")
    for N in (500, 1000, 2000, 3000):
        m, s = sprinkled(N, 20000, rng)
        print(f"N={N}: formula {np.log(N)+np.euler_gamma+term:.4f}  exact mean {exact_mean(N):.4f}  sprinkled {m:.3f} +- {s:.3f}")
