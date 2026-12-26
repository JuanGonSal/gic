"""Uniform density with the band 1 < u+v < 1+delta removed: links exceed the flat value,
so the theorem needs a density bounded away from zero. Predicted excess: -I + (pi/2) rho delta (1-delta)."""
import numpy as np
rng = np.random.default_rng(21)

def links(u, v):
    v = v[np.argsort(u)]; t = 0
    for i in range(len(v)-1):
        w = v[i+1:]; w = w[w > v[i]]
        if len(w):
            m = np.minimum.accumulate(w); t += 1 + (m[1:] < m[:-1]).sum()
    return t

def sample(N, d):
    x = rng.random((4*N, 2)); s = x.sum(1)
    return x[~((s > 1) & (s < 1+d))][:N].T

def mutual_information(d, n=2000):
    g = (np.arange(n)+.5)/n; X, Y = np.meshgrid(g, g, indexing="ij")
    H = 1.0*~((X+Y > 1) & (X+Y < 1+d)); H /= H.mean()
    return (H*np.log(np.maximum(H, 1e-300)/(H.mean(1, keepdims=True)*H.mean(0, keepdims=True)))).mean()

if __name__ == "__main__":
    d, N, runs = 0.3, 5000, 60
    rho = 1/(1 - (.5 - (1-d)**2/2))
    z = np.array([links(*sample(N, d))/N for _ in range(runs)])
    f = np.array([links(rng.random(N), rng.random(N))/N for _ in range(runs)])
    I = mutual_information(d); extra = np.pi/2*rho*d*(1-d)
    print(f"-I = {-I:+.3f}, gap term = {extra:+.3f}, predicted excess = {extra-I:+.3f}")
    print(f"sprinkled excess, N={N}: {z.mean()-f.mean():+.3f} +- {np.hypot(z.std(), f.std())/runs**.5:.3f}")
