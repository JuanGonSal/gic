"""Changes of entropy per point, 4D, relative to the flat diamond. Needs ./entropy (see entropy.c).
  python3 entropy_tables.py          n = 256, about 35 minutes on 2 cores
  python3 entropy_tables.py quick    n = 64, about 2 minutes; the values are smaller
"""
import subprocess, sys, tempfile, os, numpy as np
quick = "quick" in sys.argv; n = 64 if quick else 256; tmp = tempfile.mkdtemp()
def run(name, M, mode, a, k, seed):
    f = os.path.join(tmp, name); subprocess.run(["./entropy", "4", str(n), str(M), "300", "60", str(mode), str(a), str(k), str(seed), f], check=True, stdout=subprocess.DEVNULL)
    D = np.loadtxt(f); H = D[1:, 0]; A = np.c_[np.ones(len(H)), D[1:, 1:]-D[0, 1:]]       # control variables with known means
    b = np.linalg.lstsq(A, H, rcond=None)[0]
    return b[0], np.std(H-A@b)/(len(H)-5)**.5, D[0, 0]
h0, e0, _ = run("flat", 150, 0, 0, 0, 11)
pi = np.pi
rows = [("K = %g" % K, 7, 1, K, 30+i) for i, K in enumerate((-1, .5, 1, 2, 2.6))]
rows += [("1 + 3t^2", 3, 1, 0, 18), ("1 + 2r^2", 4, 1, 0, 16), ("1 + .9 cos 4 pi x", 1, .9, 4*pi, 14), ("1 - .9 cos 4 pi x", 1, -.9, 4*pi, 15)]
R = {}
for name, mode, a, k, seed in rows:
    h, e, kl = run("x", 80, mode, a, k, seed); R[name] = (h-h0, kl)
    print(f"{name:20s} dH/n = {(h-h0)/n:7.3f} +- {np.hypot(e, e0)/n:.3f}   -int rho ln rho = {-kl/n:.3f}", flush=True)
p, q = R["1 + .9 cos 4 pi x"], R["1 - .9 cos 4 pi x"]
print("wavelength 1/2, average over the sign, divided by -n int rho ln rho:", round(-(p[0]+q[0])/(p[1]+q[1]), 2))
