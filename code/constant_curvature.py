"""Mutual information I(Theta) of a 1+1 de Sitter / anti-de Sitter interval, Theta = R V / 16.
Compares the closed form with direct quadrature of the definition."""
import numpy as np
from scipy.integrate import quad

def closed_form(T):
    f = lambda t: t/np.tanh(t) - np.log(np.cosh(t)) if t else 1.0
    return np.log(T/np.tanh(T)) - 2 + 2/T*quad(f, 0, T, epsabs=1e-13)[0]

def direct(T, n=400):
    e = np.tanh(T)
    x, w = np.polynomial.legendre.leggauss(n)
    Z = 4*T/e
    h = (1 - e*np.outer(x, x))**-2/Z        # joint density on [-1,1]^2
    g = 2/(1 - e*e*x*x)/Z                   # marginal
    return (np.outer(w, w)*h*np.log(h/np.outer(g, g))).sum()

if __name__ == "__main__":
    print("Theta   closed form   direct (+Theta)  direct (-Theta)  2 Theta^2/9")
    for T in (0.2, 0.5, 1.0, 2.0, 3.0):
        print(f"{T:4.1f}  {closed_form(T):.10f}  {direct(T):.10f}  {direct(-T):.10f}  {2*T*T/9:.6f}")
