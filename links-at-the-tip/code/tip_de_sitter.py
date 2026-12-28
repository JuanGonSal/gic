"""Mean number of links at the tip of a causal diamond of proper time T in de Sitter space (unit radius).
The theorem predicts a constant 10 L^2 above the flat expression with the same L = tanh(T/2)."""
import numpy as np
k=4*np.pi/3
def V(t):
    X=t/2;return k*np.where(X<.05,X**4/2-X**6/3+11*X**8/60-1320/14175*X**10,2*np.log(np.cosh(X))-np.tanh(X)**2)
g,wg=np.polynomial.legendre.leggauss(14)
def panels(b,n):
    e=np.unique(np.concatenate([[0],b*np.geomspace(1e-6,.5,n),b*(1-np.geomspace(.5,1e-7,n)),[b]]));d=np.diff(e)/2
    return (e[:-1,None]+d[:,None]*(g+1)).ravel(),(d[:,None]*wg).ravel()
def coshm1(t,ta): # (cosh t cosh ta -1)/(sinh sinh) - 1 = (cosh(t-ta)-1)/(sinh t sinh ta)
    return 2*np.sinh((t-ta)/2)**2/(np.sinh(t)*np.sinh(ta))
def ang(t,ta):
    q=coshm1(t,ta);z=np.sqrt(q*(q+2));chi=np.log1p(q+z)
    return np.pi*np.where(chi<1e-2,8*chi**3/6+32*chi**5/120,2*(1+q)*z-2*chi)
def links(T,rho):
    t,w=panels(T,60); return rho*(w*np.exp(-rho*V(t))*np.sinh(t)**3*ang(T,t)).sum()
for T in (1.,2.):
    L=np.tanh(T/2)
    for r in (1e5,1e7,1e9):
        x=links(T,r)-np.pi*6**.5*r**.5*L*L+3*(np.log(2*np.pi*r*L**4/3)+np.euler_gamma)
        print(f"T={T} rho={r:g} excess/L^2={x/L**2:.5f} (10) remainder={x-10*L*L:.5f} R term={-3*1.5**1.5*np.log(r)/r**.5:.5f}")
