"""Mean number of links at the tip of a causal diamond of proper time 1 in an exact vacuum plane wave
(x''=-k x, y''=+k y), in Brinkmann coordinates, where everything reduces to low-dimensional integrals.
E: the definition. AC1: A and C of the theorem. Shows that the remainder falls as 1/sqrt(rho) with no logarithm."""
import numpy as np
from scipy.special import erf, expm1
pi=np.pi; ge=np.euler_gamma; uz=Vz=2**-.5
X,W=np.polynomial.legendre.leggauss(60); X=(X+1)/2; W=W/2
def ss(z): return np.sinc(z/pi)*np.where(np.abs(z)<1e-4,1+z*z/6,np.sinh(z)/np.where(z==0,1,z)) # sin*sinh/z^2
def g(a,u,k):   # sqrt(sin a sin b sinh a sinh b/(k sin u sinh u)) = 1/sqrt det M
    r=np.sqrt(k); b=u-a; return a*b/u*np.sqrt(ss(r*a)*ss(r*b)/ss(r*u))
def kap(u,k): # normalised to 1 in flat space
    u=np.asarray(u,float)[...,None]; return 6*np.sum(W*g(u*X,u,k)/u,-1)
def D(U,k): return ss(np.sqrt(k)*U)
def panels(e): 
    q=np.concatenate([(e[i+1]-e[i])*X+e[i] for i in range(len(e)-1)]); w=np.concatenate([(e[i+1]-e[i])*W for i in range(len(e)-1)]); return q,w
def E(rho,k):
    U,w=panels(np.r_[0,np.geomspace(1e-9,uz,60)]) 
    lam=rho*pi*U**2*kap(U,k)/6*Vz**2; s=np.sqrt(lam)
    H=np.where(lam<1e-5,.5-lam/12,.5*np.sqrt(pi)*erf(s)/np.where(s==0,1,s)+expm1(-lam)/(2*lam))
    return rho*2*pi*Vz**2*np.sum(w*g(U,uz,k)*H)
def AC1(k): 
    U,w=panels(np.linspace(0,uz,9)); K=kap(U,k); G=g(U,uz,k)
    A=pi**1.5*Vz*np.sum(w*G/np.sqrt(pi*K/6)/U)
    C=-6-3*ge-3*np.log(pi/12)+3*np.log(2)-6*np.sum(w*(G/(K*U*U)-1/U)); return A,C
for k in (1e-12,4,9,16):
    A,C=AC1(k); rh=10.**np.arange(4,9)
    res=np.array([(E(x,k)-A*x**.5+3*np.log(x)-C)*x**.5 for x in rh])
    r=np.geomspace(1e3,1e7,25); y=np.array([E(x,k) for x in r])
    N=np.c_[r**-.5,np.log(r)*r**-.5,1/r,np.log(r)/r,r**-1.5]; z=y-A*r**.5+3*np.log(r)-C
    f=np.linalg.lstsq(N/N.max(0),z,rcond=None)[0]/N.max(0)
    M=np.c_[r**.5,np.log(r),r**0,r**-.5,np.log(r)*r**-.5,1/r,r**-1.5]
    g0=np.linalg.lstsq(M/M.max(0),y,rcond=None)[0]/M.max(0)
    print(f"k={k:g} A={A:.6f} C={C:.6f} free ln rho: {g0[1]:.6f} | remainder*sqrt(rho), rho=1e4..1e8:",np.round(res,4),f"| ln rho/sqrt(rho): {f[1]:.5f}")
