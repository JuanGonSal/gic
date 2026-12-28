"""Limit n -> infinity, at fixed T, of the first-order (Hoeffding) term of the variance of the smeared 4D action
in units of hbar, l = reduced Planck length, by Monte Carlo over a flat diamond of volume 1. Prints it for a
Poisson number of points and for a fixed number of points."""
import numpy as np
rng=np.random.default_rng(1); H=(24/np.pi)**.25/2; c=4/6**.5
f=lambda s:np.exp(-s)*(1-9*s+8*s*s-4/3*s**3)
fp=lambda s:np.exp(-s)*(-1+9*s-8*s*s+4/3*s**3-9+16*s-4*s*s)
vol=lambda d:np.pi/24*np.clip(d[...,0]**2-(d[...,1:]**2).sum(-1),0,None)**2
def dia(m,a,b): # uniform in interval a..b by boost of unit diamond
    o=[];k=0
    while k<m:
        q=rng.uniform(-1,1,(2*m*4,4)); q=q[np.sqrt((q[:,1:]**2).sum(1))<1-abs(q[:,0])]; o.append(q);k+=len(q)
    q=np.concatenate(o)[:m]; d=b-a; tau=np.sqrt(d[0]**2-(d[1:]**2).sum()); g=d[0]/tau; bv=d[1:]/tau # gamma*beta
    q=q*tau/2; bx=q[:,1:]@bv
    t=g*q[:,0]+bx; x=q[:,1:]+np.outer(bx/(1+g)+q[:,0],bv)
    return (a+b)/2+np.c_[t,x]
p=np.array([-H,0,0,0]);q=-p
Ts=np.array([1,3,10,30,100.]);NZ=3000;M=60000
z=dia(NZ,p,q);hh=np.zeros((2,NZ,len(Ts)))
for i in range(NZ):
    vp=vol(z[i]-p);vq=vol(q-z[i])
    for k in range(2):
        y=dia(M,p,z[i]);x=dia(M,z[i],q);v=vol(x-y);a=vol(z[i]-y);b=vol(x-z[i])
        for j,T in enumerate(Ts):
            hh[k,i,j]=c*T**.5*(1-T*vp*f(T*a).mean()-T*vq*f(T*b).mean()-T*T*vp*vq*fp(T*v).mean())
# S=c sqrt(eps)(n-eps sum f): D_z S = c sqrt(eps)(1-...); var= n*E h^2 = c^2 T(...)
e2=(hh[0]*hh[1]);m=hh.mean((0,1))
print("T",Ts);print("Poisson 1st order",e2.mean(0).round(3),"+-",(e2.std(0)/NZ**.5).round(3))
print("mean^2",(m*m).round(3));print("fixed-n 1st order",(e2.mean(0)-m*m).round(3))
print("sqrt(T)*2.5576*ln(T)",(Ts**.5*2.5576*np.log(Ts)).round(2))
