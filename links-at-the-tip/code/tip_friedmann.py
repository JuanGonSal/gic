"""Mean number of links at the tip of a causal diamond, metric Omega(t)^2 times flat, Omega = 1 + s t + CC t^2.
E: direct quadrature of the definition. pred: A and C of the theorem, from the geometry of the light cone.
Prints A, C predicted, C fitted, and the fitted coefficient of ln(rho) and of ln(rho)/sqrt(rho)."""
import numpy as np, mpmath as mp
from math import comb,factorial as f
mp.mp.dps=40
CC=0.   # coefficient of t^2 in the scale factor
def mom(k):
    out=[]
    for j in range(k+1):
        m=k-j; I=mp.mpf(f(2*j)*f(2*m+3))/f(2*j+2*m+4)
        out.append(comb(2*k,2*j)*12*I/((2*m+1)*(2*m+3))/4**k)
    return out
MO=[mom(k) for k in range(5)]; MF=[[float(x) for x in m] for m in MO]
def W(t,r,a,s):
    """volume of the interval from the tip to (t,r) divided by its flat value"""
    m=[a+s*t/2+CC*t*t/4, s+CC*t, CC+0*t]; p=[1]
    for _ in range(4):
        q=[0]*(len(p)+2)
        for i,x in enumerate(p):
            for l in range(3): q[i+l]=q[i+l]+x*m[l]
        p=q
    T=MO if isinstance(t,mp.mpf) else MF
    return sum(p[2*k]*sum(T[k][j]*t**(2*j)*r**(2*k-2*j) for j in range(k+1)) for k in range(5))
def gl(n): return np.polynomial.legendre.leggauss(n)
def panels(edges,n):
    x,w=gl(n); e=np.array(edges); h=np.diff(e)/2; m=(e[1:]+e[:-1])/2
    return (m[:,None]+h[:,None]*x).ravel(),(h[:,None]*w).ravel()
def E(rho,a,s,tz,zz,npt=16,nc=32,fac=2.):
    # t>=0 from tip; z=(tz,zz)
    T2=tz*tz-zz*zz; um=tz-zz
    cs,wc=gl(nc) if zz else (np.array([0.]),np.array([2.]))
    ee=[0]+list(um*fac**np.arange(-60/np.log2(fac),1)); 
    U,WU=panels(ee,npt); tot=0
    y,wy=panels([0]+list(fac**np.arange(-60/np.log2(fac),1)),npt)
    for c,w in zip(cs,wc):
        vm=(T2-U*(tz+zz*c))/(tz-zz*c-U)
        v=U[:,None]+(vm-U)[:,None]*y; u=U[:,None]
        t=(u+v)/2;r=(v-u)/2
        V=np.pi/24*(u*v)**2*W(t,r,a,s)
        f=r*r*(a+s*t+CC*t*t)**4*np.exp(-rho*V)
        tot+=w*np.sum(WU*(vm-U)*(f@wy))
    return rho*2*np.pi*tot/2
# ---- prediction
xg,wg=np.polynomial.legendre.leggauss(20)
def glmp(n):
    out=[]
    for x0 in xg0(n):
        x=mp.mpf(x0)
        for _ in range(4):
            p0,p1=mp.mpf(1),x
            for k in range(2,n+1): p0,p1=p1,((2*k-1)*x*p1-(k-1)*p0)/k
            d=n*(x*p1-p0)/(x*x-1); x-=p1/d
        out.append((( x+1)/2,1/((1-x*x)*d*d)))
    return out
def xg0(n): return np.polynomial.legendre.leggauss(n)[0]
G=glmp(24)
class Geo:
    def __init__(S,a,s): S.a=mp.mpf(a);S.s=mp.mpf(s);S.memo={}
    def tr(S,q,p):
        """conformal t,r and jacobian for tangent vector q l+p lbar (comoving frame)"""
        a,s=S.a,S.s;P=a*(q-p);k=4*q*p
        def I(t):
            F=R=Fq=Fp=Rq=Rp=mp.mpf(0)
            for x,w in G:
                O2=(a+s*t*x+CC*(t*x)**2)**2; X=P*P+k*O2; h=1/mp.sqrt(X); h3=-h/X/2
                Xq=2*P*a+4*p*O2; Xp=-2*P*a+4*q*O2
                w=w*t
                F+=w*O2*h;R+=w*P*h;Fq+=w*O2*h3*Xq;Fp+=w*O2*h3*Xp
                Rq+=w*(a*h+P*h3*Xq);Rp+=w*(-a*h+P*h3*Xp)
            return F,R,Fq,Fp,Rq,Rp
        t=(q+p)/a
        for _ in range(60):
            v=I(t);O2=(a+s*t+CC*t*t)**2;h=1/mp.sqrt(P*P+k*O2)
            dt=(v[0]-1)/(O2*h);t-=dt
            if abs(dt)<mp.mpf(10)**-34:break
        else: raise RuntimeError("newton")
        F,R,Fq,Fp,Rq,Rp=I(t);O2=(a+s*t+CC*t*t)**2;h=1/mp.sqrt(P*P+k*O2);Ft=O2*h
        tq,tp=-Fq/Ft,-Fp/Ft
        return t,R,tq,tp,Rq+P*h*tq,Rp+P*h*tp
    def DK(S,q,p):
        t,r,tq,tp,rq,rp=S.tr(q,p)
        D=(S.a+S.s*t+CC*t*t)**4*r*r*abs(tq*rp-tp*rq)/(2*(q-p)**2)
        kap=((t*t-r*r)/(q*p))**2*W(t,r,S.a,S.s)/96
        return D,kap
    def at0(S,q,g=mp.mpf(1),cperp=None):
        """D,kappa at null pt, frame u' : Y=q l'+p lbar'. comoving: E=q g+p gb, |r|^2=E^2-4qp.
        returns D0,k0,dQ/dp"""
        gb=g if cperp is None else cperp
        h=q*mp.mpf(10)**-6
        vals={}
        for j in(-2,-1,1,2):
            p=j*h; En=q*g+p*gb; r=mp.sqrt(En*En-4*q*p); vals[j]=S.DK((En+r)/2,(En-r)/2)
        ev=lambda f:(4*(f[1]+f[-1])-(f[2]+f[-2]))/6
        D0=ev({j:v[0] for j,v in vals.items()});K0=ev({j:v[1] for j,v in vals.items()})
        Q={j:v[0]/v[1] for j,v in vals.items()}
        return D0,K0,(8*(Q[1]-Q[-1])-(Q[2]-Q[-2]))/(12*h)
def pred(a,s,tz,zz,frame='com',nc=24,nq=12):
    """returns A (coef sqrt rho), C0 = const with -3 ln rho removed, and pieces"""
    S=Geo(a,s);T2=mp.mpf(tz)**2-mp.mpf(zz)**2; tz=mp.mpf(tz);zz=mp.mpf(zz)
    cs=glmp(nc) if (zz or frame=='z') else [(mp.mpf(1)/2,mp.mpf(1))]
    A=C1=C2=C3=mp.mpf(0); T=mp.sqrt(T2); ga,sh=tz/T,zz/T
    qn=glmp(nq)
    for x,w in cs:
        c=2*x-1; w=w*4*mp.pi   # c=cos angle in frame
        if frame=='com': g=gb=mp.mpf(1); cc=c;ccb=-c
        else: # l'=(1,c) in rest frame of z -> comoving energy g, direction cc
            g=ga+sh*c; gb=ga-sh*c; cc=(ga*c+sh)/g
        # endpoint on null ray: comoving direction cc
        t0=T2/(2*(tz-zz*cc)); a_,s_=S.a,S.s
        qc=sum(w_*t0*(a_+s_*t0*x_+CC*(t0*x_)**2)**2 for x_,w_ in G)/a_
        L=qc/g
        # f along (q,p) in frame: need t,r, and direction; use differences
        def edge(q,p):
            En=q*g+p*gb
            pz=(q*(ga*c+sh)+p*(-ga*c+sh)) if frame!='com' else (q-p)*c
            r_=mp.sqrt(En*En-4*q*p); t,r=S.tr((En+r_)/2,(En-r_)/2)[:2]
            return (tz-t)**2-zz**2+2*zz*r*pz/r_-r*r
        h=L*mp.mpf(10)**-7
        assert abs(edge(L,mp.mpf(0)))<1e-25
        d=lambda F:(8*(F(h)-F(-h))-(F(2*h)-F(-2*h)))/(12*h)
        b=-d(lambda e:edge(L,e))/d(lambda e:edge(L+e,mp.mpf(0)))
        for y,v in qn:
            q=L*y; D0,K0,Qp=S.at0(q,g,gb); v=v*L*w
            A+=v*q*D0/mp.sqrt(K0)/2; C2+=v*((6-D0/K0)/(2*mp.pi*q)+Qp/(4*mp.pi))
        D0,K0,_=S.at0(L,g,gb); C3+=w*b*D0/K0/(4*mp.pi)
        C1+=-w*3/(4*mp.pi)*(mp.log(2*mp.pi*L**4/3)+mp.euler)
    return [float(z) for z in(A,C1+C2+C3,C1,C2,C3)]
if __name__=="__main__":
    rh=10.**np.arange(4,10.1,.5); l=np.log(rh)
    for nm,s,c,eta in [("1+0.2t",.2,0.,0.),("1+0.8t",.8,0.,0.),("1+0.8t",.8,0.,.6),("1-0.4t",-.4,0.,.6),
                       ("1+0.5t^2",0.,.5,0.),("1+0.3t+0.4t^2",.3,.4,.5),("1-0.2t",-.2,0.,0.)]:
        CC=c; tz,zz=np.cosh(eta),np.sinh(eta); P=pred(1,s,tz,zz)
        y=np.array([E(r,1,s,tz,zz) for r in rh])-P[0]*rh**.5
        X=np.stack([l,l*0+1,l/rh**.5,rh**-.5,l/rh,1/rh],1); n=np.linalg.norm(X,axis=0)
        cf=np.linalg.lstsq(X/n,y,rcond=None)[0]/n
        z=np.linalg.lstsq((X/n)[:,2:],y+3*l-P[1],rcond=None)[0]/n[2:]
        print(f"Omega={nm:14s} boost={eta} A={P[0]:.9f} C predicted={P[1]:.7f} fitted={cf[1]:.7f} ln rho: {cf[0]:.8f} | ln rho/sqrt(rho): {z[0]:.5f} predicted {-12*c*1.5**1.5/4:.5f}",flush=True)
