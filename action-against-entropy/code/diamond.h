// Common to small_posets.cpp and cell_volume.cpp: densities in the diamond |t| + r < 1.
// kind 0: constant curvature, R = 12a. 1: 1 + a t^2. 2: 1 + a r^2. 3, 4, 5: 1 + a cos(pi x), cos(2 pi x), cos(4 pi x).
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef double D;
struct Rng{mt19937_64 g;Rng(uint64_t s):g(s*7919+13){} D u(){return (g()>>11)*0x1p-53;}};
struct P{D t,x,y,z;};
struct Den{int m;D a;D top; // m0 dS K=a; m1 1+a t^2; m2 1+a r^2; m3 1+a cos(pi x) ; m4 cos 2pi x; m5 cos 4pi x
 Den(int m,D a):m(m),a(a){top=m==0?pow(1-fabs(a)/4,-4):1+max(a,0.); if(m>=3)top=1+fabs(a);}
 D f(const P&p)const{D r2=p.x*p.x+p.y*p.y+p.z*p.z;switch(m){case 0:return pow(1-a/4*(p.t*p.t-r2),-4);case 1:return 1+a*p.t*p.t;case 2:return 1+a*r2;case 3:return 1+a*cos(M_PI*p.x);case 4:return 1+a*cos(2*M_PI*p.x);default:return 1+a*cos(4*M_PI*p.x);}}
 // sample flat diamond exactly, then reject; for dS near K=4 use t-dependent envelope
 P s(Rng&r)const{for(;;){D h=pow(r.u(),0.25);D w=1; D t;
   if(m==0&&a>2.8){ // proposal in h: density ~ h^3/(1-a/4(1-h)^2)^4 envelope via grid-free rejection from log-ish: h=eps*(((1+1/eps))^u-1)
     D e=1-a/4; D u=r.u();h=e*(pow(1+1/e,u)-1);t=1-h; D q=1-a/4*t*t; D prop=1/(h+e); D c=h*h*h/(q*q*q*q)/prop; w=c/4.0; if(w>1){fprintf(stderr,"env %g\n",w);}
     if(r.u()>w)continue;}
   t=1-h;if(r.u()<.5)t=-t;D X,Y,Z;do{X=2*r.u()-1;Y=2*r.u()-1;Z=2*r.u()-1;}while(X*X+Y*Y+Z*Z>1);P p{t,h*X,h*Y,h*Z};
   if(m==0&&a>2.8){D q0=pow(1-a/4*t*t,-4);if(r.u()*q0<f(p))return p;}
   else if(r.u()*top<f(p))return p;}}
};
inline int rel(const P&a,const P&b){D t=b.t-a.t,x=b.x-a.x,y=b.y-a.y,z=b.z-a.z;return t*t>x*x+y*y+z*z?(t>0?1:-1):0;}
inline bool in(const P&p){D q=1-fabs(p.t);return q>0&&p.x*p.x+p.y*p.y+p.z*p.z<q*q;}
inline D Zn(const Den&d){Rng r(5);Den f(0,0);D s=0;int N=6000000;for(int i=0;i<N;i++)s+=d.f(f.s(r));return s/N*2*M_PI/3;} // volume of flat = 2pi/3
