// Response of the mean smeared 4D action to a slowly varying conformal factor.
// Density 1 + alpha*delta(t), delta = exp(-t^2/2w^2), on the slab [-D,D] x R^3 with the light cones of flat space;
// smoothing length 1. Prints g/alpha at time t0 and its ratio to delta''. Einstein-Hilbert: 1.5*sqrt(6)/16 = 0.22964.
//   gcc -O3 -march=native -fopenmp curvature_response.c -o curvature_response -lm
//   for w in 3 5 8 12 20 30 45; do ./curvature_response $w 0 $((7*w)) .3; done
// The number of panels in proper time (optional fifth argument, default 24) matters: with 10 the result is wrong for large w.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>
#define NG 6
static const double gx[NG]={0.03376524289842397,0.16939530676686776,0.38069040695840156,0.6193095930415985,0.8306046932331322,0.966234757101576},gw[NG]={0.08566224618958517,0.1803807865240693,0.23395696728634552,0.23395696728634552,0.1803807865240693,0.08566224618958517};
int NP=24; double w,D,h; static double F0(double s){return exp(-s)*(1-9*s+8*s*s-4./3*s*s*s);}
static double F1(double s){return exp(-s)*(-10+25*s-12*s*s+4./3*s*s*s);} static double F2(double s){return exp(-s)*(35-49*s+16*s*s-4./3*s*s*s);}
static double dl(double e){return exp(-e*e/(2*w*w));}
static double lens(double a,double b,double r,double tau){double t=a+b,m=a<b?a:b;if(r<=fabs(a-b))return 4./3*M_PI*m*m*m;double q=tau*tau/(t+r);return M_PI*q*q*(r*r+2*r*t-3*(a-b)*(a-b))/(12*r);}
// V1: integral of delta times the slice volume; the lower end is at time t0
static double V1(double t0,double t,double r,double tau){double k[4]={0,(t-r)/2,(t+r)/2,t},S=0;for(int j=0;j<3;j++){double a=fmax(k[j],-7*w-t0),b=fmin(k[j+1],7*w-t0);if(b<=a)continue;int m=ceil((b-a)/w);double H=(b-a)/m;for(int i=0;i<m;i++)for(int g=0;g<NG;g++){double x=a+(i+gx[g])*H;S+=gw[g]*H*dl(t0+x)*lens(x,t-x,r,tau);}}return S;}
int main(int c,char**a){w=atof(a[1]);double e0=atof(a[2]);D=atof(a[3]);h=atof(a[4]);if(c>5)NP=atoi(a[5]);const double K=M_PI/24,TM=4.4;double dp=e0+D,df=D-e0;
 // panels in t, split at dp and df
 double k[4]={0,fmin(dp,df),fmax(dp,df),2*D};int nt=0;double*T=malloc(8*4000000),*Wt=malloc(8*4000000);
 for(int j=0;j<3;j++){double L=k[j+1]-k[j];if(L<1e-12)continue;int m=ceil(L/h);for(int i=0;i<m;i++)for(int g=0;g<NG;g++){T[nt]=k[j]+(i+gx[g])*L/m;Wt[nt++]=gw[g]*L/m;}}
 double A=0,B=0;
 #pragma omp parallel for schedule(dynamic,8) reduction(+:A,B)
 for(int it=0;it<nt;it++){double t=T[it];for(int ip=0;ip<NP;ip++)for(int g=0;g<NG;g++){double X=(ip+gx[g])/NP,W=gw[g]/NP,tau,r,dt;if(t<=TM){tau=t*sin(M_PI*X/2);r=t*cos(M_PI*X/2);dt=r*M_PI/2*W;}else{tau=TM*X;r=sqrt(t*t-tau*tau);dt=TM*W;}
   double q=Wt[it]*4*M_PI*r*tau*dt,V=K*tau*tau*tau*tau,f0=F0(V),f1=F1(V),f2=F2(V);
   if(t<=df)A+=q*(dl(e0+t)*f0+f1*V1(e0,t,r,tau)); if(t<=dp)A+=q*(dl(e0-t)*f0+f1*V1(e0-t,t,r,tau));
   double lo=fmax(0,t-df),hi=fmin(dp,t),kk[4]={lo,fmin(hi,fmax(lo,(t-r)/2)),fmin(hi,fmax(lo,(t+r)/2)),hi};
   for(int j=0;j<3;j++){double L=kk[j+1]-kk[j];if(L<1e-13)continue;int m=ceil(L/w);for(int i=0;i<m;i++)for(int u=0;u<NG;u++){double s=kk[j]+(i+gx[u])*L/m;B+=q*gw[u]*L/m*lens(s,t-s,r,tau)*((dl(e0-s)+dl(e0-s+t))*f1+f2*V1(e0-s,t,r,tau));}}}}
 double G=-A-B,z=e0/w,d2=(z*z-1)/(w*w)*dl(e0);printf("w=%g t0=%g D=%g h=%g g/alpha=%.7f  delta''=%.6f  ratio=%.4f\n",w,e0,D,h,G,d2,d2?G/d2:NAN);}
