// One-point estimate: mean of -ln of the volume in which one point can move without changing its relations to k others.
//   g++ -O3 -march=native -fopenmp cell_volume.cpp -o cell_volume
//   for K in 0 -1 1 2 2.6 3.5 3.9; do ./cell_volume 0 $K 20000 100000 256; done   (kind, a, samples, trial moves, k)
// About 5 minutes each on 2 cores. The table shows the differences from K = 0, with errors of 0.02 to 0.04.
#include "diamond.h"
int main(int c,char**A){Den d(atoi(A[1]),atof(A[2]));int R=atoi(A[3]),N=atoi(A[4]);D Z=Zn(d);printf("m%d a=%g V=%.4f RsqrtV=%.3f |",d.m,d.a,Z,d.m==0?12*d.a*sqrt(Z):0);
 for(int q=5;q<c;q++){int k=atoi(A[q]);D S=0,S2=0,T=0;
 #pragma omp parallel for reduction(+:S,S2,T) schedule(dynamic,16)
 for(int m=0;m<R;m++){Rng r(m*1000003ull+k);P x=d.s(r);vector<P>o(k);vector<int>s(k);for(int i=0;i<k;i++){o[i]=d.s(r);s[i]=rel(x,o[i]);}
  D sm=.03/(k+1),sM=2,L=log(sM/sm),W=0;
  for(int n=0;n<N;n++){D h=sm*exp(L*(n+r.u())/N);P y{x.t+h*(2*r.u()-1),x.x+h*(2*r.u()-1),x.y+h*(2*r.u()-1),x.z+h*(2*r.u()-1)};if(!in(y))continue;bool ok=1;
   for(int i=0;i<k;i++)if(rel(y,o[i])!=s[i]){ok=0;if(i){int j=i/2;swap(o[i],o[j]);swap(s[i],s[j]);}break;}
   if(ok){D rr=max({fabs(y.t-x.t),fabs(y.x-x.x),fabs(y.y-x.y),fabs(y.z-x.z),sm});W+=d.f(y)*64*L/(pow(rr,-4)-pow(sM,-4));}}
  D v=-log(W/N/Z);S+=v;S2+=v*v;}
 S/=R;printf(" k%d %.3f(%.3f)",k,S,sqrt((S2/R-S*S)/R));fflush(stdout);}
 puts("");}
