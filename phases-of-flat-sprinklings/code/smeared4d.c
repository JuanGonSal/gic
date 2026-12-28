// Smeared 4D action in units of hbar, l = reduced Planck length, exactly n points in a flat diamond. Usage: smeared4d n runs eps1 eps2 ...
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef unsigned long long ull; static inline double rn(ull*s){*s^=*s<<13;*s^=*s>>7;*s^=*s<<17;return (*s>>11)*0x1p-53;}
typedef struct{double t,x,y,z;}P; static int cmp(const void*a,const void*b){double d=((P*)a)->t-((P*)b)->t;return (d>0)-(d<0);}
int main(int c,char**a){int n=atoi(a[1]),R=atoi(a[2]),E=c-3;double ep[16];for(int e=0;e<E;e++)ep[e]=atof(a[3+e]);
 double*F=malloc(sizeof(double)*E*n);for(int e=0;e<E;e++)for(int m=0;m<n;m++){double p=ep[e],q=1-p,k=p/q,M=m;F[m*E+e]=pow(q,m)*(1-9*k*M+8*k*k*M*(M-1)-4./3*k*k*k*M*(M-1)*(M-2));}
 double*out=malloc(sizeof(double)*R*E);int W=(n+63)/64;
 #pragma omp parallel
 {P*p=malloc(sizeof(P)*n);ull*f=malloc(8L*n*W),*b=malloc(8L*n*W);long*h=malloc(8*n);
 #pragma omp for schedule(dynamic,1)
 for(int r=0;r<R;r++){ull s=88172645463325252ULL^((ull)(r+7)*0x9E3779B97F4A7C15ULL)^((ull)n<<40);for(int i=0;i<20;i++)rn(&s);
  for(int i=0;i<n;){double t=2*rn(&s)-1,x=2*rn(&s)-1,y=2*rn(&s)-1,z=2*rn(&s)-1;if(sqrt(x*x+y*y+z*z)<1-fabs(t)){p[i++]=(P){t,x,y,z};}}
  qsort(p,n,sizeof(P),cmp);memset(f,0,8L*n*W);memset(b,0,8L*n*W);memset(h,0,8*n);
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){double t=p[j].t-p[i].t,x=p[j].x-p[i].x,y=p[j].y-p[i].y,z=p[j].z-p[i].z;if(t*t>x*x+y*y+z*z){f[(long)i*W+j/64]|=1ULL<<(j%64);b[(long)j*W+i/64]|=1ULL<<(i%64);}}
  for(int i=0;i<n;i++){ull*fi=f+(long)i*W;for(int j=i+1;j<n;j++)if(fi[j/64]>>(j%64)&1){ull*bj=b+(long)j*W;int m=0;for(int w=i/64;w<=j/64;w++)m+=__builtin_popcountll(fi[w]&bj[w]);h[m]++;}}
  for(int e=0;e<E;e++){double t=0;for(int m=0;m<n;m++)t+=h[m]*F[m*E+e];out[r*E+e]=4/sqrt(6)*sqrt(ep[e])*(n-ep[e]*t);}}}
 for(int r=0;r<R;r++){for(int e=0;e<E;e++)printf("%.10g ",out[r*E+e]);puts("");}}
