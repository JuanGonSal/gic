// Smeared 2D action of n uniform points in a flat diamond. Usage: smeared2d n runs eps1 eps2 ...; one line per run.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef unsigned long long ull; static inline double rn(ull*s){*s^=*s<<13;*s^=*s>>7;*s^=*s<<17;return (*s>>11)*0x1p-53;}
int main(int c,char**a){int n=atoi(a[1]),R=atoi(a[2]),E=c-3;double ep[16];for(int e=0;e<E;e++)ep[e]=atof(a[3+e]);
 double*F=malloc(sizeof(double)*E*n);for(int e=0;e<E;e++)for(int m=0;m<n;m++){double p=ep[e],q=1-p;F[m*E+e]=pow(q,m)*(1-2*p*m/q+p*p*m*(m-1.)/(2*q*q));}
 double*out=malloc(sizeof(double)*R*E);
 #pragma omp parallel
 {int*v=malloc(4*n);int*ft=malloc(4*(n+2));long*h=malloc(8*n);ull s;
 #pragma omp for schedule(dynamic,1)
 for(int r=0;r<R;r++){s=88172645463325252ULL^((ull)(r+1)*0x9E3779B97F4A7C15ULL)^((ull)n<<40);for(int i=0;i<20;i++)rn(&s);
  for(int i=0;i<n;i++)v[i]=i;for(int i=n-1;i>0;i--){int j=rn(&s)*(i+1);int t=v[i];v[i]=v[j];v[j]=t;}
  memset(h,0,8*n);
  for(int i=0;i<n;i++){memset(ft,0,4*(n+2));int x=v[i];
   for(int j=i+1;j<n;j++){int y=v[j];if(y<x)continue;int m=0;for(int k=y-x;k;k&=k-1)m+=ft[k];h[m]++;for(int k=y-x;k<=n;k+=k&-k)ft[k]++;}}
  for(int e=0;e<E;e++){double t=0;for(int m=0;m<n;m++)t+=h[m]*F[m*E+e];out[r*E+e]=2*ep[e]*(n-2*ep[e]*t);}}}
 for(int r=0;r<R;r++){for(int e=0;e<E;e++)printf("%.10g ",out[r*E+e]);puts("");}}
