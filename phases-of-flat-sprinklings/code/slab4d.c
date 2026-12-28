#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef unsigned long long ull; static inline double rn(ull*s){*s^=*s<<13;*s^=*s>>7;*s^=*s<<17;return (*s>>11)*0x1p-53;}
static inline double fe(double p,double M){double q=1-p,k=p/q;return pow(q,M)*(1-9*k*M+8*k*k*M*(M-1)-4./3*k*k*k*M*(M-1)*(M-2));}
typedef struct{double t,x,y,z;}P; static int cmp(const void*a,const void*b){double d=((P*)a)->t-((P*)b)->t;return (d>0)-(d<0);}
// Smeared 4D action of n uniform points in the slab [0,H] x T^3 of side 2H. Usage: slab4d n R H. One value per line, in units of hbar.
int main(int c,char**a){int n=atoi(a[1]),R=atoi(a[2]);double H=atof(a[3]),L=2*H,e=8*H*H*H*H/n;double*F=malloc(8L*n);for(int m=0;m<n;m++)F[m]=fe(e,m);double*o=malloc(8L*R);int W=(n+63)/64;
 #pragma omp parallel
 {P*p=malloc(sizeof(P)*n);ull*f=malloc(8L*n*W),*b=malloc(8L*n*W);
 #pragma omp for schedule(dynamic,1)
 for(int r=0;r<R;r++){ull s=88172645463325252ULL^((ull)(r+3)*0x9E3779B97F4A7C15ULL)^((ull)n<<40);for(int i=0;i<20;i++)rn(&s);
  for(int i=0;i<n;i++)p[i]=(P){H*rn(&s),L*rn(&s),L*rn(&s),L*rn(&s)};qsort(p,n,sizeof(P),cmp);memset(f,0,8L*n*W);memset(b,0,8L*n*W);
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){double t=p[j].t-p[i].t,x=fabs(p[j].x-p[i].x),y=fabs(p[j].y-p[i].y),z=fabs(p[j].z-p[i].z);if(x>H)x=L-x;if(y>H)y=L-y;if(z>H)z=L-z;
    if(t*t>x*x+y*y+z*z){f[(long)i*W+j/64]|=1ULL<<(j%64);b[(long)j*W+i/64]|=1ULL<<(i%64);}}
  double S=0;for(int i=0;i<n;i++){ull*fi=f+(long)i*W;for(int j=i+1;j<n;j++)if(fi[j/64]>>(j%64)&1){ull*bj=b+(long)j*W;int m=0;for(int w=i/64;w<=j/64;w++)m+=__builtin_popcountll(fi[w]&bj[w]);S+=F[m];}}
  o[r]=4/sqrt(6)*sqrt(e)*(n-e*S);}}
 for(int r=0;r<R;r++)printf("%.10g\n",o[r]);}
