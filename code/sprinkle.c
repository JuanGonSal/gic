// Counts links (N0) and pairs with one element in between (N1) in sprinklings of a constant-curvature
// 1+1 interval, minus the flat interval with the same random numbers. Usage: ./sprinkle Theta N runs seed
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[2];static inline uint64_t rnd(){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double ur(){return (rnd()>>11)*0x1p-53;}
typedef struct{double u,v;}P;static int cmp(const void*a,const void*b){double d=((P*)a)->u-((P*)b)->u;return (d>0)-(d<0);}
static void count_pairs(P*p,int n,double*k0,double*k1){qsort(p,n,sizeof(P),cmp);long a=0,b=0;
 for(int i=0;i<n;i++){double v=p[i].v,m1=1e9,m2=1e9;for(int j=i+1;j<n;j++){double w=p[j].v;if(w>v&&w<m2){if(w<m1){a++;m2=m1;m1=w;}else{b++;m2=w;}}}}
 *k0=a;*k1=b;}
int main(int c,char**v){double Th=atof(v[1]);int n=atoi(v[2]),R=atoi(v[3]);s[0]=atoll(v[4])*0x9E3779B97F4A7C15ULL+3;s[1]=99;for(int i=0;i<30;i++)rnd();
 P*A=malloc(n*sizeof(P)),*B=malloc(n*sizeof(P));double m[2]={0},q[2]={0};
 for(int r=0;r<R;r++){for(int i=0;i<n;i++){double a=ur(),b=ur();A[i].u=a;A[i].v=b;double t=tanh(Th*(2*a-1));double lo=1/(1+t),hi=1/(1-t),z=lo+(hi-lo)*b;B[i].u=2*a-1;B[i].v=fabs(t)<1e-9?2*b-1:(1-1/z)/t;}
  double x[2],y[2];count_pairs(A,n,x,x+1);count_pairs(B,n,y,y+1);for(int k=0;k<2;k++){double d=(y[k]-x[k])/n;m[k]+=d;q[k]+=d*d;}}
 printf("Theta=%g N=%d  dN0/N=%.5f+-%.5f  dN1/N=%.5f+-%.5f\n",Th,n,m[0]/R,sqrt((q[0]/R-m[0]*m[0]/R/R)/R),m[1]/R,sqrt((q[1]/R-m[1]*m[1]/R/R)/R));}
