// Shannon entropy H of the labelled causal set of n points sprinkled in the diamond |t| + r < 1, density 1 + a*phi.
// Identity: -ln Q(C) = int_0^infinity <E>_beta d beta, E = number of pairs whose relation differs from that in C.
// Monte Carlo from the sprinkling that produced C, beta decreasing. H is a lower bound if the sweeps are too few.
//   gcc -O3 -march=native -ffast-math -fopenmp entropy.c -o entropy -lm
//   ./entropy d n samples sweeps betas mode a k seed [file]
// modes: 0 flat; 1 cos(k x); 2 cos(k t); 3 3t^2; 4 2r^2; 6 sin(k x); 7 constant curvature R = 12k (use a = 1).
// The file receives -ln Q and four control variables per sample, for entropy_tables.py.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef unsigned long long ull; static inline double rn(ull*s){*s^=*s<<13;*s^=*s>>7;*s^=*s<<17;return (*s>>11)*0x1p-53;}
int d,n,mode;double al,kk;
static double phi(const double*p){double r2=0;for(int j=1;j<d;j++)r2+=p[j]*p[j];switch(mode){case 0:return 0;case 1:return cos(kk*p[1]);case 2:return cos(kk*p[0]);case 3:return 3*p[0]*p[0];case 4:return 2*r2;case 5:return (p[0]+p[1])*(p[0]-p[1]);case 7:{double q=1-kk/4*(p[0]*p[0]-r2);return 1/(q*q*q*q)-1;}case 6:return sin(kk*p[1]);}return 0;}
static int in(const double*p){double r2=0;for(int j=1;j<d;j++)r2+=p[j]*p[j];double q=1-fabs(p[0]);return q>0&&r2<q*q;}
static void feat(const int*Rl,int st,double*f){f[0]=f[1]=f[2]=f[3]=0;for(int i=0;i<n;i++){int p=0,q=0;for(int j=0;j<n;j++){int r=(j!=i)*Rl[i*st+j];p+=r<0;q+=r>0;}double k=p+q;f[0]+=k;f[1]+=log(1+k);f[2]+=sqrt(k);f[3]+=log(1+p)+log(1+q);}}
int main(int c,char**A){d=atoi(A[1]);n=atoi(A[2]);int M=atoi(A[3]),sw=atoi(A[4]),nb=atoi(A[5]);mode=atoi(A[6]);al=atof(A[7]);kk=atof(A[8]);int seed=atoi(A[9]);double bm=12,b0=.02;
 double*H=calloc(M,8);double*FF=calloc(4*(M+20000),8);
 // normalisation and mean of rho ln rho
 double Z=0,L=0,mp=0;long cnt=0;{ull s=999+seed;for(int i=0;i<4000000;i++){double p[4]={0};for(int j=0;j<d;j++)p[j]=2*rn(&s)-1;if(in(p)){double f=phi(p),r=1+al*f;Z+=r;L+=r*log(r);mp+=f;cnt++;}}Z/=cnt;L/=cnt;mp/=cnt;}
 double KL=L/Z-log(Z);
 #pragma omp parallel for schedule(dynamic,1)
 for(int m=0;m<M+20000;m++){ull s=88172645463325252ULL^((ull)(m+7+1000*seed)*0x9E3779B97F4A7C15ULL);for(int i=0;i<30;i++)rn(&s);
  double top=mode==7?pow(1-fabs(kk)/4,-4):1+fabs(al)*3;
  float *x0=aligned_alloc(64,4*(n+16)),*x1=aligned_alloc(64,4*(n+16)),*x2=aligned_alloc(64,4*(n+16)),*x3=aligned_alloc(64,4*(n+16));float*xx[4]={x0,x1,x2,x3};int*Rl=aligned_alloc(64,4L*n*((n+15)/16*16));int st=(n+15)/16*16;
  memset(x2,0,4*(n+16));memset(x3,0,4*(n+16));memset(x1,0,4*(n+16));
  for(int i=0;i<n;){double p[4]={0};for(int j=0;j<d;j++)p[j]=2*rn(&s)-1;if(in(p)&&rn(&s)*top<1+al*phi(p)){for(int j=0;j<4;j++)xx[j][i]=p[j];i++;}}
  #define REL(a,b,c_,e_,j) ({float t=x0[j]-(a),x=x1[j]-(b),y=x2[j]-(c_),z=x3[j]-(e_);int tl=t*t>x*x+y*y+z*z;tl?(t>0?1:-1):0;})
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)Rl[i*st+j]=REL(x0[i],x1[i],x2[i],x3[i],j);
  feat(Rl,st,FF+4*m);if(m>=M){free(x0);free(x1);free(x2);free(x3);free(Rl);continue;}double step=.5/n;long E=0;double um=log(1+bm/b0),prev=0,I=0;double bprev=0;
  for(int b=nb;b>=0;b--){double beta=b0*(exp(um*b/nb)-1);int S=b==0?0:sw;double Es=0;long ne=0;
   if(b==0){ // beta = 0: independent configurations
     for(int rep=0;rep<40;rep++){for(int i=0;i<n;){double p[4]={0};for(int j=0;j<d;j++)p[j]=2*rn(&s)-1;if(in(p)&&rn(&s)*top<1+al*phi(p)){for(int j=0;j<4;j++)xx[j][i]=p[j];i++;}}
       for(int i=0;i<n;i++)for(int j=0;j<i;j++)Es+=REL(x0[i],x1[i],x2[i],x3[i],j)!=Rl[i*st+j];ne++;}}
   for(int q=0;q<S;q++){for(int u=0;u<n;u++){int i=u;double o[4]={x0[i],x1[i],x2[i],x3[i]},p[4]={0};int glob=rn(&s)<.1;double sc=glob?pow(n,-1.3*rn(&s))*.9:step;for(int j=0;j<d;j++)p[j]=o[j]+sc*(2*rn(&s)-1);if(!in(p))continue;
      float a0=p[0],a1=p[1],a2=p[2],a3=p[3],c0=o[0],c1=o[1],c2=o[2],c3=o[3];const int*Q=Rl+i*st;int D=0;
      #pragma omp simd reduction(+:D)
      for(int j=0;j<n;j++){float t=x0[j]-a0,x=x1[j]-a1,y=x2[j]-a2,z=x3[j]-a3,T=x0[j]-c0,Xx=x1[j]-c1,Y=x2[j]-c2,Zz=x3[j]-c3;int r1=(t*t>x*x+y*y+z*z)?(t>0?1:-1):0,r2=(T*T>Xx*Xx+Y*Y+Zz*Zz)?(T>0?1:-1):0;int e=(r1!=Q[j])-(r2!=Q[j]);D+=(j==i)?0:e;}
      double w=-beta*D;if(al!=0)w+=log((1+al*phi(p))/(1+al*phi(o)));if(w>=0||rn(&s)<exp(w)){x0[i]=a0;x1[i]=a1;x2[i]=a2;x3[i]=a3;E+=D;if(!glob&&q<S/5)step*=1.02;}else if(!glob&&q<S/5)step/=1.0088;if(step>.9)step=.9;}
     if(q>=S/5){Es+=E;ne++;}}
   double e=Es/ne;if(b==nb)I+=e; else I+=.5*(e+prev)*(bprev-beta); prev=e;bprev=beta;}
  H[m]=I;free(x0);free(x1);free(x2);free(x3);free(Rl);}
 if(c>10){FILE*g=fopen(A[10],"w");double a[4]={0};for(int m=M;m<M+20000;m++)for(int j=0;j<4;j++)a[j]+=FF[4*m+j]/20000;fprintf(g,"%.8g %.8g %.8g %.8g %.8g\n",n*KL,a[0],a[1],a[2],a[3]);for(int m=0;m<M;m++)fprintf(g,"%.8g %.8g %.8g %.8g %.8g\n",H[m],FF[4*m],FF[4*m+1],FF[4*m+2],FF[4*m+3]);fclose(g);}
 double u=0,v=0;for(int m=0;m<M;m++)u+=H[m]/M;for(int m=0;m<M;m++)v+=(H[m]-u)*(H[m]-u)/(M-1);
 printf("d=%d n=%d mode=%d a=%g k=%.3f sw=%d nb=%d H=%.3f +- %.3f  nKL=%.3f mean_phi=%.4f 2ln(n!)-ln2=%.3f\n",d,n,mode,al,kk,sw,nb,u,sqrt(v/M),n*KL,mp,2*lgamma(n+1)-log(2));}
