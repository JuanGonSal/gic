// Entropy of the labelled causal set for small n (up to 8), from the frequencies of sampled posets.
//   g++ -O3 -march=native -fopenmp small_posets.cpp -o small_posets
//   ./small_posets 8 20000000 0 0 0 1 0 2 0 -1      (n, samples, then pairs: kind a)
#include "diamond.h"
typedef uint64_t U;
int main(int c,char**A){int n=atoi(A[1]);long N=atol(A[2]);D lf=lgamma(n+1);for(int q=3;q+1<c;q+=2){Den d(atoi(A[q]),atof(A[q+1]));
 unordered_map<U,double>tot;unordered_map<U,double>aut;
 #pragma omp parallel
 {unordered_map<U,pair<U,double>>ca;unordered_map<U,double>h;Rng r(omp_get_thread_num()+77*n+(U)(1000*(d.a+9)));long nn=N/omp_get_num_threads();vector<P>p(n);
 for(long it=0;it<nn;it++){for(auto&x:p)x=d.s(r);int R[8][8];for(int i=0;i<n;i++)for(int j=0;j<n;j++)R[i][j]=i!=j&&rel(p[i],p[j])>0;
  U col[8];for(int i=0;i<n;i++){int a=0,b=0;for(int j=0;j<n;j++)a+=R[i][j],b+=R[j][i];col[i]=a*16+b+1;}
  for(int g=0;g<2;g++){U nc[8];for(int i=0;i<n;i++){U a=0,b=0;for(int j=0;j<n;j++){U z=col[j]*0x9E3779B97F4A7C15ull;z^=z>>31;z*=0xBF58476D1CE4E5B9ull;z^=z>>29;if(R[i][j])a+=z;if(R[j][i])b+=z*3;}nc[i]=(col[i]*31+a)*0x94D049BB133111EBull+b;}copy(nc,nc+n,col);}
  int o[8];iota(o,o+n,0);sort(o,o+n,[&](int a,int b){return col[a]<col[b];});
  U key=0;for(int i=0;i<n;i++)for(int j=0;j<n;j++)key|=(U)R[o[i]][o[j]]<<(i*8+j);
  auto f=ca.find(key);if(f==ca.end()){ // enumerate class perms
   U best=~0ull;long cnt=0;int o2[8];copy(o,o+n,o2);
   function<void(int)>rec=[&](int i){if(i==n){U k=0;for(int a=0;a<n;a++)for(int b=0;b<n;b++)k|=(U)R[o2[a]][o2[b]]<<(a*8+b);if(k<best)best=k,cnt=1;else if(k==best)cnt++;return;}
     for(int j=i;j<n&&col[o2[j]]==col[o2[i]];j++){swap(o2[i],o2[j]);rec(i+1);swap(o2[i],o2[j]);}};rec(0);
   f=ca.emplace(key,make_pair(best,log((D)cnt))).first;}
  h[f->second.first]++;}
 #pragma omp critical
 {for(auto&x:h)tot[x.first]+=x.second;for(auto&x:ca)aut[x.second.first]=x.second.second;}}
 D T=0;for(auto&x:tot)T+=x.second;D H=0,LA=0,V=0;for(auto&x:tot){D p=x.second/T,l=-log(p)+lf-aut[x.first];H+=p*l;V+=p*l*l;LA+=p*aut[x.first];}
 printf("n=%d m%d a=%g types=%zu Hlab=%.4f (+-%.4f) MMcorr=%.4f E ln|Aut|=%.4f sd(-lnQ)=%.3f\n",n,d.m,d.a,tot.size(),H,sqrt((V-H*H)/T),tot.size()/2/T,LA,sqrt(V-H*H));fflush(stdout);}}
