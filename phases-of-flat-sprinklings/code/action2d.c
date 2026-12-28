// S = N0 - 2 N1 + N2 for points given by their v coordinates in increasing order of u. O(n^2).
long S(const double*v,int n){long s=0;
 #pragma omp parallel for reduction(+:s) schedule(dynamic,64)
 for(int i=0;i<n;i++){double a=1e18,b=1e18,c=1e18,x=v[i];
  for(int j=i+1;j<n;j++){double y=v[j]; if(y<=x)continue;
   if(y<a){s+=1;c=b;b=a;a=y;}else if(y<b){s-=2;c=b;b=y;}else if(y<c){s+=1;c=y;}}}
 return s;}
