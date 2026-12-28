"""Tables of the sections on smearing. Compile first:
gcc -O3 -march=native -fopenmp smeared2d.c -o smeared2d -lm; gcc -O3 -march=native -fopenmp smeared4d.c -o smeared4d -lm"""
import numpy as np, subprocess
def run(p,n,R,eps): return np.loadtxt(subprocess.run([p,str(n),str(R)]+[repr(e) for e in eps],capture_output=True,text=True).stdout.split("\n")[:-1])
def show(X): return "variance",np.round(X.var(0,ddof=1),3).tolist(),"modulus of the average phase",np.round(abs(np.exp(1j*X).mean(0)),3).tolist()
e=[1/64,1/32,1/16]; print("2D, n=4000, eps =",e,*show(run("./smeared2d",4000,600,e)),flush=True)
T=[1,3,10,30,100]; print("4D, exactly n points, T = eps n =",T)
for n,R in ((500,20000),(1000,8000),(2000,4000),(4000,1000),(8000,240)): print("n =",n,*show(run("./smeared4d",n,R,[t/n for t in T])),flush=True)
# Poisson number of points with mean 1000, by summing over n on a grid with Poisson weights
from math import lgamma,log,exp
T=[.1,.3,1,3,10,30]; ns=range(858,1143,6); w=np.array([exp(-1000+n*log(1000)-lgamma(n+1)) for n in ns]); w/=w.sum()
X=[run("./smeared4d",n,150,[t/1000 for t in T]) for n in ns]; m=sum(a*x.mean(0) for a,x in zip(w,X))
print("4D, Poisson, mean 1000, T =",T,"variance",sum(a*((x-m)**2).mean(0) for a,x in zip(w,X)).round(2).tolist(),
      "modulus",abs(sum(a*np.exp(1j*x).mean(0) for a,x in zip(w,X))).round(2).tolist())
