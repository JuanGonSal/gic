"""Checks of the lemmas of Theorem 1. Compile first: gcc -O3 -fopenmp -shared -fPIC action2d.c -o action2d.so
1. S against its definition.  2. Lemma 2.  3. Lemma 1: D does not depend on outside points, with a control
without guards that must fail.  4. Lemma 3: additivity for exchanges at several scales that share all points."""
import numpy as np, ctypes
L=ctypes.CDLL('./action2d.so'); L.S.restype=ctypes.c_long; R=np.random.default_rng(1)
def S(u,v):
    w=np.ascontiguousarray(v[np.argsort(u)],dtype=float); return L.S(w.ctypes.data_as(ctypes.c_void_p),len(w))
def S_def(u,v):
    n=len(u); s=0
    for i in range(n):
        for j in range(n):
            if u[i]<u[j] and v[i]<v[j]:
                m=sum(u[i]<u[k]<u[j] and v[i]<v[k]<v[j] for k in range(n)); s+={0:1,1:-2,2:1}.get(m,0)
    return s
def pattern():
    """u rank of the point with v rank j; x has j=9 and y has j=16 (counting from 0)"""
    mix=lambda a,b:list(R.permutation([a]*3+[b]*3))
    gv=['S']*3+mix('SE','SW')+['x']+mix('W','E')+['y']+mix('NW','NE')+['N']*3
    gu=['W']*3+mix('SW','NW')+['x']+mix('S','N')+['y']+mix('SE','NE')+['E']*3
    pos={g:list(R.permutation([i for i,h in enumerate(gu) if h==g])) for g in set(gu)}
    return np.array([pos[g].pop() for g in gv])
def exchange(p): w=p.copy(); w[9],w[16]=p[16],p[9]; return w
def D(p,keep=range(26)): k=list(keep); r=np.arange(26.); return S(exchange(p)[k].astype(float),r[k])-S(p[k].astype(float),r[k])
def outside(m):
    """points in the four bands around the pattern square [.4,.6]^2, or anywhere outside it"""
    U=R.uniform
    e=R.random((3*m,2)) if R.random()<.5 else np.r_[np.c_[U(.4,.6,m),U(.34,.4,m)],np.c_[U(.4,.6,m),U(.6,.66,m)],np.c_[U(.34,.4,m),U(.4,.6,m)],np.c_[U(.6,.66,m),U(.4,.6,m)]]
    return e[~((abs(e[:,0]-.5)<=.1)&(abs(e[:,1]-.5)<=.1))]
def failures(N,keep=range(26)):
    k=list(keep); bad=0
    for _ in range(N):
        p=pattern(); e=outside(int(R.choice([1,2,3,5,10,40,200]))); a=.4+.2*np.sort(R.random(26)); b=.4+.2*np.sort(R.random(26))
        f=lambda q:S(np.r_[a[q[k]],e[:,0]],np.r_[b[k],e[:,1]]); bad+=f(exchange(p))-f(p)!=D(p,k)
    return bad
def plant(K,mult,M=5):
    n=26**K*mult; v=np.sort(R.random(n)); cell=np.zeros(n,int); T=[]
    for k in range(K):
        new=np.zeros(n,int)
        for c in np.unique(cell):
            J=np.where(cell==c)[0]
            for b in range(len(J)//26):
                B=J[26*b:26*b+26]; p=pattern(); new[B]=np.sort(R.choice(2**M,26,replace=False))[p]; T.append((k,B[9],B[16],D(p)))
        cell=cell*2**M+new
    return (cell+R.random(n))/2.**(M*K),v,T
if __name__=="__main__":
    print("1. S equals its definition:",all(S(a,b)==S_def(a,b) for a,b in ((R.random(n),R.random(n)) for n in (2,3,5,9,20,40) for _ in range(20))))
    print("2. D of the pattern in Lemma 2:",D(np.array(list(map(int,"15 16 12 18 4 22 21 5 7 10 26 2 24 25 1 3 17 19 9 6 20 8 23 11 13 14".split())))-1))
    print("3. failures with guards:",failures(6000),"of 6000; without the S guards (must fail):",failures(1500,range(3,26)),"of 1500")
    for K,mult in ((2,1),(2,3),(3,1)):
        u,v,T=plant(K,mult); s0=S(u,v); ok=0
        for _ in range(12):
            g=R.random(len(T))<R.random(); w=u.copy()
            for t in sorted(range(len(T)),key=lambda t:-T[t][0]):   # fine scales first; coarse ones act on positions in v
                if g[t]: _,a,b,_d=T[t]; w[a],w[b]=w[b],w[a]
            ok+=S(w,v)-s0==sum(T[t][3] for t in range(len(T)) if g[t])
        print(f"4. scales={K} points={len(u)} exchanges={len(T)}: additive in {ok} of 12 random choices",flush=True)
