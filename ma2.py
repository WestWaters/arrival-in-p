"""Multi-token ARRIVAL via Fan-Kim period refinement with injection vector b (binary-encoded token counts).
Fixed point x = b + qH(x); final departure counts u = ceil(x) on stopping networks (abelian property).
Discount: total moves T <= N*M (N tokens, M = n*P configurations) -> Q = 4 (N M)^2."""
import flint
from fractions import Fraction as F
from math import floor
def fq(x): return flint.fmpq(x.numerator,x.denominator)
def ff(x): return F(int(x.p),int(x.q))
def solve(lists, b, Qover=None, log=None):
    """lists[v] = successor list (ints = internal vertices, strings = terminals). Network must be stopping.
    b[v] = number of tokens starting at internal vertex v. Returns (departure counts u, terminal arrival counts)."""
    n=len(lists); d=[len(L) for L in lists]; P=1
    for dv in d: P*=dv
    N=sum(b); M=n*P; Q=Qover or 4*(N*M)**2+1; q=1-F(1,Q)
    def r_exact(v,z):
        L=lists[v]; dv=d[v]; k=floor(z/dv); j=floor(z-k*dv); th=z-k*dv-j; out={}
        for w in L: out[w]=out.get(w,0)+k
        for i in range(j): out[L[i]]=out.get(L[i],0)+1
        if th: out[L[j]]=out.get(L[j],0)+th
        return out
    def H_exact(z):
        h=[F(0)]*n
        for v in range(n):
            for w,a in r_exact(v,z[v]).items():
                if isinstance(w,int): h[w]+=a
        return h
    W=[set() for _ in range(n)]
    def piece(v,z):
        dv=d[v]; k=floor(z/dv)
        if k in W[v]:
            j=floor(z-k*dv); base=k*dv+j; w=lists[v][j]
            val=r_exact(v,F(base)); slope={w:1}; inter={x:F(a)-(base if x==w else 0) for x,a in val.items()}
            if w not in inter: inter[w]=-F(base)
            return slope,inter,F(base+1)
        sl={}
        for w in lists[v]: sl[w]=sl.get(w,0)+F(1,dv)
        nxt=[kk for kk in W[v] if kk>k]
        return sl,{},(F(min(nxt)*dv) if nxt else None)
    rounds=0
    while True:
        rounds+=1
        alpha=F(0); y=[F(0)]*n; pcs=[piece(v,y[v]) for v in range(n)]
        while True:
            A=flint.fmpq_mat(n,n); c=[F(0)]*n
            for v,(sl,inter,_) in enumerate(pcs):
                for w,a in sl.items():
                    if isinstance(w,int): A[w,v]=A[w,v]+fq(F(a))
                for w,a in inter.items():
                    if isinstance(w,int): c[w]+=a
            Mq=flint.fmpq_mat(n,n)
            for i in range(n):
                for j in range(n): Mq[i,j]=(1 if i==j else 0)-fq(q)*A[i,j]
            rhs=flint.fmpq_mat(n,2)
            for i in range(n): rhs[i,0]=fq(q*c[i]); rhs[i,1]=b[i]
            sol=Mq.solve(rhs); a=[ff(sol[i,0]) for i in range(n)]; bb=[ff(sol[i,1]) for i in range(n)]
            nxt=F(1)
            for v in range(n):
                beta=pcs[v][2]
                if beta is not None and bb[v]>0:
                    cand=alpha+(beta-y[v])/bb[v]
                    if cand<nxt: nxt=cand
            alpha=nxt; y=[a[i]+alpha*bb[i] for i in range(n)]
            if alpha==1: break
            pcs=[piece(v,y[v]) if (pcs[v][2] is not None and y[v]==pcs[v][2]) else pcs[v] for v in range(n)]
        Hy=H_exact(y)
        if all(y[i]==b[i]+q*Hy[i] for i in range(n)): break
        if log is not None: log.append([(floor(y[v]/d[v]), v) for v in range(n)])
        for v in range(n): W[v].add(floor(y[v]/d[v]))
        if rounds>n+1: raise RuntimeError('more than n+1 rounds')
    solve.y=y
    u=[-((-yv.numerator)//yv.denominator) for yv in y]
    term={}
    for v in range(n):
        for w,a in r_exact(v,F(u[v])).items():
            if not isinstance(w,int): term[w]=term.get(w,0)+a
    return u,term,rounds
def simulate(lists,b,cap=10**7):
    n=len(lists); ph=[0]*n; X=[0]*n; term={}; steps=0
    for v0 in range(n):
        for _ in range(b[v0]):
            cur=v0
            while isinstance(cur,int):
                steps+=1
                if steps>cap: return None,None
                X[cur]+=1; nx=lists[cur][ph[cur]]; ph[cur]=(ph[cur]+1)%len(lists[cur]); cur=nx
            term[cur]=term.get(cur,0)+1
    return X,term
def stopping(lists):
    n=len(lists); good=set(); ch=True
    while ch:
        ch=False
        for v in range(n):
            if v not in good and any((not isinstance(w,int)) or w in good for w in lists[v]): good.add(v); ch=True
    return len(good)==n
if __name__=='__main__':
    import random, time
    r=random.Random(7); ok=bad=0; t0=time.time(); maxr=0
    while ok+bad<600:
        n=r.randint(2,9); lists=[]
        for v in range(n):
            dv=r.randint(1,3); lists.append([r.choice(list(range(n))+['A','B','C']) for _ in range(dv)])
        if not stopping(lists): continue
        b=[r.randint(0,6) if r.random()<0.5 else 0 for _ in range(n)]
        if sum(b)==0: b[0]=1
        X,term=simulate(lists,b)
        if X is None: continue
        u,tm,rd=solve(lists,b); maxr=max(maxr,rd/(n+1))
        tm={k:int(v) for k,v in tm.items() if v}
        if u==X and tm=={k:v for k,v in term.items() if v}: ok+=1
        else: bad+=1; print('MISMATCH',lists,b,u,X,tm,term)
    print(f'random multi-token instances: {ok} exact (counts + terminal arrivals), {bad} mismatches; max rounds/(n+1) {maxr:.2f} ({time.time()-t0:.0f}s)')
