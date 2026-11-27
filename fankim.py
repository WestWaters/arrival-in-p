"""Fan & Kim (arXiv 2611.33785), implemented from the paper: period refinement (Alg. 1) + monotone continuation
(Alg. 2, direct exact solves per Cor. 3.6). Binary ARRIVAL: origin 0, first departure uses s0, terminals 'yes'/'no'.
Decides whether the walk reaches 'yes'. Returns (answer, departure counts u, stats)."""
import flint
from fractions import Fraction as F
from math import floor
def stopping_reduce(s0, s1):
    n=len(s0); good=set(); ch=True
    while ch:
        ch=False
        for v in range(n):
            if v not in good and any(w=='yes' or (isinstance(w,int) and w in good) for w in (s0[v],s1[v])): good.add(v); ch=True
    if 0 not in good: return None
    order=[0]+sorted(good-{0}); idx={v:i for i,v in enumerate(order)}
    f=lambda w: 'yes' if w=='yes' else ('fail' if (not isinstance(w,int) or w not in good) else idx[w])
    return [[f(s0[v]),f(s1[v])] for v in order]
def fq(x): return flint.fmpq(x.numerator,x.denominator)
def ff(x): return F(int(x.p),int(x.q))
def solve(s0, s1):
    L=stopping_reduce(s0,s1)
    if L is None: return 'no',None,{'note':'origin cannot reach yes'}
    n=len(L); d=2; P=d**n; M=n*P; Q=4*M*M; q=1-F(1,Q)
    # exact rule r_v at rational z: z = k d + j + theta
    def r_exact(v,z):
        k=floor(z/d); j=floor(z-k*d); th=z-k*d-j; out={}
        for w in L[v]: out[w]=out.get(w,0)+k          # k * m_v
        for i in range(j): out[L[v][i]]=out.get(L[v][i],0)+1
        if th: out[L[v][j]]=out.get(L[v][j],0)+th
        return out
    def H_exact(z):
        h=[F(0)]*n
        for v in range(n):
            for w,a in r_exact(v,z[v]).items():
                if isinstance(w,int): h[w]+=a
        return h
    W=[set() for _ in range(n)]
    def piece(v,z):
        """right-continuous affine piece of hybrid rule at z: (slope dict, intercept dict, right endpoint or None)"""
        k=floor(z/d)
        if k in W[v]:
            j=floor(z-k*d); base=k*d+j; w=L[v][j]
            val=r_exact(v,F(base)); slope={w:1}; inter={x:F(a)-(base if x==w else 0) for x,a in val.items()}
            if w not in inter: inter[w]=-F(base)
            return slope,inter,F(base+1)
        sl={}
        for w in L[v]: sl[w]=sl.get(w,0)+F(1,d)
        nxt=[kk for kk in W[v] if kk>k]
        return sl,{},(F(min(nxt)*d) if nxt else None)
    stats={'rounds':0,'events':0}
    while True:
        stats['rounds']+=1
        # Algorithm 2: continuation in alpha
        alpha=F(0); y=[F(0)]*n
        pcs=[piece(v,y[v]) for v in range(n)]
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
            for i in range(n): rhs[i,0]=fq(q*c[i]); rhs[i,1]=1 if i==0 else 0
            sol=Mq.solve(rhs); a=[ff(sol[i,0]) for i in range(n)]; bb=[ff(sol[i,1]) for i in range(n)]
            nxt=F(1)
            for v in range(n):
                beta=pcs[v][2]
                if beta is not None and bb[v]>0:
                    cand=alpha+(beta-y[v])/bb[v]
                    if cand<nxt: nxt=cand
            alpha=nxt; y=[a[i]+alpha*bb[i] for i in range(n)]
            if alpha==1: break
            stats['events']+=1
            pcs=[piece(v,y[v]) if (pcs[v][2] is not None and y[v]==pcs[v][2]) else pcs[v] for v in range(n)]
        # Algorithm 1: exact test, else restore the period containing y_v at every vertex
        Hy=H_exact(y)
        if all(y[i]==(1 if i==0 else 0)+q*Hy[i] for i in range(n)): break
        for v in range(n): W[v].add(floor(y[v]/d))
        if stats['rounds']>n+1: return None,None,{'error':'more than n+1 rounds (contradicts Lemma 3.2)',**stats}
    u=[-((-yv.numerator)//yv.denominator) for yv in y]   # ceil
    term={}
    for v in range(n):
        for w,a in r_exact(v,F(u[v])).items():
            if not isinstance(w,int): term[w]=term.get(w,0)+a
    ans='yes' if term.get('yes',0)==1 else 'no'
    return ans,u,stats
def walk(s0,s1,cap=10**8):
    n=len(s0); sw=[0]*n; cur=0; steps=0; X=[0]*n
    while isinstance(cur,int):
        if steps>=cap: return None,None
        X[cur]+=1; nx=s0[cur] if sw[cur]==0 else s1[cur]; sw[cur]^=1; cur=nx; steps+=1
    return cur,X
if __name__=='__main__':
    import json, sys, time, glob, random
    files=sorted(glob.glob('hard_*.json'))
    for fn in files:
        s0,s1=json.load(open(fn)); t=time.time(); ans,u,st=solve(s0,s1); tf=time.time()-t
        truth,X=walk(s0,s1)
        print(f'{fn}: n={len(s0)} fan-kim {ans} | walk {truth} | {"MATCH" if ans==truth else "MISMATCH"} | rounds {st.get("rounds")} events {st.get("events")} ({tf:.2f}s)',flush=True)
    if not files:   # no instance files: random binary ARRIVAL instances against the plain walk
        r=random.Random(5); ok=bad=skip=0; t0=time.time()
        while ok+bad<300:
            n=r.randint(2,9); pick=lambda: r.choice(list(range(n))+['yes','no'])
            s0=[pick() for _ in range(n)]; s1=[pick() for _ in range(n)]
            truth,_=walk(s0,s1,cap=10**6)
            if truth is None: skip+=1; continue        # the walk cycles forever: no terminal reached
            ans,u,st=solve(s0,s1)
            if ans==truth: ok+=1
            else: bad+=1; print('MISMATCH',s0,s1,ans,truth,st)
        print(f'random single-token instances: {ok} match the walk, {bad} mismatches, {skip} cycling walks skipped ({time.time()-t0:.0f}s)')
