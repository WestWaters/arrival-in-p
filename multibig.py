"""Exponentially many tokens: compare Fan-Kim multi-token solver vs independent bulk-firing ground truth."""
import random, time
from collections import deque
from multiarrival import solve, stopping
def bulk(lists,b,cap=10**6):
    n=len(lists); ph=[0]*n; X=[0]*n; chips=list(b); term={}; q=deque(v for v in range(n) if chips[v]); inq=set(q); ev=0
    while q:
        ev+=1
        if ev>cap: return None,None,ev
        v=q.popleft(); inq.discard(v); c=chips[v]; chips[v]=0
        if not c: continue
        d=len(lists[v]); p=ph[v]; X[v]+=c
        for i in range(d):
            off=(i-p)%d; k=0 if c<=off else (c-off+d-1)//d
            if k:
                w=lists[v][i]
                if isinstance(w,int):
                    chips[w]+=k
                    if w not in inq: q.append(w); inq.add(w)
                else: term[w]=term.get(w,0)+k
        ph[v]=(p+c)%d
    return X,term,ev
r=random.Random(11); ok=bad=skip=0; t0=time.time(); biggest=0
while ok+bad<150 and time.time()-t0<500:
    n=r.randint(3,10); lists=[]
    for v in range(n):
        dv=r.randint(1,3); lists.append([r.choice(list(range(n))+['A','B']) for _ in range(dv)])
    if not stopping(lists): continue
    e=r.randint(20,100); b=[r.randint(0,2**e) if r.random()<0.5 else 0 for _ in range(n)]
    if sum(b)==0: b[0]=2**e
    X,term,ev=bulk(lists,b)
    if X is None: skip+=1; continue
    u,tm,rd=solve(lists,b)
    tm={k:int(v) for k,v in tm.items() if v}; term={k:v for k,v in term.items() if v}
    if u==X and tm==term: ok+=1; biggest=max(biggest,sum(b))
    else: bad+=1; print('MISMATCH',lists,b,flush=True)
print(f'exponential-token instances: {ok} exact, {bad} mismatches, {skip} skipped (ground truth too slow) | largest token count verified: {biggest} (~2^{biggest.bit_length()-1}) ({time.time()-t0:.0f}s)')
