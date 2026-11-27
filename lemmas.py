import random
from fractions import Fraction as F
from math import floor
from ma2 import solve, simulate, stopping
r=random.Random(11); chk=0; worst=0; badA=badB=0
while chk<400:
    n=r.randint(2,8); lists=[[r.choice(list(range(n))+['A','B']) for _ in range(r.randint(1,3))] for v in range(n)]
    if not stopping(lists): continue
    b=[r.randint(0,5) for _ in range(n)]
    if sum(b)==0: continue
    X,term=simulate(lists,b); T=sum(X)
    # Lemma A (rounding): with small Q (just above T^2) rounding still exact and ||u-x||_1 <= T^2/Q
    Q=T*T+1; log=[]
    u,_,_=solve(lists,b,Qover=Q,log=log); y=solve.y
    gap=sum(F(X[v])-y[v] for v in range(n))
    if u!=X or gap>F(T*T,Q) or any(F(X[v])<y[v] for v in range(n)): badA+=1
    worst=max(worst,float(gap*Q/(T*T)) if T else 0)
    # Lemma B (refinement): every failing round contains some v whose period of y equals period of final x, strictly interior, not yet restored
    W=[set() for _ in range(n)]; d=[len(L) for L in lists]
    for rnd in log:
        ok=any(k==floor(y[v]/d[v]) and k not in W[v] and y[v]!=k*d[v] for (k,v) in rnd)
        if not ok: badB+=1
        for (k,v) in rnd: W[v].add(k)
    chk+=1
print(f'{chk} instances | rounding lemma violations {badA} (max gap/(T^2/Q) = {worst:.3f}) | refinement lemma violations {badB}')
