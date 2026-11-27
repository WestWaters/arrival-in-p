"""Reduce Multi-ARRIVAL (binary token counts) to single-token ARRIVAL run profile via a binary counter + splitter trees."""
import sys, random
sys.path.insert(0,'.')
from multiarrival import solve, simulate, stopping
def reduce(lists,b):
    n=len(lists); N=sum(b); K=max(1,N.bit_length())
    # target: 2^K - 1 emissions total; dummy terminal 'DUMMY' absorbs 2^K-1-N
    tot=(1<<K)-1; extra=tot-N
    new=[list(L) for L in lists]  # internal vertex ids preserved
    def add(L): new.append(L); return len(new)-1
    terms=sorted({w for L in lists for w in L if not isinstance(w,int)})
    # counter vertices c_0..c_{K-1}; created first as placeholders
    c=[add(None) for _ in range(K)]
    tv={t:add([c[0]]) for t in terms}; dv=add([c[0]])  # terminal-vertices return to hub
    # remap original terminals to terminal-vertices
    for v in range(n): new[v]=[tv[w] if not isinstance(w,int) else w for w in new[v]]
    # demand: list of (target vertex, count); level i of counter emits 2^{K-i-1} tokens
    # assign power-of-two chunks: split each b_v and extra into binary pieces, then pack into levels via splitter trees
    pieces={}
    for tgt,cnt in [(v,b[v]) for v in range(n)]+[(dv,extra)]:
        for j in range(K):
            if cnt>>j&1: pieces.setdefault(j,[]).append(tgt)
    # level i emits 2^{K-i-1}. Build for each level a full splitter tree; we need multiset of pieces of size 2^j summing per level.
    # Greedy: available power-of-two piece sizes must be packed into bins of sizes 2^{K-1},...,1 (total equal). Do Kraft-style packing.
    items=[]
    for j in sorted(pieces,reverse=True):
        for tgt in pieces[j]: items.append((1<<j,tgt))
    bins=[(1<<(K-i-1),i) for i in range(K)]
    # build tree for each bin: recursive: node of size s receives items list (sizes power of 2 summing to s)
    def build(s,its):
        if len(its)==1:
            assert its[0][0]==s; return its[0][1]
        half=s//2; L=[];acc=0;R=[]
        for it in its:  # items sorted desc, sizes powers of two -> prefix sums hit half exactly
            if acc<half: L.append(it); acc+=it[0]
            else: R.append(it)
        assert acc==half
        return add([build(half,L),build(half,R)])
    # pack items into bins greedily (desc sizes, desc bins): exact since all powers of two and totals equal
    binitems={i:[] for i in range(K)}; fill={i:0 for i in range(K)}
    for sz,tgt in items:
        for bs,i in bins:
            if fill[i]+sz<=bs: binitems[i].append((sz,tgt)); fill[i]+=sz; break
        else: raise RuntimeError('pack')
    for i in range(K): assert fill[i]==(1<<(K-i-1))
    for i in range(K):
        root=build(1<<(K-i-1),sorted(binitems[i],reverse=True))
        new[c[i]]=[root, c[i+1] if i+1<K else 'FINAL']
    return new,c[0],tv,dv
if __name__=='__main__':
    r=random.Random(3); ok=0; tried=0
    while ok<300:
        n=r.randint(2,7); lists=[[r.choice(list(range(n))+['A','B']) for _ in range(r.randint(1,3))] for v in range(n)]
        if not stopping(lists): continue
        b=[r.randint(0,40) for _ in range(n)]
        if sum(b)==0: continue
        u,term,_=solve(lists,b)
        new,s,tv,dv=reduce(lists,b)
        e=[0]*len(new); e[s]=1
        u2,term2,_=solve(new,e)
        assert term2=={'FINAL':1} or {k:v for k,v in term2.items() if v}=={'FINAL':1}, term2
        assert u2[:len(lists)]==u, (u2[:len(lists)],u)
        for t,vv in tv.items(): assert u2[vv]==term.get(t,0),(t,u2[vv],term)
        ok+=1
    print('gadget reduction agrees on',ok,'instances; gadget size ~ O(n + K*popcount)')
