from math import isqrt
from itertools import combinations
import json
from pathlib import Path
pairs=[(360,1087),(420,1231),(960,2851),(1200,3691),(4860,14557),(7080,20389),(7740,23017),(14940,43189)]
# Exhaustive depth-first include/exclude, pruning only impossible remaining sums.
def subsets(items,x,y):
    n=len(items); sx=[0]*(n+1); sy=[0]*(n+1)
    for i in range(n-1,-1,-1):
        sx[i]=sx[i+1]+items[i][0]; sy[i]=sy[i+1]+items[i][1]
    def visit(i,a,b,chosen):
        if a<0 or b<0 or a>sx[i] or b>sy[i]: return
        if a==b==0:
            yield chosen; return
        if i==n: return
        u,v,label=items[i]
        yield from visit(i+1,a-u,b-v,chosen+[label])
        yield from visit(i+1,a,b,chosen)
    return list(visit(0,x,y,[]))
rows=[]
for m,p in pairs:
    D=[d for d in range(1,m+1) if m%d==0]; t=sum(D)
    assert all(p%d for d in range(2,isqrt(p)+1)) and m%p and t<=2*p-2 and m%6==0
    F=subsets([(d,m//d,d) for d in reversed(D)],t-p,t-2*m+1)
    orbits=[sorted({d,m//d}) for d in D if d<=m//d]
    G=subsets([(sum(o),sum(o),o) for o in sorted(orbits,key=sum,reverse=True)],t-p+1,t-p+1)
    F=[sorted(s) for s in F]; G=[sorted(d for o in s for d in o) for s in G]
    assert len(F)==len(G)==1 and 1 in F[0]
    A=set(D)-set(F[0]); B=set(D)-set(G[0]); C=lambda s:{m//d for d in s}
    assert sum(A)==p and sum(C(A))==2*m-1 and C(B)==B and sum(B)==p-1
    for k in range(1,44):
        N=m*p**k; S={d*p**j for j in range(k+1) for d in (A if j==0 else C(A) if j==k else B)}
        assert len(S)==2*len(A)+(k-1)*len(B) and sum(S)==2*N and {N//d for d in S}==S and 1 not in S
    rows.append(dict(m=m,p=p,divisors=D,sigma=t,F=F,G=G,outer_count=len(F),esp_outer_count=sum(1 not in s for s in F),symmetric_count=len(G)))
    print(m,p,t,len(D),F,G,flush=True)
assert len({p for m,p in pairs})==8 and all(m%q for m,p in pairs for n,q in pairs if p!=q)
Path(__file__).with_name('independent_certificates.json').write_text(json.dumps(rows,indent=2)+'\n')
print('8/8; 344 explicit constructions; disjointness OK')
