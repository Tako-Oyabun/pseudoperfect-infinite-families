#!/usr/bin/env python3
"""Independent exact two-coordinate bitset DP; counts capped at two."""
from pathlib import Path
from math import isqrt
import csv

def count(items,x,y):
    seen=[0]*(x+1); multi=[0]*(x+1); seen[0]=1
    mask=(1<<(y+1))-1
    for a,b in items:
        if a>x or b>y: continue
        for i in range(x,a-1,-1):
            shifted=(seen[i-a]<<b)&mask
            multi[i]|=((multi[i-a]<<b)&mask)|(seen[i]&shifted)
            seen[i]|=shifted
    return ((seen[x]>>y)&1)+((multi[x]>>y)&1)

for row in csv.DictReader((Path(__file__).parent/'certificates.csv').open()):
    m,p=map(int,(row['m'],row['p']))
    D=sorted({x for d in range(1,isqrt(m)+1) if m%d==0 for x in (d,m//d)})
    t=sum(D); x,y=t-p,t-2*m+1
    assert p>1 and all(p%d!=0 for d in range(2,isqrt(p)+1)) and m%p and t<=2*p-2
    a=count([(d,m//d) for d in D],x,y)
    e=count([(d,m//d) for d in D if d!=1],x,y)
    z=t-p+1; dp=[0]*(z+1); dp[0]=1
    for d in D:
        if d>m//d: continue
        w=d if d*d==m else d+m//d
        for j in range(z,w-1,-1): dp[j]+=dp[j-w]
    assert (a,e,dp[z])==(1,0,1)
    print(m,p,a,e,dp[z])
print('PASS: independent bitset and orbit-DP counts agree for all eight families.')
