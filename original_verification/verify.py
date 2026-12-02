#!/usr/bin/env python3
"""Exact certificates for eight SP-but-not-ESP families; Python 3 standard library."""
from math import isqrt, gcd
from collections import defaultdict
import csv
from pathlib import Path

FAMILIES = [(360,1087),(420,1231),(960,2851),(1200,3691),(4860,14557),(7080,20389),(7740,23017),(14940,43189)]

def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))

def subsets(items):
    states=[(0,0,())]
    for x,y,S in items:
        states += [(a+x,b+y,T+S) for a,b,T in states]
    return states

def solutions(items, x, y):
    h=len(items)//2
    right=defaultdict(list)
    for a,b,S in subsets(items[h:]):
        if a<=x and b<=y: right[a,b].append(S)
    for a,b,S in subsets(items[:h]):
        for T in right.get((x-a,y-b),[]):
            yield tuple(sorted(S+T))

def check(m,p):
    D=tuple(d for d in range(1,m+1) if m%d==0)
    sig=sum(D)
    assert prime(p) and gcd(m,p)==1 and sig<=2*p-2
    x,y=sig-p,sig-2*m+1
    outer=sorted(solutions([(d,m//d,(d,)) for d in D],x,y))
    assert outer and all(1 in F for F in outer)
    orbits=[tuple(sorted({d,m//d})) for d in D if d<=m//d]
    middle=sorted(solutions([(sum(O),0,O) for O in orbits],sig-p+1,0))
    assert middle
    F,G=outer[0],middle[0]
    A=set(D)-set(F); B=set(D)-set(G)
    C=lambda T:{m//d for d in T}
    assert sum(A)==p and sum(C(A))==2*m-1 and sum(B)==p-1 and C(B)==B
    for k in (1,2,3,4,8,16,32):
        n=m*p**k
        S=A|{d*p**k for d in C(A)}|{d*p**j for j in range(1,k) for d in B}
        assert 1 not in S and sum(S)==2*n and all(n%d==0 and n//d in S for d in S)
    return [m,p,sig,len(D),x,y,len(outer),sum(1 not in T for T in outer),len(middle),' '.join(map(str,F)),' '.join(map(str,G))]

def main():
    rows=[check(m,p) for m,p in FAMILIES]
    cols=['m','p','sigma_m','divisor_count','omitted_sum','omitted_complement_sum','outer_count','ESP_outer_count','symmetric_middle_count','F','G']
    with (Path(__file__).parent/'certificates.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f,lineterminator='\n'); w.writerow(cols); w.writerows(rows)
    for row in rows: print(*row,sep=' | ')
    print('PASS: all eight families; exact finite certificates; explicit checks at seven exponents per family.')
if __name__=='__main__': main()
