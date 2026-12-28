#!/usr/bin/env python3
"""Independent Python check: exact f(n) for n<=6 by orbit tables,
graph6 decoding, and negative controls. No shared code with census.c
beyond the definitions."""
import itertools, json, sys
from collections import Counter

def tables(n):
    tab={}
    for k in range(n+1):
        edges=[(i,j) for i in range(k) for j in range(i+1,k)]
        eidx={e:t for t,e in enumerate(edges)}
        trans=[[eidx[tuple(sorted((p[i],p[j])))] for i,j in edges]
               for p in itertools.permutations(range(k))]
        t=[None]*(1<<len(edges))
        for mask in range(1<<len(edges)):
            if t[mask] is not None: continue
            orbit=set()
            for tr in trans:
                nm=0; mm=mask
                while mm:
                    b=(mm&-mm).bit_length()-1; nm|=1<<tr[b]; mm&=mm-1
                orbit.add(nm)
            rep=min(orbit)
            for nm in orbit: t[nm]=rep
        tab[k]=(edges,t)
    return tab

def unique_count(G,n,tab):
    edges=[(i,j) for i in range(n) for j in range(i+1,n)]
    adj=[[False]*n for _ in range(n)]
    for t,(i,j) in enumerate(edges):
        if G>>t & 1: adj[i][j]=adj[j][i]=True
    cnt=Counter()
    for r in range(n+1):
        eidx={e:t for t,e in enumerate(tab[r][0])}
        for S in itertools.combinations(range(n),r):
            pos={v:i for i,v in enumerate(S)}
            bits=[eidx[(pos[i],pos[j])] for i in S for j in S if i<j and adj[i][j]]
            for sub in range(1<<len(bits)):
                mask=0
                for t,b in enumerate(bits):
                    if sub>>t & 1: mask|=1<<b
                cnt[(r,tab[r][1][mask])]+=1
    return sum(1 for v in cnt.values() if v==1)

def g6_mask(g6):
    n=ord(g6[0])-63; bits=[]
    for ch in g6[1:]:
        v=ord(ch)-63
        bits += [(v>>(5-t))&1 for t in range(6)]
    mask=0; pos=0
    for j in range(1,n):
        for i in range(j):
            if bits[pos]:
                idx=sum(1 for a in range(n) for b in range(a+1,n) if (a,b)<(i,j))
                mask|=1<<idx
            pos+=1
    return n,mask

res=json.load(open("results.json"))
ok=True
for n in range(1,7):
    tab=tables(n); m=n*(n-1)//2; seen=set(); best=-1; arg=None
    for G in range(1<<m):
        rep=tab[n][1][G]
        if rep in seen: continue
        seen.add(rep)
        u=unique_count(rep,n,tab)
        if u>best: best,arg=u,rep
    exp=res["exact"][str(n)]
    good = (best==exp["f"] and arg==exp["argmax_mask"] and len(seen)==exp["types"])
    print(f"n={n} types={len(seen)} f={best} argmax={arg} {'OK' if good else 'MISMATCH'}")
    ok &= good
# graph6 consistency for all stated graphs
for name in ["exact","lower_bounds"]:
    for n,exp in res[name].items():
        gn,gm=g6_mask(exp["graph6"])
        good=(gn==int(n) and gm==exp["argmax_mask"] if name=="exact" else gn==int(n) and gm==exp["mask"])
        print(f"graph6 {name} n={n} {'OK' if good else 'MISMATCH'}")
        ok &= good
# negative controls: empty host and complete host have exactly
# {empty graph, empty spanning graph} resp. plus K_n itself = 2 resp. 3 (n>1)
for n in range(2,7):
    tab=tables(n); m=n*(n-1)//2
    u_empty=unique_count(0,n,tab); u_complete=unique_count((1<<m)-1,n,tab)
    good=(u_empty==2 and u_complete==3)
    print(f"control n={n} empty={u_empty} complete={u_complete} {'OK' if good else 'MISMATCH'}")
    ok &= good
print("ALL CHECKS PASS" if ok else "FAILURES")
sys.exit(0 if ok else 1)
