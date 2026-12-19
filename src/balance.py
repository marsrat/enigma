"""Examine the September anomaly by a different statistic from adjacent
doubles: under-dispersion of individual letter counts. Exact reference
values for independent uniform draws (not an exact Enigma probability).
For observed counts n_i, S=sum_i choose(n_i,2) is all-position collisions.
Separately estimate a conditional block test by shuffling only the known
letters. Do not conflate a tail area with a posterior about cipher type.
"""
from machine import *
from collections import Counter
from functools import lru_cache
from math import comb
import numpy as np
def collisions(s):return sum(comb(v,2) for v in Counter(s).values())
def minimum(n,k):
    if not k:return 0 if n==0 else 10**9
    q,r=divmod(n,k);return k*q*(q-1)//2+q*r
@lru_cache(None)
def ways(n,k,cap):
    if cap<minimum(n,k):return 0
    if n<=1:return k if n else 1
    if cap>=comb(n,2):return k**n
    return sum(comb(n,c)*ways(n-c,k-1,cap-comb(c,2)) for c in range(n+1) if comb(c,2)+minimum(n-c,k-1)<=cap)
def tail(s,k):
    n=len(s);c=collisions(s)
    return ways(n,k,c)/k**n
def blocks(s):
    return sum(collisions(s[i:i+5].replace('-','')) for i in range(0,len(s),5))
def conditional(s,seed,reps):
    # Fixed observed histogram and grid alignment; no imputation.
    pos=np.array([j for j,ch in enumerate(s) if ch!='-'])
    a=np.array([ord(s[j])-65 for j in pos],'i1')
    left=[];right=[]
    for i,x in enumerate(pos):
        for j in range(i+1,min(len(pos),i+5)):
            if pos[j]//5==x//5:left.append(i);right.append(j)
    ob=blocks(s);assert (a[left]==a[right]).sum()==ob
    rng=np.random.default_rng(seed);count=0
    for i in range(0,reps,5000):
        u=rng.permuted(np.tile(a,(min(5000,reps-i),1)),axis=1)
        count+=int(((u[:,left]==u[:,right]).sum(1)<=ob).sum())
    return count,reps
def main(reps):
    # Confirm dynamic programming on all strings of small binary alphabets.
    for k in [2,3,4]:
        for n in range(1,7):
            dist=Counter(collisions(x) for x in product(range(k),repeat=n))
            for h in range(n*(n-1)//2+1):
                assert sum(f for u,f in dist.items() if u<=h)==ways(n,k,h)
    raw=messages();day=['BYQMZ','FKQLZ','XFEDT'];out={}
    for j,key in enumerate(day+['EHSTQ','RXPSB','KLJBO','LXACA','QTXMA','SZAEJ']):
        s=raw[key]['ct'];x=s.replace('-','');hist=Counter(x);c=collisions(x);n=len(x)
        rec=dict(n=n,counts={z:hist[z] for z in ABC},missing=''.join(z for z in ABC if not hist[z]),collisions=c,
                 min26=minimum(n,26),ic=c/comb(n,2),blocks=blocks(s))
        if c-minimum(n,26)<36:rec['low26']=tail(x,26)
        if 'J' not in x and c-minimum(n,25)<36:rec['low25']=tail(x,25)
        if j<3:rec['conditional_grid']=conditional(s,91041+j,reps)
        out[key]=rec
        print(key,{k:v for k,v in rec.items() if k!='counts'},flush=True)
    # Fixed pair and alphabet only. A pre-selection adjustment would be
    # necessary if testing arbitrary combinations or cherry-picked features.
    a=out['FKQLZ'];b=out['XFEDT'];joint=a['low25']*b['low25']
    print('For specified FKQLZ and XFEDT: uniform 25-letter tail product',joint)
    print('Joint specified J missing + two underdispersion thresholds, iid 26',joint*(25/26)**(a['n']+b['n']))
    print('Conservative union bound for any common absent letter',26*joint*(25/26)**(a['n']+b['n']))
    ctl=json.loads((ROOT/'data/controls.json').read_text())
    checks=[]
    for key,m in ctl.items():
        s=m['ct'].replace('-','')
        if len(s)<60:continue
        n=len(s);v=collisions(s)
        checks.append((tail(s,26) if v-minimum(n,26)<32 else 1,key,n))
    print('Control records >=60 (non-independent), number, four smallest or censored where excess >=32',len(checks),sorted(checks)[:4])
    (ROOT/'results/balance.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':
    import sys
    main(int(sys.argv[1]) if len(sys.argv)>1 else 200000)

