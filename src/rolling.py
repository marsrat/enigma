"""Slide one or more specified cribs and cover every substitution set.

A row is 'at[,at,...] errors pattern [edge count]' or '* errors pattern'.
Missing observations and dots are ignored. Required changes due to no-self
are charged. A previously completed job in THIS plan is never repeated.
An already covered exact reading can recur incidentally in a wider radius.
"""
from covers import *
import scatter
def roll(ct,rows,seed,tries,edges=14):
    todo=[];reports=[];spent=set();rng=random.Random(seed)
    for ln in rows:
        if not ln.strip() or ln.startswith('#'):continue
        pos,budget,p,*depth=ln.split()
        maxerr=int(budget);ned=int(depth[0]) if depth else edges
        assert set(p)<=set(ABC+'.') and maxerr>=0
        n=len(p);assert n<=len(ct)
        offsets=range(len(ct)-n+1) if pos=='*' else [int(i)-1 for i in pos.split(',')]
        for o in offsets:
            assert 0<=o<=len(ct)-n
            this=(o,p,maxerr);assert this not in spent,this
            spent.add(this)
            sub=ct[o:o+n]
            allknown=[i for i,(a,b) in enumerate(zip(p,sub)) if a in ABC and b in ABC]
            possible=[i for i in allknown if p[i]!=sub[i]];m=len(possible)
            clash=len(allknown)-m;err=maxerr-clash
            rep=dict(guess=p,at=o+1,n=len(allknown),clash=clash,menus=0,needed=len(allknown)-maxerr,covered=0)
            reports.append(rep)
            if err<0:continue
            count=min(ned,m-err)
            assert count>=12,(this,m,err,ned)
            masks=[];bucket=[]
            for mask,loop,added,left in design(possible,sub,p,err,count,rng.randint(1,2**30)):
                ed,_,cycle=compile_menu(sub,mask,0)
                assert len(ed)==count and len(cycle)==loop
                pm=sum(1<<k for k,c in enumerate(mask) if c in ABC)
                masks.append(pm)
                bucket.append(dict(crib=mask,at=o+1,k=n,ct=sub,edges=count,loop=loop,hyp=p,known=len(allknown),needed=rep['needed'],errors=maxerr,added=added,left=left))
            assert bucket[-1]['left']==0
            # Independent brute coverage certificate. If every maximal set
            # is avoided, a subset of it is avoided by the same mask.
            for damaged in combinations(possible,err):
                bits=sum(1<<j for j in damaged)
                assert any(not (bits&mask) for mask in masks)
                rep['covered']+=1
            rep['menus']=len(bucket)
            assert rep['covered']==math.comb(m,err)==sum(t['added'] for t in bucket)
            todo.append(bucket)
    # Interleave offsets. If paused, every viable region gets some tests.
    order=[]
    while any(todo):
        live=[ar for ar in todo if ar];rng.shuffle(live)
        for ar in live:order.append(ar.pop(0))
    return order,reports
def test():
    m=msg('ZNLZT');ct=m['ct'];w=m['w'];st=m['st'];ring=m['ring']
    guess='XOSTROWXOSTROWX';where=46
    t,rep=roll(ct,[f'{where} 1 {guess} 14'],719,0)
    sub=m['pt'][where-1:where-1+len(guess)]
    assert sum(a!=b for a,b in zip(sub,guess))==1
    right=index(w,ring,st,len(ct));want=board(m['plug']);found=0
    for x in t:
        if any(a!='.' and a!=b for a,b in zip(x['crib'],sub)):continue
        z=run(x['ct'],x['crib'],0,orders=[w]);f,_,_=filter_hits(z,x['ct'],guess,'B',1)
        for ids,b in expand(f[w]):
            for sel,global_id in lift(ids,len(ct),x['k'],where-1):
                for j in np.where((global_id==right)&(b[sel]==want).all(1))[0]:
                    assert strpt(decipher(w,ct,global_id[j:j+1],b[sel[j:j+1]])[0])==m['pt']
                    found+=1
    assert found
    print('ZNLZT one-error local menu, absolute path, ten leads, raw text match.',rep,found)
    t,rep=roll(ct,['* 2 XOPOTSCHKAXOPOTSCHKAX','1,2,3 3 ANROEMEINSBERTAXXX'],98,0,13)
    print('Mixed sweep coverage',len(rep),len(t),sum(r['covered'] for r in rep))
if __name__=='__main__':
    if sys.argv[1]=='test':test();sys.exit()
    p=argparse.ArgumentParser();p.add_argument('target');p.add_argument('tag');p.add_argument('file')
    p.add_argument('--seed',type=int,default=190711);p.add_argument('--edges',type=int,default=14)
    p.add_argument('--plan',action='store_true');p.add_argument('--threads',type=int,default=4)
    p.add_argument('--ref',default='B');p.add_argument('--orders',default='ALL');p.add_argument('--cap',type=int,default=100000)
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    p.add_argument('--strict',action='store_true',help='rank only header-compatible completions in the automatic review')
    a=p.parse_args();a.tries='rolling-v1'
    if a.strict:scatter.screen=lambda tag:screen(tag,True)
    scatter.candidates=roll
    scatter.go(a)
