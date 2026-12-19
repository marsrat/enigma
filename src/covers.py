"""An error-tolerant crib sweep by covering designs.
Choose a small collection of exact submenus such that every set of
<= t wrong known positions is disjoint from at least one submenu.
Self-conflicting letters are forced omissions charged against t. Positions
with no observation / no guess are free and not in the metric.
All 60 orders and all normalized local paths by default. The full raw
ciphertext is immutable. A hit still needs whole-message and source review.
"""
from cribs import *
from itertools import combinations
import random
import rank as reviewer
# Do not evict the active 60-order set between adjacent masks.
reviewer.scrambler=functools.lru_cache(60)(scrambler)
def design(loc,ct,phrase,err,edges=14,seed=111,initial=()):
    n=len(loc);assert n-err>=edges,(n,err,edges)
    rng=random.Random(seed)
    errors=math.comb(n,err)
    if errors>2000000:raise ValueError(('choose smaller radius or span',errors))
    # Bit i in avoid[j] is set when the ith hypothetical bad set
    # includes j. A covered bad set touches no selected menu equation.
    a=np.zeros((n,errors),bool)
    if err:
        allbad=np.fromiter((h for c in combinations(range(n),err) for h in c),dtype='i4').reshape(-1,err)
        a[allbad.ravel(),np.repeat(np.arange(errors),err)]=True
    avoid=[int.from_bytes(x,'little') for x in np.packbits(a,axis=1,bitorder='little')]
    un=(1<<errors)-1
    def hits(mask):
        v=0
        for i in mask:v|=avoid[i]
        return un&~v
    def make(ix):
        selected={loc[i] for i in ix}
        return ''.join(c if i in selected else '.' for i,c in enumerate(phrase))
    for old in initial:
        if len(old)!=len(phrase):continue
        chosen=[j for j,z in enumerate(loc) if old[z]==phrase[z]]
        if len(chosen)==sum(x!='.' for x in old):un^=hits(chosen)
    while un:
        # Force the next design point to cover one still uncovered set.
        # Randomized greedy balances coverage and the cost of cyclic menus.
        anchor=(un&-un).bit_length()-1
        pick=[i for i in range(n) if not a[i,anchor]]
        best=-1;menu=None
        for trial in range(24 if errors<250000 else 14):
            mask=rng.sample(pick,edges);h=hits(mask);score=h.bit_count()
            if score*1.08<=best:continue
            phrase_mask=make(mask)
            loop=len(compile_menu(ct,phrase_mask,0)[2])
            if loop:score*=1.05+(loop<=3)*.03
            if score>best:best=score;menu=(phrase_mask,h,loop)
            if len(pick)==edges:break
        p,h,loop=menu;un^=h
        yield p,loop,h.bit_count(),un.bit_count()
def make_plan(t,ct,p,o,err,edges,seed):
    sub=ct[o:o+len(p)];assert len(sub)==len(p)
    known=[j for j,(x,y) in enumerate(zip(p,sub)) if x not in '.-?' and y!='-']
    choose=[j for j in known if p[j]!=sub[j]]
    clashes=len(known)-len(choose)
    if clashes>err:return [],[]
    tasks=[];layers=[]
    # Save the lower-radius results first, so a partial run is meaningful.
    for e in range(clashes,err+1):
        if len(choose)-(e-clashes)<edges:raise ValueError('too few constraints')
        for mask,loop,gain,left in design(choose,sub,p,e-clashes,edges,seed+e,[x['crib'] for x in tasks]):
            tasks.append(dict(crib=mask,at=o+1,k=len(p),ct=sub,edges=edges,loop=loop,hyp=p,layer=e,added=gain,left=left))
        layers.append(dict(max_errors=e,through=len(tasks),placements=math.comb(len(choose),e-clashes),known=len(known),forced=clashes))
    return tasks,layers
def filter_hits(z,sub,p,ref,err):
    ans={};sym=np.array([ABC.find(x) for x in p]);diffbest=999;nboards=0
    sel=(sym>=0)&np.array([x!='-' for x in sub])
    for w,arr in z.items():
        passed=[]
        for ids,b in expand(arr):
            if not len(b):continue
            nboards+=len(b)
            text=decipher(w,sub,ids,b,ref)
            dif=np.sum((text!=sym)&sel,axis=1)
            diffbest=min(diffbest,int(dif.min()));keep=dif<=err
            if not keep.any():continue
            v=np.zeros(int(keep.sum()),hitdt);v['id']=ids[keep];v['p']=b[keep];v['pairs']=10
            passed.append(v)
        if passed:ans[w]=np.concatenate(passed)
    return ans,diffbest,nboards
def main(a):
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True);t=a.target
    meta=d/'plan.json';journal=d/'journal.jsonl';m=msg(t);ct=m['ct'];o=a.at-1;p=a.hyp.upper()
    cfg=dict(target=t,ref=a.ref,ct=ct,ind=m['ind'],hyp=p,at=a.at,errors=a.errors,seed=a.seed,edges=a.edges,orders=a.orders)
    if meta.exists():
        saved=json.loads(meta.read_text())
        for k in cfg:assert saved[k]==cfg[k]
        cfg=saved;tasks=cfg['tasks']
    else:
        tasks,layers=make_plan(t,ct,p,o,a.errors,a.edges,a.seed)
        cfg.update(tasks=tasks,layers=layers)
        meta.write_text(json.dumps(cfg,indent=1))
    print(now(),t,a.at,p,len(tasks),cfg['layers'],flush=True)
    if a.plan:return
    prev={json.loads(x)['job'] for x in journal.read_text().splitlines()} if journal.exists() else set()
    orders=ORDERS if a.orders=='ALL' else a.orders.split(',')
    end=dt.datetime.fromisoformat(a.until).timestamp()
    for i,x in enumerate(tasks):
        if i in prev:continue
        if (d/'STOP').exists() or time.time()>=end:print(now(),'paused',i);return
        start=time.time()
        r=run(x['ct'],x['crib'],0,a.ref,orders,a.threads,cap=a.cap)
        q,best,nboards=filter_hits(r,x['ct'],p,a.ref,a.errors)
        if q:np.savez(d/f'{i:06d}.npz',**q)
        cnt=sum(map(len,q.values()))
        row=dict(**x,job=i,raw=sum(map(len,r.values())),expanded=nboards,best=best,count=cnt,secs=round(time.time()-start,4),end=now())
        with journal.open('a') as f:f.write(json.dumps(row)+'\n')
        print(row['end'],i,x['layer'],x['left'],x['crib'],row['raw'],nboards,best,cnt,row['secs'],flush=True)
    print(now(),'done',flush=True)
    screen(a.tag)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('target');p.add_argument('tag');p.add_argument('hyp')
    p.add_argument('--errors',type=int,default=5);p.add_argument('--at',type=int,default=1);p.add_argument('--edges',type=int,default=14)
    p.add_argument('--threads',type=int,default=8);p.add_argument('--ref',default='B');p.add_argument('--cap',type=int,default=40000)
    p.add_argument('--seed',type=int,default=4141);p.add_argument('--orders',default='ALL');p.add_argument('--plan',action='store_true')
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    main(p.parse_args())
