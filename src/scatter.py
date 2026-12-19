"""Sample consistent submenus of longer but uncertain candidate texts.

Each selected position is a hard equation. A solution to the full
unconstrained span is retained only if it agrees beyond the equations
by the specified additional margin. Self-clashes are always charged.
This is a reproducible incomplete test, not an exhaustive rejection.
"""
from covers import *
from collections import defaultdict
def candidates(ct,rows,seed,tries,edges=14):
    rng=random.Random(seed);seen=set();families=[];examples=[]
    for line in rows:
        if line.startswith('#') or not line.strip():continue
        cfg=line.split()
        pos,hyp=cfg[:2];reps=int(cfg[2]) if len(cfg)>2 else tries
        bonus=int(cfg[3]) if len(cfg)>3 else 4
        assert set(hyp)<=set(ABC+'.')
        offsets=list(range(len(ct)-len(hyp)+1)) if pos=='*' else [int(s)-1 for s in pos.split(',')]
        for o in offsets:
            n=len(hyp);sub=ct[o:o+n];assert o>=0 and len(sub)==n,(hyp,pos,len(ct))
            known=[i for i in range(n) if hyp[i] in ABC and sub[i] in ABC]
            possible=[i for i in known if hyp[i]!=sub[i]];m=len(possible)
            if m<edges+bonus:continue
            fit=edges+bonus
            if m<fit:continue
            # Mix local and distributed draws. Prefer short closed loops.
            # Keep the ordering randomized within each round.
            tally=np.zeros(n);bucket=[]
            for j in range(reps):
                options=[]
                for t in range(12):
                    s=sorted(rng.sample(possible,edges))
                    mask=''.join(hyp[i] if i in s else '.' for i in range(n))
                    root=(o+s[0],mask.strip('.'))
                    if root in seen:continue
                    _,_,loop=compile_menu(sub,mask,0)
                    v=len(loop)
                    cost=(3.6 if not v else v*.15)+float(tally[s].sum())/max(2,j+1)+rng.random()*.45
                    options.append((cost,v,s,mask,root))
                if not options:continue
                _,v,s,mask,root=min(options);seen.add(root);tally[s]+=1
                bucket.append(dict(at=o+1,k=n,ct=sub,crib=mask,edges=edges,loop=v,hyp=hyp,known=len(known),needed=fit))
            families.append(dict(guess=hyp,at=o+1,n=len(known),clash=len(known)-m,menus=len(bucket),needed=fit))
            examples.append(bucket)
    todo=[]
    while any(examples):
        # Every phrase gets at least one trial before the next round.
        live=[x for x in examples if x];rng.shuffle(live)
        for x in live:todo.append(x.pop(0))
    return todo,families
def go(a):
    t=a.target;m=msg(t);ct=m['ct'];d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True)
    journal=d/'journal.jsonl';meta=d/'plan.json';lines=(ROOT/'data'/a.file).read_text().splitlines()
    cfg=dict(target=t,ref=a.ref,orders=a.orders,ind=m['ind'],ct=ct,seed=a.seed,tries=a.tries,edges=a.edges,lines=lines)
    if meta.exists():
        cur=json.loads(meta.read_text())
        for k in cfg:assert cfg[k]==cur[k]
        cfg=cur;tasks=cfg['tasks']
    else:
        tasks,families=candidates(ct,lines,a.seed,a.tries,a.edges)
        cfg.update(tasks=tasks,families=families);meta.write_text(json.dumps(cfg,indent=1))
    prev={json.loads(r)['job'] for r in journal.read_text().splitlines()} if journal.exists() else set()
    stop=dt.datetime.fromisoformat(a.until).timestamp()
    orders=ORDERS if a.orders=='ALL' else a.orders.split(',')
    print(now(),t,len(cfg['families']),'families',len(tasks),'samples',len(prev),'complete',flush=True)
    if a.plan:return
    for i,x in enumerate(tasks):
        if i in prev:continue
        if (d/'STOP').exists() or time.time()>=stop:print(now(),'paused',i);return
        start=time.time()
        h=run(x['ct'],x['crib'],0,a.ref,orders,a.threads,cap=a.cap)
        z,best,nboards=filter_hits(h,x['ct'],x['hyp'],a.ref,x['known']-x['needed'])
        if z:np.savez(d/f'{i:06d}.npz',**z)
        cnt=sum(map(len,z.values()))
        rec=dict(**x,job=i,count=cnt,raw=sum(map(len,h.values())),expanded=nboards,best=best,secs=round(time.time()-start,4),end=now())
        with journal.open('a') as f:f.write(json.dumps(rec)+'\n')
        if cnt or not i%10:print(now(),i,x['hyp'],x['at'],nboards,best,cnt,rec['secs'],flush=True)
    print(now(),'done',flush=True)
    screen(a.tag)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('target');p.add_argument('tag');p.add_argument('file')
    p.add_argument('--seed',type=int,default=612537);p.add_argument('--edges',type=int,default=14);p.add_argument('--tries',type=int,default=32)
    p.add_argument('--plan',action='store_true');p.add_argument('--threads',type=int,default=4)
    p.add_argument('--ref',default='B');p.add_argument('--orders',default='ALL');p.add_argument('--cap',type=int,default=60000)
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    go(p.parse_args())
