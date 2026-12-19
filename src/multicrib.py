"""Cover substitution patterns AND enforce the indicator in each menu.
Only the specified list of starts and ring restrictions are searched.
A solution here is an exact 10-lead setting whose raw reading matches
part of a guess to a specified tolerance. Such a hit is not a decryption.
"""
from anchor import *
from covers import design
from itertools import combinations
from jsearch import keyset
def plan(ct,raw,edges,seed):
    n=len(ct);hyps=[];tasks=[];lookup={}
    for line in raw.splitlines():
        line=line.split('#')[0].strip()
        if not line:continue
        off,r,p=line.split();o=int(off)-1;t=int(r)
        assert o>=0 and o+len(p)<=n and all(c in ABC+'.' for c in p)
        phrase='.'*o+p+'.'*(n-o-len(p))
        loc=[i for i in range(n) if phrase[i] in ABC and ct[i] in ABC]
        allowed=[i for i in loc if phrase[i]!=ct[i]]
        forced=len(loc)-len(allowed);e=t-forced;ix=len(hyps)
        h=dict(full=phrase,at=o+1,guess=p,t=t,known=len(loc),forced=forced,masks=[],coverage=0)
        hyps.append(h)
        if e<0:continue
        assert len(allowed)-e>=edges,(p,allowed,edges,t)
        old=[m for m in lookup if all(a=='.' or a==b for a,b in zip(m,phrase))]
        masks=old.copy()
        for mask,cycle,gain,left in design(allowed,ct,phrase,e,edges,seed+ix,old):
            assert mask not in lookup
            lookup[mask]=len(tasks);tasks.append(dict(mask=mask,cycle=cycle,gain=gain,owners=[]))
            masks.append(mask)
        # Independent combinatorial check using bit sets.
        bits=[sum(1<<j for j,c in enumerate(m) if c!='.') for m in masks]
        for bad in combinations(allowed,e):
            unusable=sum(1<<j for j in bad)
            assert any(not (mask&unusable) for mask in bits)
            h['coverage']+=1
        h['masks']=[lookup[m] for m in masks]
        for j in h['masks']:tasks[j]['owners'].append(ix)
    return hyps,tasks
def validate(c,m,choices):
    st,r=setting(c['physical'],choices);assert r==c['ring'] and st==c['start']
    w=c['order'];b=c['board'];ref=m['ref'];g,e=m['ind'].split()
    assert len(b.split())==10
    assert index(w,r,st,len(m['ct']))==c['id']
    assert crypt(w,r,g,b,e,ref)==st==external(w,r,g,b,e,ref)
    assert crypt(w,r,st,b,m['ct'],ref)==c['raw']
    assert external(w,r,st,b,c['raw'],ref)==m['ct']
    assert crypt(w,r,st,b,c['raw'],ref)==m['ct']
def review(d,limit=200):
    cfg=json.loads((d/'plan.json').read_text());journal=d/'journal.jsonl'
    arr=[json.loads(s) for s in journal.read_text().splitlines()] if journal.exists() else []
    done={q['job'] for q in arr};assert len(done)==len(arr)
    hits={};ct=cfg['ct'];hyp=cfg['hypotheses']
    for x in arr:
        for hit in x['hits']:
            k=(hit['order'],hit['physical'],hit['board'])
            if k in hits:assert hits[k]==hit
            else:hits[k]=hit
    count=collections.Counter()
    for i,h in enumerate(hits.values()):
        if i<limit:validate(h,cfg,cfg['choices'])
        scores=[]
        for j,q in enumerate(hyp):
            err=[i+1 for i,(u,v) in enumerate(zip(h['raw'],q['full'])) if u in ABC and v in ABC and u!=v]
            if len(err)<=q['t']:
                count[j]+=1;scores.append(dict(hyp=j,bad=err))
        assert scores
        h['fits']=scores
    per=[dict(guess=q['guess'],at=q['at'],t=q['t'],eligible=bool(q['coverage']),
        complete=set(q['masks'])<=done,hits=count[i]) for i,q in enumerate(hyp)]
    hist=collections.Counter(min(len(a['bad']) for a in v['fits']) for v in hits.values())
    out=dict(tag=d.name,complete=done==set(range(len(cfg['tasks']))),done=len(done),
        masks=len(cfg['tasks']),hypotheses=len(hyp),raw=sum(x['raw'] for x in arr),
        expanded=sum(x['expanded'] for x in arr),before_dedup=sum(len(x['hits']) for x in arr),
        physical_fits=len(hits),double_checked=min(len(hits),limit),distances=dict(sorted(hist.items())))
    print(now(),out,flush=True)
    def quality(x):return min(len(p['bad']) for p in x['fits']),-max(hyp[p['hyp']]['known'] for p in x['fits'])
    ordered=sorted(hits.values(),key=quality)
    with (d/'review.json').open('w') as fh:json.dump(dict(summary=out,table=per,hits=ordered),fh,indent=1)
    for h in ordered[:6]:print(h,flush=True)
def main(a):
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True);journal=d/'journal.jsonl';meta=d/'plan.json'
    m=msg(a.target);ct=m['ct'];n=len(ct);g,enc=m['ind'].split();choices=keyset(a.keys,m['ind'])
    orders=ORDERS if a.orders=='ALL' else a.orders.split(',')
    orders=[w for w in orders if all(b!=c for b,c in zip(w,a.adjacent))]
    valid=rings(a.banned,a.unique);nr=sum(int(r).bit_count() for r in valid)
    assert nr and orders and choices
    inp=(ROOT/'data'/a.file).read_text(encoding='utf-8-sig')
    cfg=dict(target=a.target,ct=ct,ind=m['ind'],choices=list(choices),banned=a.banned,unique=a.unique,
        nrings=nr,orders=orders,ref=a.ref,edges=a.edges,seed=a.seed,source=a.file,input=inp)
    if meta.exists():
        old=json.loads(meta.read_text())
        for k,v in cfg.items():assert old[k]==v,k
        hyps=old['hypotheses'];tasks=old['tasks']
    else:
        hyps,tasks=plan(ct,inp,a.edges,a.seed)
        meta.write_text(json.dumps(dict(**cfg,hypotheses=hyps,tasks=tasks),indent=1))
    played={json.loads(r)['job'] for r in journal.read_text().splitlines()} if journal.exists() else set()
    print(now(),len(hyps),'hypotheses',len(tasks),'masks',len(played),'already done',sum(h['coverage'] for h in hyps),'maximal bad sets checked',len(choices),nr,len(orders),len(choices)*nr*len(orders),'settings per mask',flush=True)
    if a.plan:return
    stop=dt.datetime.fromisoformat(a.until).timestamp()
    checks=[]
    for x in hyps:
        places=[i for i,c in enumerate(x['full']) if c in ABC and ct[i] in ABC]
        checks.append((places,np.array([ABC.index(x['full'][i]) for i in places],'u1'),x['t']))
    with cf.ThreadPoolExecutor(a.threads) as pool:
        for j,x in enumerate(tasks):
            if j in played:continue
            if time.time()>=stop or (d/'STOP').exists():print(now(),'paused',j);return
            bgn=time.time();menu=menus(ct,m['ind'],choices,x['mask'])
            fs={w:pool.submit(one,w,a.ref,n,g,choices,valid,menu,a.cap) for w in orders}
            hits=[];total=0;raw=0
            for w,f in fs.items():
                subs=f.result();raw+=len(subs)
                if not len(subs):continue
                base=windows(w,n,g,choices)[1]
                for phys,b in expand(subs):
                    if not len(b):continue
                    total+=len(b);ids=project({'id':phys},base);text=decipher(w,ct,ids,b,a.ref)
                    keep=np.zeros(len(ids),bool)
                    for ix in x['owners']:
                        places,goal,t=checks[ix]
                        keep|=(text[:,places]!=goal).sum(1)<=t
                    for i in np.flatnonzero(keep):
                        st,ring=setting(phys[i],choices)
                        hit=dict(order=w,ring=ring,start=st,board=plugs(b[i]),raw=strpt(text[i]),
                            physical=int(phys[i]),id=int(ids[i]))
                        if len(hits)<2:validate(hit,cfg,choices)
                        hits.append(hit)
            row=dict(job=j,mask=x['mask'],raw=raw,expanded=total,hits=hits,end=now(),secs=round(time.time()-bgn,4))
            with journal.open('a') as fp:fp.write(json.dumps(row)+'\n')
            if hits or not j%5:print(row['end'],j,x['mask'],raw,total,len(hits),row['secs'],flush=True)
    review(d)
if __name__=='__main__':
    if sys.argv[1]=='review':review(ROOT/'results'/sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 200)
    else:
        p=argparse.ArgumentParser()
        p.add_argument('target');p.add_argument('tag');p.add_argument('file')
        p.add_argument('--ref',default='B');p.add_argument('--banned',default='');p.add_argument('--unique',action='store_true')
        p.add_argument('--keys',default='regular');p.add_argument('--adjacent',default='');p.add_argument('--orders',default='ALL')
        p.add_argument('--threads',type=int,default=3);p.add_argument('--cap',type=int,default=50000)
        p.add_argument('--plan',action='store_true');p.add_argument('--edges',type=int,default=10)
        p.add_argument('--seed',type=int,default=615160)
        p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
        main(p.parse_args())
