"""Loss of exactly one consecutive segment *after* encipherment.
Unlike shortform.py this shifts the rotors beyond the observed grid.
No such loss has been established for LXACA. This is an experiment.
Keep the missing positions as dashes at every stage. Never supply them
from the guessed phrase when replaying. Other substitutions are allowed
only in ranking the unmodified machine output against the hypothesis.

Input file contains radius, positions of first gap (* or 1-based integers
separated by commas), and a full proposed reading longer than the record.
"""
from covers import *
def compatible(job,c,h):
    return len(job['mask'])==len(h) and all(a=='.' or (a==b and u==v) for a,b,u,v in zip(job['mask'],h,job['sub'],c))
def prepare(ct,spec,depth,seed):
    tasks=[];families=[]
    assert '-' not in ct
    for row in spec:
        if not row.strip() or row.startswith('#'):continue
        err,pos,h=row.split()
        err=int(err);n=len(h);gap=n-len(ct)
        assert gap>0 and set(h)<=set(ABC)
        for g in (range(len(ct)+1) if pos=='*' else [int(v)-1 for v in pos.split(',')]):
            assert 0<=g<=len(ct)
            c=ct[:g]+'-'*gap+ct[g:]
            loc=[i for i,(a,b) in enumerate(zip(c,h)) if a!='-' and a!=b]
            forced=len(ct)-len(loc);r=err-forced;idx=len(families)
            z=dict(full=h,sub=c,at=g+1,lost=gap,errors=err,forced=forced,cases=0,menus=0)
            families.append(z)
            if r<0:continue
            old=[]
            for job in tasks:
                if compatible(job,c,h):
                    old.append(job['mask']);job['uses'].append(idx)
            subset=list(old)
            for mask,loop,add,rest in design(loc,c,h,r,depth,seed+idx,old):
                subset.append(mask)
                tasks.append(dict(mask=mask,sub=c,loop=loop,uses=[idx],new=add,left=rest))
            for omit in combinations(loc,r):
                assert any(all(x[j]=='.' for j in omit) for x in subset)
                z['cases']+=1
            z.update(menus=len(subset),reused=len(old))
            assert z['cases']==math.comb(len(loc),r)
    # Cheap offsets and strong coverage first, in turn for each family.
    group=collections.defaultdict(list)
    for t in tasks:group[t['uses'][0]].append(t)
    out=[]
    while any(group.values()):
        live=[v[0] for v in group.values() if v]
        out.extend(sorted(live,key=lambda x:(-len(x['uses']),x['loop'] or 100)))
        for v in group.values():
            if v:v.pop(0)
    assert len(out)==len(tasks)
    return out,families
def one(job,families,ind,ref,orders,threads,cap):
    raw=run(job['sub'],job['mask'],0,ref,orders,threads,cap=cap)
    g,e=ind.split();hits=[];tested=bodies=0
    for ix in job['uses']:
        z=families[ix];sub=z['sub'];h=z['full']
        assert compatible(job,sub,h)
        res,best,visited=filter_hits(raw,sub,h,ref,z['errors'])
        tested+=visited
        for w,arr in res.items():
            bodies+=len(arr)
            for row in arr:
                p=plugs(row['p']);i=int(row['id']);text=plain(w,i,p,sub,ref)
                dist=sum(a!=b and a!='-' for a,b in zip(text,h))
                assert dist<=z['errors']
                rec=dict(family=ix,order=w,path=i,plugboard=p,raw=text,distance=dist,headers=[])
                for ring,start,dif in recover(w,i,p,len(h),ind,ref):
                    assert external(w,ring,g,p,e,ref)==crypt(w,ring,g,p,e,ref)==start
                    assert external(w,ring,start,p,text,ref)==crypt(w,ring,start,p,text,ref)==sub
                    assert external(w,ring,start,p,sub,ref)==text
                    rec['headers'].append([ring,start])
                hits.append(rec)
    return dict(raw=sum(map(len,raw.values())),expanded=tested,bodies=bodies,hits=hits)
def test():
    x=msg('XIVFG');p=x['pt'];w=x['w'];ct=x['ct']
    assert x['st']==x['derived'] and p=='WOBLEIBTZAHLENMELDUNGFRAGE'
    for k,j in [(8,1),(9,6),(20,6)]:
        short=ct[:k]+ct[k+j:];v='B'+p[1:-1]+'H'
        assert len(short)==len(p)-j
        t,f=prepare(short,[f'2 * {v}'],14,191)
        found=False
        for a in t:
            if k not in a['uses']:continue
            if a['mask'][0]!='.' or (k+j<len(p) and a['mask'][-1]!='.'):continue
            s=one(a,f,x['ind'],'B',[w],1,100000)
            for r in s['hits']:
                if r['family']==k and [x['ring'],x['st']] in r['headers'] and board(r['plugboard'])==board(x['plug']):
                    assert r['raw']==p[:k]+'-'*j+p[k+j:];found=True;break
            if found:break
        assert found,(j,k)
        print('Control XIVFG',k+1,j,len(t),'menus, recovered original board, rings, start and observed letters.',flush=True)
def main(a):
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True);journal=d/'journal.jsonl';meta=d/'plan.json'
    m=msg(a.target);ct=m['ct'];lines=(ROOT/'data'/a.file).read_text().splitlines()
    cfg=dict(target=a.target,ref=a.ref,ind=m['ind'],ct=ct,orders=a.orders,seed=a.seed,edges=a.edges,lines=lines,loss='one post-keying segment')
    if meta.exists():
        old=json.loads(meta.read_text())
        for k in cfg:assert old[k]==cfg[k]
        cfg=old
    else:
        jobs,families=prepare(ct,lines,a.edges,a.seed)
        cfg.update(tasks=jobs,hypotheses=families)
        meta.write_text(json.dumps(cfg,indent=1))
    t=cfg['tasks'];f=cfg['hypotheses']
    print(now(),len(t),'distinct masks',len(f),'offsets',sum(x['cases'] for x in f),'damage sets',sum(x['menus'] for x in f),'mask uses',flush=True)
    if a.plan:return
    orders=ORDERS if a.orders=='ALL' else a.orders.split(',')
    prev={json.loads(r)['job'] for r in journal.read_text().splitlines()} if journal.exists() else set()
    limit=dt.datetime.fromisoformat(a.until).timestamp()
    for i,j in enumerate(t):
        if i in prev:continue
        if time.time()>=limit or (d/'STOP').exists():break
        start=time.time()
        row=one(j,f,m['ind'],a.ref,orders,a.threads,a.cap)
        row.update(job=i,secs=round(time.time()-start,4),end=now())
        with journal.open('a') as fil:fil.write(json.dumps(row)+'\n')
        if not i%10 or row['bodies']:
            print(row['end'],i,j['mask'],row['raw'],row['expanded'],row['bodies'],row['hits'][:3],row['secs'],flush=True)
    if not journal.exists():return
    rows=[json.loads(r) for r in journal.read_text().splitlines()]
    out={json.dumps(v):v for r in rows for v in r['hits']}
    total=dict(complete=len(rows)==len(t),menus=len(t),done=len(rows),raw=sum(r['raw'] for r in rows),completions_with_reuse=sum(r['expanded'] for r in rows),distinct_body_hits=len(out),header_fits=sum(len(r['headers']) for r in out.values()))
    (d/'review.json').write_text(json.dumps(dict(summary=total,hits=list(out.values())),indent=1))
    print(now(),total,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':test();sys.exit()
    p=argparse.ArgumentParser();p.add_argument('target');p.add_argument('tag');p.add_argument('file')
    p.add_argument('--seed',type=int,default=91853);p.add_argument('--edges',type=int,default=14)
    p.add_argument('--plan',action='store_true');p.add_argument('--threads',type=int,default=3)
    p.add_argument('--ref',default='B');p.add_argument('--orders',default='ALL')
    p.add_argument('--cap',type=int,default=100000);p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    main(p.parse_args())

