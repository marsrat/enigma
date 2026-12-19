"""Exhaustive local crib searches. Persist all surviving partial boards
before any downstream screening. Exact, one-based labels in the JSON manifest.
Run 'src/cribs.py test' before a campaign after any changes to the engine.
"""
from bombe import *
from rank import decipher,testind,features,rank_matrix,strpt,display
import argparse,math,collections
ex=C.CDLL(str(ROOT/'build/expand.dll')).expand
ex.argtypes=[vp,ii,ii,vp,vp];ex.restype=ii
def msg(t):
    return messages().get(t) or json.loads((ROOT/'data/controls.json').read_text())[t]
@functools.lru_cache(10000)
def inverse(n,k,o):
    # The local schedule starts immediately before keypress o+1.
    # Enumerate every compatible global schedule, even if there is a
    # double step before, during, or after the proposed span.
    full=schedules(n)[0];small={bytes(x):i for i,x in enumerate(schedules(k)[0])}
    result=collections.defaultdict(list)
    for i,row in enumerate(full):
        d=int(row[o]);h=small[bytes(row[o:o+k]-d)]
        result[h].append((i,d//16,d%16))
    return result
def lift(ids,n,k,o):
    table=inverse(n,k,o)
    for h in np.unique(ids//17576):
        which=np.flatnonzero(ids//17576==h)
        for q,dl,dm in table[h]:
            s=ids[which]
            z=q*17576+((s//676-dl)%26)*676+((s//26-dm)%26)*26+(s-o)%26
            yield which,z.astype('i4')
def expand(hits,cap=500000):
    if not len(hits):return
    bs=np.empty((cap,26),'u1');ix=np.empty(cap,'i4')
    size=ex(hits.ctypes.data,len(hits),cap,bs.ctypes.data,ix.ctypes.data)
    if size<cap:
        yield hits['id'][ix[:size]],bs[:size]
    elif len(hits)>1:
        a=len(hits)//2
        yield from expand(hits[:a],cap);yield from expand(hits[a:],cap)
    else:yield from expand(hits,cap*4)
def test():
    m=msg('JBIYH');ct=m['ct'];w='541';start='TZU';ring='EXT'
    plug='AU BI CY ET FL HK MP NR OX QV';pt=crypt(w,ring,start,plug,ct)
    n=len(ct);id=index(w,ring,start,n);want=board(plug)
    for o,k in [(0,16),(3,14),(16,18),(24,17),(37,18)]:
        local=ct[o:o+k];ans=run(local,pt[o:o+k],0,orders=[w])
        found=0
        for ids,bs in expand(ans[w]):
            assert (bs[np.arange(len(bs))[:,None],bs]==np.arange(26)).all()
            assert np.all((bs>np.arange(26)).sum(1)==10)
            for pick,new in lift(ids,n,k,o):
                match=(new==id)&(bs[pick]==want).all(1)
                found+=int(match.sum())
                text=decipher(w,ct,new,bs[pick])
                assert np.all(text[:,o:o+k]==num(pt[o:o+k]))
                if match.any():
                    assert testind(w,n,new[match],bs[pick][match],m['ind'])[0,0]
        assert found==1,(o,k,found)
        print('pass',o,k,pt[o:o+k],len(ans[w]))
    rng=np.random.default_rng(11941)
    for n in [20,50,52,107,167]:
        for _ in range(10):
            k=int(rng.integers(10,n+1));o=int(rng.integers(n-k+1))
            for id in rng.integers(0,17576*len(schedules(n)[0]),size=50):
                sl=rows(id,n)[o:o+k]
                j=next(t for t in range(len(schedules(k)[0])) if np.array_equal(rows(t*17576+int(sl[0]//26)*26+(int(sl[0])-1)%26,k),sl))
                t=j*17576+int(sl[0]//26)*26+(int(sl[0])-1)%26
                assert any(a[0]==id for i,a in lift(np.array([t],'i4'),n,k,o))
    print('2,500 slice reconstructions passed')
def now():return dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')
def campaign(a):
    d=ROOT/'results'/a.tag;d.mkdir(parents=True,exist_ok=True)
    meta=d/'plan.json';done=d/'journal.jsonl'
    tasks=[];blocked=0;thin=0
    for c in a.cribs.split(','):
        c=c.upper();m=msg(a.target);ct=m['ct'];k=len(c)
        for o in range(len(ct)-k+1):
            if a.at and o+1 not in a.at:continue
            sub=ct[o:o+k]
            menu=compile_menu(sub,c,0)
            if menu is None:blocked+=1;continue
            ed,order,loop=menu
            if len(ed)<a.minletters:thin+=1;continue
            tasks.append(dict(crib=c,at=o+1,k=k,ct=sub,edges=len(ed),loop=len(loop)))
    if a.cycles:tasks.sort(key=lambda x:(x['loop']==0,x['loop'],-x['edges']))
    settings=dict(target=a.target,ref=a.ref,blocked=blocked,thin=thin,ct=ct,ind=m['ind'],tasks=tasks)
    if meta.exists():assert json.loads(meta.read_text())==settings
    else:meta.write_text(json.dumps(settings,indent=1))
    prev={json.loads(x)['job'] for x in done.read_text().splitlines()} if done.exists() else set()
    print(now(),'Total',len(tasks),'resume',len(prev),'blocked',blocked,'too short',thin,flush=True)
    end=dt.datetime.fromisoformat(a.until).timestamp()
    for i,x in enumerate(tasks):
        if i in prev:continue
        if time.time()>=end or (d/'STOP').exists():print('paused',i,flush=True);return
        t=time.time();r=run(x['ct'],x['crib'],0,ref=a.ref,workers=a.threads,cap=a.cap)
        count=sum(map(len,r.values()))
        if r:np.savez(d/f'{i:06d}.npz',**r)
        rec=dict(**x,job=i,count=count,secs=round(time.time()-t,3),end=now())
        with done.open('a') as f:f.write(json.dumps(rec)+'\n')
        print(now(),i,x['crib'],x['at'],'length',x['edges'],'loop',x['loop'],'partial',count,rec['secs'],flush=True)
    print(now(),'done',flush=True)
def screen(tag,strict=False):
    d=ROOT/'results'/tag;cfg=json.loads((d/'plan.json').read_text());ct=cfg['ct'];ref=cfg['ref']
    n=len(ct);ind=cfg['ind'];todo=collections.defaultdict(list)
    for f in sorted(d.glob('*.npz')):
        x=cfg['tasks'][int(f.stem)]
        with np.load(f) as z:
            for w in z.files:todo[w].append((int(f.stem),x,z[w]))
    leaders=[];nraw=nfull=nfit=0;models_ready=False
    for w,jobs in sorted(todo.items()):
        src=[];ids=[];bs=[]
        def process():
            nonlocal src,ids,bs,leaders,nfit,nfull
            if not src:return
            jj=np.concatenate(src);a=np.concatenate(ids);b=np.concatenate(bs);src=[];ids=[];bs=[]
            q=testind(w,n,a,b,ind,ref);nfull+=len(q);nfit+=int((q[:,0]>0).sum())
            if strict:
                ok=q[:,0]>0
                if not ok.any():return
                jj=jj[ok];a=a[ok];b=b[ok];q=q[ok]
            text=decipher(w,ct,a,b,ref);masked=text.copy()
            for j in np.unique(jj):
                x=cfg['tasks'][j];o=x['at']-1;k=x['k'];mask=jj==j
                if not all(r==s or r in '.?-' or s=='-' for r,s in zip(x['crib'],strpt(text[mask][0,o:o+k]))):raise ValueError(x)
                for left,right in x.get('pairs',[]):
                    if not np.array_equal(text[mask,o+left],text[mask,o+right]):raise ValueError(('unequal',x))
                    # Exclude one copy of each forced repetition from independent scoring.
                    masked[mask,o+right]=26
                for z,ch in enumerate(x['crib']):
                    if ch not in '.-?':masked[mask,o+z]=26
            metrics=rank_matrix(features(masked),q)
            for which in ['language','strict','repeat']:
                scores=metrics[which]
                for z in np.argpartition(-scores,min(12,len(scores)-1))[:12]:
                    j=jj[z];x=cfg['tasks'][j]
                    leaders.append((which,round(float(scores[z]),2),w,int(a[z]),display(q[z,3]),display(q[z,2]),strpt(text[z]),plugs(b[z]),x['crib'],x['at'],int(q[z,0])))
        for ix,x,hits in jobs:
            nraw+=len(hits)
            for local,boards in expand(hits):
                for which,new in lift(local,n,x['k'],x['at']-1):
                    ids.append(new);bs.append(boards[which]);src.append(np.full(len(new),ix,'i4'))
                    if sum(map(len,ids))>=40000:process()
        process()
        if nfull>=100000:print(now(),w,nraw,nfull,nfit,flush=True)
    out=[f'{tag} {nraw} local partial boards, {nfull} full path and board combinations, {nfit} indicator-compatible, before deduplication. Scores omit known crib letters.']
    print(out[0]);seen=set()
    for which in ['language','strict','repeat']:
        for j,a in enumerate(sorted((y for y in leaders if y[0]==which),key=lambda v:-v[1])[:100]):
            line=' '.join(map(str,a));out.append(line)
            if j<4 and a[6] not in seen:print(line);seen.add(a[6])
    (d/('strict.txt' if strict else 'review.txt')).write_text('\n'.join(out)+'\n')
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    elif sys.argv[1]=='review':screen(sys.argv[2],'strict' in sys.argv)
    else:
        p=argparse.ArgumentParser();p.add_argument('target');p.add_argument('tag');p.add_argument('cribs')
        p.add_argument('--cycles',action='store_true');p.add_argument('--minletters',type=int,default=13)
        p.add_argument('--threads',type=int,default=9);p.add_argument('--ref',default='B');p.add_argument('--cap',type=int,default=40000)
        p.add_argument('--at',type=int,nargs='+');p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
        campaign(p.parse_args())
