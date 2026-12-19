"""Search archived boards for partial agreements with a new historical crib."""
from rank import *
from search import now,sha
from peer import lookup
from anchor import setting
import argparse,concurrent.futures as cf
api=C.CDLL(str(ROOT/'build/pattern.dll')).pattern
api.argtypes=[C.c_int]*3+[C.c_void_p]*3+[C.c_int]*2+[C.c_void_p];api.restype=None
def compiled(texts):
    assert len(texts) and max(map(len,texts))<=64
    bins=np.zeros((len(texts),26),'u8');known=[]
    for i,t in enumerate(texts):
        for c in set(t)-{'.'}:
            bins[i,ABC.index(c)]=sum(1<<j for j,d in enumerate(t) if d==c)
        known.append([len(t)-t.count('.'),len(t)])
    return bins,np.array(known,'i4')
def score(x,pre,limit,mode=12):
    assert x.flags.c_contiguous and x.dtype==np.uint8 and x.shape[1]<=64
    z=np.empty((len(x),4),'i4')
    api(*x.shape,len(pre[0]),*ptr(x,*pre),limit,mode,z.ctypes.data)
    return z
def verify(t,phrase,row,mode=12):
    v,j,hits,r=map(int,row);p=phrase[j];assert 0<=r<=len(t)-len(p)
    assert hits==sum(x==y for x,y in zip(p,t[r:]))
    assert v==100*hits-(len(p)-p.count('.'))*mode
def test():
    rng=np.random.default_rng(62134)
    for n in (20,52,64):
        x=rng.integers(0,27,(230,n),dtype='u1')
        t=[''.join(rng.choice(list(ABC+'.'),k)) for k in (6,13,14,18,n)]
        z=score(x,compiled(t),n)
        for s,r in zip(x,z):
            p=strpt(s);verify(p,t,r)
            assert r[0]==max(100*sum(a==b for a,b in zip(w,p[o:]))-12*(len(w)-w.count('.')) for w in t for o in range(n-len(w)+1))
    print('690 comparisons against direct enumeration passed.')
def patterns(filename):
    data=(ROOT/'data'/filename).read_text(encoding='utf-8-sig').splitlines();out={}
    for l in data:
        if not l or l.startswith('#'):continue
        label,span,phrase=l.split()[:3];group=out.setdefault((label,int(span)),[])
        group.append(phrase)
    return [(key,span,items,compiled(items)) for (key,span),items in out.items()]
def one(out,cfg,f,form,a,until):
    w=f.stem;ct=cfg['ct'];n=len(ct);ref=cfg.get('ref','B')
    ind=lookup(cfg['target'])['ind'];t0=time.time()
    with np.load(f) as z:
        ids=z['ids'];bs=z['boards'];physical=z['physical'] if 'physical' in z else None;sc=z['score']
    keep=collections.defaultdict(list)
    for i in range(0,len(ids),20000):
        if time.time()>until or (out/'STOP').exists():return
        sl=slice(i,i+20000);q=ids[sl];p=bs[sl]
        pt=decipher(w,ct,q,p,ref)
        if physical is None:
            h=testind(w,n,q,p,ind,ref);good=h[:,0]>0
        else:good=sc[sl]>=300000
        for key,span,phrases,bins in form:
            values=score(pt,bins,span)
            for lab in [key] if good.all() else [key,'fit-'+key]:
                mask=values[:,0].copy()
                if lab!=key:mask[~good]=-100000
                l=min(len(mask),6)
                for u in np.argpartition(-mask,l-1)[:l]:
                    if mask[u]==-100000:continue
                    s=strpt(pt[u]);v,j,hit,off=map(int,values[u]);verify(s,phrases,values[u])
                    if physical is None:st,r=display(h[u,2]),display(h[u,3])
                    else:st,r=setting(physical[i+u],cfg['choices'])
                    rec=(v,hit,w,int(q[u]),r,st,int(i+u),s,plugs(p[u]),phrases[j],off+1,bool(good[u]))
                    keep[lab].append(rec)
    data=dict(count=len(ids),leaders={k:sorted(t,reverse=True)[:8] for k,t in keep.items()})
    tmp=out/(w+'.part');tmp.write_text(json.dumps(data));tmp.replace(out/(w+'.json'))
    print(now(),w,len(ids),round(time.time()-t0,3),flush=True)
def summarize(out,cfg):
    buckets=collections.defaultdict(list);done=0;n=0
    for f in out.glob('???.json'):
        j= json.loads(f.read_text());done+=1;n+=j['count']
        for k,t in j['leaders'].items():buckets[k]+=t
    lines=[f'{out.parent.name} {done} orders {n} saved candidates',
        'metric adjusted hits order path ring start row ACTUAL_RAW plugs HYPOTHESIS offset headerOK']
    print(lines[0]);seen=set()
    for lab,t in sorted(buckets.items()):
        for i,r in enumerate(sorted(t,reverse=True)[:60]):
            line=lab+' '+' '.join(map(str,r));lines.append(line)
            if i<3 and r[7] not in seen:
                assert plain(r[2],r[3],r[8],cfg['ct'],cfg['ref'])==r[7]
                print(line);seen.add(r[7])
    (out/'review.txt').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':
    if sys.argv[1]=='test':test();sys.exit()
    p=argparse.ArgumentParser();p.add_argument('file');p.add_argument('tags',nargs='+')
    p.add_argument('--threads',type=int,default=2);p.add_argument('--until',default='2026-12-19T00:18:15+00:00');a=p.parse_args()
    form=patterns(a.file);until=dt.datetime.fromisoformat(a.until).timestamp()
    for tag in a.tags:
        d=ROOT/'results'/tag;out=d/('pattern-'+Path(a.file).stem);out.mkdir(exist_ok=True)
        cfg=json.loads((d/'settings.json').read_text());assert all(len(q)<=len(cfg['ct']) for _,__,ts,___ in form for q in ts)
        opt=dict(file=a.file,hash=sha(ROOT/'data'/a.file),source=sha(ROOT/'src/pattern.c'))
        meta=out/'options.json'
        if meta.exists():assert json.loads(meta.read_text())==opt
        else:meta.write_text(json.dumps(opt))
        with cf.ThreadPoolExecutor(a.threads) as pool:
            jobs=[pool.submit(one,out,cfg,f,form,a,until) for f in sorted(d.glob('???.npz')) if not (out/(f.stem+'.json')).exists()]
            for j in jobs:j.result()
        summarize(out,cfg)
