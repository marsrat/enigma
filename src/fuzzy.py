"""Cross-check full retained samples with approximate field matches.
Offline post-processing only. Use on independent optimizer outputs. A
match to material contributing to language training has no independent
corroborative force. All scores are heuristics for human inspection.
"""
import argparse,sys,time,concurrent.futures as cf,ctypes as C,datetime as dt
from rank import *
from peer import lookup
from search import now,sha
api=C.CDLL(str(ROOT/'build/fuzzy.dll')).findtext
api.argtypes=[C.c_int,C.c_int]+[C.c_void_p]*7;api.restype=None
def terms():
    vocab=(ROOT/'data/fieldwords.txt').read_text().split()
    vocab+=[l for l in (ROOT/'data/phrases-extra.txt').read_text().splitlines() if l and not l.startswith('#')]
    for k,t in json.loads((ROOT/'data/controls.json').read_text()).items():
        for s in t['pt'].split('-'):
            vocab.extend(s[j:j+48] for j in range(0,len(s),28))
    vocab.extend(z.split()[1] for z in (ROOT/'data/k-reports.txt').read_text().splitlines() if z and not z.startswith('#'))
    return sorted({s for s in vocab if len(s)>=5 and set(s)<=set(ABC)})
class Fuzzy:
    def __init__(self,words):
        self.words=words
        text=np.array(num(''.join(words)),'u1');base=np.cumsum([0]+list(map(len,words)),dtype='i4')
        cells=[]
        for j,w in enumerate(words):
            z=num(w)
            for i in range(len(w)-3):
                h=(((z[i]*26+z[i+1])*26+z[i+2])*26+z[i+3])
                cells.append((h,j,i,len(w)))
        z=np.array(sorted(cells),'i4');entries=z[:,1:].copy()
        off=np.r_[0,np.bincount(z[:,0],minlength=26**4)].cumsum(dtype='i4')
        from gram import counts
        x=counts()[0];x=x.sum(0)+x.sum(1)
        gain=np.clip(np.rint(-np.log(x/x.sum())*8),16,31).astype('u1')
        self.args=(off,entries,text,base,gain)
    def apply(self,pts):
        assert pts.dtype==np.uint8 and pts.flags.c_contiguous and pts.shape[1]<=250
        out=np.empty((len(pts),12),'i4')
        api(*pts.shape,*ptr(pts,*self.args,out))
        return out
    def explain(self,z):
        top,id,off,j,k,unit,dp,rep,a,gap,c,u=map(int,z)
        return [self.words[id][off:off+k] if id>=0 else '',j+1,a+1,gap,c,u]
def tests():
    rng=np.random.default_rng(511)
    alg=Fuzzy(['QUARTIERMEISTER','WOBLEIBTZAHLENMELDUNGFRAGE','ZAHLENMELDUNG','MELDUNGX','ABCDXEFGHIJKLMONOP','XXXHALLOXX'])
    for n in (20,52,97,109,200):
        pts=rng.integers(0,27,size=(300,n),dtype='u1')
        for j,q in enumerate(pts):
            w=alg.words[j%len(alg.words)];k=min(n,len(w));b=int(rng.integers(0,n-k+1))
            q[b:b+k]=num(w[:k]);q[rng.integers(0,n,4)]=rng.integers(0,27,4)
        z=alg.apply(pts);gain=alg.args[-1]
        for q,row in zip(pts,z):
            top,id,off,j,k,unit,dp,rep,a,gap,c,u=map(int,row)
            if top:
                s=alg.words[id];v=s[off:off+k];p=strpt(q[j:j+k])
                assert len(v)==len(p)==k
                hits=sum(-3 if a=='-' else int(gain[ABC.index(a)]) if a==b else -32 for a,b in zip(p,v))
                assert top==hits+13*(len(s)==k)+7*(j==off==0)
            else:assert all(w[k:k+4] not in strpt(q) for w in alg.words for k in range(len(w)-3))
            if rep:
                same=[x for x,y in zip(q[a:a+gap-1],q[a+gap:a+2*gap-1]) if x==y and x!=26]
                assert len(same)==c and len(set(same))==u
    print('1500 alignment scores, locations and repeated-letter counts independently checked.')
def process(d,sub,cfg,a,f,alg,until):
    start=time.time();w=f.stem;ref=cfg['ref'];ct=cfg['ct'];m=lookup(cfg['target'])
    with np.load(f) as z:
        ids=z['ids'];bs=z['boards'];legacy=z['score'];pts=z['text'] if 'text' in z else None
        gaps=z['gaps'] if 'gaps' in z else None
    if a.limit:ids=ids[:a.limit];bs=bs[:a.limit]
    keep=collections.defaultdict(list);valid=0;maximum=[]
    for begin in range(0,len(ids),a.chunk):
        if time.time()>until or (sub/'STOP').exists():return
        sl=slice(begin,begin+a.chunk);p=bs[sl];idx=ids[sl]
        text=pts[sl] if pts is not None else decipher(w,ct,idx,p,ref)
        at=testind(w,text.shape[1],idx,p,m['ind'],ref);valid+=int((at[:,0]>0).sum())
        mat=alg.apply(np.ascontiguousarray(text));mx,unit,dp,rep=mat[:,[0,5,6,7]].astype('f4').T
        maximum.append(int(mx.max()))
        primary=mx*.5+dp+rep*.32+unit*.28
        flags=(at[:,0]>0)*100000+np.clip(at[:,1],0,2)*14
        ranks=dict(frag=mx+.08*dp,lex=primary,twin=rep+.08*dp,
                  fits=primary+flags,fitseg=mx+.12*dp+flags,fitrep=rep+.09*dp+flags)
        for lab,val in ranks.items():
            kk=min(8,len(val))
            for j in np.argpartition(-val,kk-1)[:kk]:
                if lab.startswith('fit') and at[j,0]<1:continue
                detail=alg.explain(mat[j])
                keep[lab].append((round(float(val[j]),2),w,int(idx[j]),display(at[j,3]),display(at[j,2]),int(begin+j),
                       strpt(text[j]),plugs(p[j]),*detail,mat[j,[0,5,6,7]].tolist(),
                       [] if gaps is None else gaps[begin+j].tolist()))
    result=dict(order=w,evaluated=len(ids),compatible=valid,max=max(maximum),leaders={k:sorted(v,reverse=True)[:8] for k,v in keep.items()})
    (sub/(w+'.part')).write_text(json.dumps(result));(sub/(w+'.part')).replace(sub/(w+'.json'))
    print(now(),d.name,w,len(ids),valid,max(maximum),round(time.time()-start,2),flush=True)
def summarize(sub):
    jobs=[];rankings=collections.defaultdict(list)
    for x in sorted(sub.glob('???.json')):
        v=json.loads(x.read_text());jobs.append(v)
        for k,t in v['leaders'].items():rankings[k]+=t
    head=f"{sub.parent.name} {len(jobs)} orders, {sum(x['evaluated'] for x in jobs)} retained samples screened, {sum(x['compatible'] for x in jobs)} with indicator. Heuristic scores only."
    report=[head,'metric score order path ring start source_index plaintext plugs / fragment start / echo start distance matches distinct [frag, unit, coverage, repeat] [extra gaps]']
    print(head,flush=True)
    for lab,x in rankings.items():
        for i,t in enumerate(sorted(x,reverse=True)[:100]):
            line=lab+' '+' '.join(map(str,t));report.append(line)
            if i==0:print(line,flush=True)
    (sub/'review.txt').write_text('\n'.join(report)+'\n')
def campaign(a):
    stop=dt.datetime.fromisoformat(a.until).timestamp()
    words=terms();alg=Fuzzy(words)
    for tag in a.tags:
        d=ROOT/'results'/tag;cfg=json.loads((d/'settings.json').read_text());sub=d/a.out;sub.mkdir(exist_ok=True)
        settings=dict(limit=a.limit,terms=words,code=sha(ROOT/'src/fuzzy.c'))
        j=sub/'settings.json'
        if j.exists():assert json.loads(j.read_text())==settings
        else:j.write_text(json.dumps(settings,indent=1))
        with cf.ThreadPoolExecutor(a.threads) as pool:
            tasks=[pool.submit(process,d,sub,cfg,a,f,alg,stop) for f in sorted(d.glob('???.npz')) if not (sub/(f.stem+'.json')).exists()]
            for u in tasks:u.result()
        summarize(sub)
        if time.time()>stop:break
if __name__=='__main__':
    if sys.argv[1]=='test':tests()
    else:
        p=argparse.ArgumentParser()
        p.add_argument('tags',nargs='+');p.add_argument('--limit',type=int,default=0);p.add_argument('--out',default='aligned')
        p.add_argument('--chunk',type=int,default=12500);p.add_argument('--threads',type=int,default=2)
        p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
        campaign(p.parse_args())
