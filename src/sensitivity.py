"""Sensitivity to wrong or partially copied day settings.
Hold the published plugboard fixed across all standard wheel/ring choices.
With the nominal wheel order, test every ring and every message start
(separate tests) under <=1 lead edit. Finally try two edits at the exact
published rotor settings. The 'starts' test ignores the indicator during
the search and labels its status separately.
"""
import argparse,itertools,sys,time,datetime as dt
from peer import *
from reuse import keymap
from search import now
from lex import Lex
def changes(b):
    yield tuple(b)
    p=[(i,v) for i,v in enumerate(b) if i<v]
    u=[i for i,v in enumerate(b) if i==v]
    for c,(x,y) in enumerate(p):
        v=list(b);v[x]=x;v[y]=y
        yield tuple(v)
        for j in u:
            for h in (x,y):
                a=v.copy();a[j]=h;a[h]=j;yield tuple(a)
        for i,j in itertools.combinations(u,2):
            a=v.copy();a[i]=j;a[j]=i;yield tuple(a)
        for i,j in p[c+1:]:
            for r,s in [(i,j),(j,i)]:
                a=v.copy();a[x]=r;a[r]=x;a[y]=s;a[s]=y;yield tuple(a)
    if len(p)<10:
        for i,j in itertools.combinations(u,2):
            a=list(b);a[i]=j;a[j]=i;yield tuple(a)
def chunks(mode,ow,ring,b):
    ix=np.arange(17576,dtype='i4')
    if mode=='rotors':
        for w in ORDERS:yield w,w,ix,np.tile(np.array(b,'u1'),(17576,1)),None
        return
    near=np.array(list(dict.fromkeys(changes(b))),'u1')
    assert len(near)==371
    if mode=='two':
        full=np.array(sorted({p for z in near.tolist() for p in changes(z)}),'u1')
        yield 'two',ow,np.full(len(full),namecode(ring),'i4'),full,None
        return
    for j in range(0,len(near),3):
        t=near[j:j+3];bs=np.repeat(t,len(ix),axis=0)
        if mode=='starts':
            yield str(j),ow,np.full(len(bs),namecode(ring),'i4'),bs,np.tile(ix,len(t))
        elif mode=='rings':
            yield str(j),ow,np.tile(ix,len(t)),bs,None
def evaluate(alg,m,w,r,b,st):
    proposed=decodeind(w,r,b,m['ind'],'B');z=proposed if st is None else st
    idx=project(w,len(m['ct']),r,z)
    pt=decipher(w,m['ct'],idx,b)
    matches=(z==proposed)
    vals=alg.apply(pt);f,g,u,h,k,l,a,x=vals.T
    scores=dict(phrase=f,blend=f-.41*g+.34*h,character=g+.3*h,domain=u+.4*h)
    if st is not None:scores['indicator']=f+10000*matches
    out=[]
    for title,score in scores.items():
        for j in np.argpartition(-score,3)[:3]:
            pair=plugs(b[j]);msg=display(z[j]);rg=display(r[j]);s=strpt(pt[j])
            assert crypt(w,rg,msg,pair,m['ct'])==s
            if matches[j]:assert crypt(w,rg,m['ind'][:3],pair,m['ind'][4:])==msg
            out.append((title,round(float(score[j]),3),int(matches[j]),w,rg,msg,s,pair,display(proposed[j])))
    return out,int(matches.sum())
def run(a):
    base=ROOT/'results'/a.tag;base.mkdir(exist_ok=True)
    keys=json.loads((ROOT/'data/historical_keys.json').read_text())
    cfg={k:v for k,v in vars(a).items() if k!='until'}
    meta=base/'settings.json'
    if meta.exists():assert json.loads(meta.read_text())==cfg
    else:meta.write_text(json.dumps(cfg,indent=2))
    until=dt.datetime.fromisoformat(a.until).timestamp()
    alg=Lex(2400)
    for target in a.pairs:
        lab,day=target.split('@');m=lookup(lab);w,ring,p=keys[day];b=board(p)
        for mode in a.modes:
            dest=base/(target+'-'+mode+'.jsonl');existing={}
            if dest.exists():existing={v['batch']:v for v in map(json.loads,dest.read_text().splitlines())}
            for batch,wo,r,bs,st in chunks(mode,w,ring,b):
                if batch in existing:continue
                if time.time()>=until or (base/'STOP').exists():return
                rows,exact=evaluate(alg,m,wo,r,bs,st)
                rec=dict(batch=batch,count=len(r),fits=exact,top=rows,t=now());existing[batch]=rec
                with dest.open('a') as f:f.write(json.dumps(rec)+'\n')
            allrows=[r for v in existing.values() for r in v['top']]
            heads=[]
            print(now(),target,mode,len(existing),'tried',sum(r['count'] for r in existing.values()),'fits',sum(r['fits'] for r in existing.values()),flush=True)
            for title in sorted(set(q[0] for q in allrows)):
                top=sorted((q for q in allrows if q[0]==title),key=lambda r:-r[1])[:12]
                if title in ['phrase','indicator']:
                    x=top[0]
                    assert external(x[3],x[4],x[5],x[7],x[6])==m['ct']
                    print(*x,flush=True)
                heads.extend(' '.join(map(str,x)) for x in top)
            dest.with_suffix('.txt').write_text('\n'.join(heads)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tag');p.add_argument('pairs',nargs='+')
    p.add_argument('--modes',nargs='+',choices=['rotors','two','rings','starts'],default=['two','rotors','rings','starts'])
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    run(p.parse_args())
