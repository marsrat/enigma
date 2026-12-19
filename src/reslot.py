"""Cross-check a saved RXPSB board under explicit count hypotheses.

Scores never change the transcribed characters. Only indicator-compatible
ten-plug boards are considered. In addition to the published 107 slots,
the sender count would permit 109. Maximize the score for the positions
of two additional unknowns on the *same* ring and starting windows.
Both can fall after the last observed letter. Also report the restricted
case of gaps immediately at the two existing dots (split 0-2, 1-1, 2-0).
All runs preserve the position of every observed letter relative to the
other letters. These alternatives are not an exact decryption of the grid.
"""
from wire import *
from peer import enumerate_rings,project,decodeind
import drift,gram
MODEL='n-.17-.36-.15-.17-.08-28-.3'
def get(w,cfg,file,ct,ind):
    ref=cfg['ref']
    with np.load(file) as z:
        if 'physical' in z:
            pp=z['physical'];ix=np.flatnonzero(z['score']>=300000)
            ph=pp[ix];base=np.array([namecode(c) for c in cfg['choices']],'i4')
            st=base[ph//17576];b=z['boards'][ix]
            ring=((-(ph//676))%26)*676+(-(ph//26)%26)*26+(-ph%26)
            ring=ring.astype('i4')
            assert np.array_equal(project(w,len(ct),ring,st),z['ids'][ix])
        else:
            ix,ring,st,b=enumerate_rings(w,z,dict(ct=ct,ind=ind),ref)
    ok=np.sum(b>np.arange(26),axis=1)==10
    assert np.array_equal(decodeind(w,ring[ok],b[ok],ind,ref),st[ok])
    return ix[ok],ring[ok],st[ok],b[ok]
def one(out,cfg,file,alg,ng,mu,end,layouts):
    t0=time.time();w=file.stem;m=lookup('RXPSB');ct=m['ct'];n=len(ct);ind=m['ind'];ref=cfg['ref']
    assert cfg['ct']==ct and cfg['target']=='RXPSB'
    ii,r,s,b=get(w,cfg,file,ct,ind)
    dpos=[i for i,c in enumerate(ct) if c=='-'];assert dpos==[17,103]
    index109=project(w,n+2,r,s)
    index107=project(w,n,r,s)
    keep=collections.defaultdict(list);selected=collections.Counter()
    for off in range(0,len(b),12000):
        if (out/'STOP').exists() or time.time()>end:return
        sl=slice(off,off+12000);p=b[sl];ids=index109[sl];q=index107[sl]
        if not len(p):continue
        raw=decipher(w,ct,q,p,ref)
        for typ in layouts:
            if typ=='dynamic':
                info,pt=drift.solve(w,ids,p,ct,ng,mu,ref)
                loc=info[:,1:]
                selected['both_tail']+=int(np.sum((loc==n).all(1)))
                selected['one_tail']+=int(np.sum((loc[:,1]==n)&(loc[:,0]<n)))
                selected['both_internal']+=int(np.sum(loc[:,1]<n))
            else:
                split=int(typ)
                loc=np.tile(np.array([dpos[0]]*split+[dpos[1]]*(2-split),'i4'),(len(p),1))
                sub=drift.missing(ct,*loc[0])
                pt=decipher(w,sub,ids,p,ref)
            mat,trace=alg.apply_wire(w,ref,pt,ids,p,True)
            for lab,v in wire_metrics(mat).items():
                k=min(len(v),5)
                for j in np.argpartition(-v,k-1)[:k]:
                    full=drift.missing(ct,*loc[j]);text=strpt(pt[j]);orig=strpt(raw[j]);ix=int(ii[off+j])
                    rg=display(r[off+j]);st=display(s[off+j]);leads=plugs(p[j])
                    rec=(round(float(v[j]),3),w,rg,st,leads,ix,int(ids[j]),loc[j].tolist(),orig,full,text,alg.explain(pt[j],trace[j]))
                    keep[typ+'-'+lab].append(rec)
    top={lab:sorted(ar,reverse=True)[:6] for lab,ar in keep.items()}
    for ar in top.values():
        _,_,rg,st,pl,_,idx,gaps,orig,full,text,_=ar[0]
        assert full==drift.missing(ct,*gaps)
        assert crypt(w,rg,ind[:3],pl,ind[4:],ref)==st
        assert crypt(w,rg,st,pl,orig,ref)==ct
        assert external(w,rg,st,pl,text,ref)==full
        assert index(w,rg,st,len(full))==idx
    tmp=out/(w+'.part');tmp.write_text(json.dumps(dict(count=len(b),variants=selected,top=top)));tmp.replace(out/(w+'.json'))
    print(now(),out.parent.name,w,len(b),dict(selected),round(time.time()-t0,2),flush=True)
def summarize(out):
    n=done=0;selected=collections.Counter();keep=collections.defaultdict(list)
    for f in out.glob('???.json'):
        data=json.loads(f.read_text());done+=1;n+=data['count'];selected.update(data['variants'])
        for lab,ar in data['top'].items():keep[lab]+=ar
    lines=[f'{out.parent.name} {done} orders {n} physical settings with ten leads and an exact indicator, dynamic placement {dict(selected)}',
        'case score order rings start board source_row idx109 [extra gaps after slots] RAW107 PADDED109 READING109 | guessed words']
    print(lines[0]);seen=set()
    for lab,ar in sorted(keep.items()):
        for i,r in enumerate(sorted(ar,reverse=True)[:40]):
            line=lab+' '+' '.join(map(str,r[:-1]))+' | '+r[-1];lines.append(line)
            if i==0 and r[10] not in seen:print(lab,r[0],r[1],r[7],r[10]);seen.add(r[10])
    (out/'review.txt').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tags',nargs='+');p.add_argument('--threads',type=int,default=1)
    p.add_argument('--cases',default='dynamic,0,1,2');p.add_argument('--suffix',default='')
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    a=p.parse_args();end=dt.datetime.fromisoformat(a.until).timestamp()
    alg=Wire(4500,.19);ng=gram.get(MODEL);mu=102
    for tag in a.tags:
        d=ROOT/'results'/tag;out=d/('realign'+a.suffix);out.mkdir(exist_ok=True)
        cfg=json.loads((d/'settings.json').read_text())
        opts=dict(model=MODEL,mu=mu,cases=a.cases,source=sha(ROOT/'src/reslot.py'),
                  wire=sha(ROOT/'src/wire.c'),channel=sha(ROOT/'results/noise/channels.json'))
        meta=out/'options.json'
        if meta.exists():assert json.loads(meta.read_text())==opts
        else:meta.write_text(json.dumps(opts))
        with cf.ThreadPoolExecutor(a.threads) as pool:
            jobs=[pool.submit(one,out,cfg,f,alg,ng,mu,end,a.cases.split(',')) for f in sorted(d.glob('???.npz')) if not (out/(f.stem+'.json')).exists()]
            for j in jobs:j.result()
        summarize(out)
