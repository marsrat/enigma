"""Independently reconstruct all winner boards in a jgap archive.
Uses the saved, unfilled ciphertext. Require the same gap locations,
aligned text and score on each retained row, and check the header on
every row. Score for language again, including boards below the GPU cut.
"""
from rank import *
from wire import Wire,wire_metrics
import compact,physical,jsearch,peer,drift,anchor,argparse,hashlib,time,sys,datetime
from search import now
def one(w,data,cfg,phys,r,st,ng,alg,d,end):
    ct=cfg['ct'];ref=cfg['ref'];n=len(ct)+2
    ids=peer.project(w,n,r,st)
    raw=np.load(data,mmap_mode='r')
    assert raw.shape==(len(phys),1)
    counts=np.zeros((4,11),'i8');gaps=np.zeros((n-1,n-1),'i8');ranked=collections.defaultdict(list)
    with np.load(d/(w+'.npz')) as z:
        ix=np.searchsorted(phys,z['physical'])
        stored={k:z[k] for k in ['ids','boards','score','text','gaps','header_hist']}
        assert np.array_equal(phys[ix],z['physical']) and len(np.unique(ix))==len(ix)
        assert np.array_equal(ids[ix],stored['ids'])
    stamp=time.time();verified=0
    for off in range(0,len(phys),40000):
        if time.time()>=end or (d/'allgap/STOP').exists():return
        sl=slice(off,off+40000);p=phys[sl];ii=ids[sl];packed=raw[sl,0].copy()
        b=compact.unpack(packed);hs=(packed>>56).astype('i4')
        decoded=peer.decodeind(w,r[sl],b,cfg['ind'],ref)
        hits=sum(((decoded//j)%26==(st[sl]//j)%26).astype('i4') for j in [676,26,1])
        assert np.array_equal(hits,hs)
        leads=(b>np.arange(26)).sum(1)
        np.add.at(counts,(hs,leads),1)
        inf,pt=drift.solve(w,ii,b,ct,ng,cfg['mu'],ref)
        score=hs*100000+inf[:,0];assert np.max(score)<=stored['score'][0]
        check=(ix>=off)&(ix<off+len(b));which=ix[check]-off
        assert np.array_equal(b[which],stored['boards'][check])
        assert np.array_equal(score[which],stored['score'][check])
        assert np.array_equal(pt[which],stored['text'][check])
        assert np.array_equal(inf[which,1:],stored['gaps'][check])
        assert (score>stored['score'][-1]).sum()==(score[which]>stored['score'][-1]).sum()
        verified+=len(which)
        np.add.at(gaps,(inf[:,1],inf[:,2]),1)
        f=features(pt);sc=rank_matrix(f,np.zeros((len(pt),4),'i4'))
        fields={k:sc[k] for k in ['language','word','words','quad','repeat']}
        if alg:
            fields.update(wire_metrics(alg.apply_wire(w,ref,pt,ii,b)))
            fields['blend']=.73*sc['language']+fields['adjusted']+.010*(inf[:,0]-11000)
        fields['anneal']=inf[:,0].astype(float)
        exact=(hs==3)&(leads==10)
        for cls,valid in [('any',np.ones(len(b),bool)),('ten',exact)]:
            if not valid.any():continue
            for name,v in fields.items():
                key=cls+'-'+name
                k=min(int(valid.sum()),10);top=np.argpartition(np.where(valid,-v,np.inf),k-1)[:k]
                for j in top:
                    if len(ranked[key])>=10 and v[j]<=ranked[key][-1]['value']:continue
                    start,ring=anchor.setting(p[j],cfg['choices']);msg=strpt(pt[j])
                    item=dict(value=float(v[j]),row=off+int(j),order=w,ring=ring,start=start,plug=plugs(b[j]),raw=msg,
                         pairs=int(leads[j]),header=int(hs[j]),gaps=inf[j,1:].tolist(),score=int(score[j]),original_cut=int(stored['score'][-1]))
                    ranked[key].append(item)
                    ranked[key]=sorted(ranked[key],key=lambda x:-x['value'])[:10]
    assert verified==len(ix) and np.array_equal(counts.sum(1),stored['header_hist'])
    assert int(gaps.sum())==len(phys)
    for v in ranked.values():
        x=v[0];g,enc=cfg['ind'].split();s=x['start'];p=x['plug'];ri=x['ring']
        answer=external(w,ri,g,p,enc,ref)
        assert sum(a==c for a,c in zip(answer,s))==x['header']
        assert external(w,ri,s,p,x['raw'],ref)==drift.missing(ct,*x['gaps'])
        assert drift.value(x['raw'],ng,cfg['mu'])==x['score']%100000
    print(now(),w,len(phys),'verified',verified,'strict',int(counts[3,10]),round(time.time()-stamp,2),ranked['ten-language'][0]['raw'],flush=True)
    return dict(order=w,counts=counts.tolist(),gaps=gaps.tolist(),verified=verified,results=ranked)
def go(a):
    d=ROOT/'results'/a.tag;out=d/('allgap' if not a.fast else 'quickgap');out.mkdir(exist_ok=True)
    cfg=json.loads((d/'settings.json').read_text());assert cfg['archive_winners']
    ns=argparse.Namespace(**cfg);phys,nr=jsearch.enumerated(ns)
    assert np.all(phys[1:]>phys[:-1]);ng=jsearch.choose_ng(ns)
    assert hashlib.sha256(ng.tobytes()).hexdigest()==cfg['ng_sha256']
    r,st=physical.physical(cfg,phys);st=st.astype('i4')@np.array([676,26,1],'i4')
    assert len(phys)==cfg['grid'];alg=Wire(4500,.19) if not a.fast else None
    end=datetime.datetime.fromisoformat(a.until).timestamp()
    records=[]
    for f in sorted(d.glob('[1-5][1-5][1-5].npz')):
        dest=out/(f.stem+'.json')
        if not dest.is_file():
            obj=one(f.stem,d/'terminal'/(f.stem+'.npy'),cfg,phys,r,st,ng,alg,d,end)
            if obj is None:break
            temp=dest.with_suffix('.part');temp.write_text(json.dumps(obj,indent=1));temp.replace(dest)
        records.append(json.loads(dest.read_text()))
    if not records:return
    summary={k:np.sum([r[k] for r in records],axis=0).tolist() for k in ['counts','gaps','verified']}
    summary['orders']=[r['order'] for r in records];summary['top']={}
    print('Orders',len(records),'reconstructed',np.sum(summary['counts']),'verified',summary['verified'],'ten and header',summary['counts'][3][10],flush=True)
    for key in records[0]['results']:
        top=sorted([v for r in records for v in r['results'][key]],key=lambda x:-x['value'])[:25]
        summary['top'][key]=top
        h=top[0];print(key,round(h['value'],2),h['order'],h['ring'],h['start'],h['raw'],h['gaps'],h['header'],h['pairs'],flush=True)
    (out/'summary.json').write_text(json.dumps(summary,indent=1))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tag');p.add_argument('--fast',action='store_true')
    p.add_argument('--until',default='2026-12-19T00:18:40+00:00');go(p.parse_args())

