"""Re-score exact header, 10-lead jointlanes outcomes. Check the residual
letters *outside* a positional hypothesis and count recurrent boards.
Neither dimension is statistically independent of the original annealing.
"""
from rank import *
import anchor,terms,sys,time
from search import now
def best(v,k):
    ix=np.argpartition(-v,min(k,len(v))-1)[:k]
    return ix[np.argsort(-v[ix])]
def lang(pt):
    return rank_matrix(features(pt),np.zeros((len(pt),4),'i4'))['language']
def process(w,src,cfg,forms,masks):
    labels=list(forms)
    with np.load(src) as z:
        bs=z['boards'];s=z['score']
        good=np.where((s>=300000)&((bs>np.arange(26)).sum(1)==10))[0]
        x={k:z[k][good] for k in ['ids','physical','lane','copies','context','score','reason']}
        bs=bs[good];q=x['context'];copies=x['copies'];sc=x['score']-300000
        obj=dict(w=w,rows=len(s),trials=int(z['trial_count']),unique=int(z['unique_terminal']),
           exact=int(z['exact_terminal']),eligible=len(good),hist=np.bincount(copies,minlength=cfg['reps']+1).tolist())
    pt=decipher(w,cfg['ct'],x['ids'],bs,cfg['ref']);allscore=lang(pt)
    by={}
    def save(label,selection,vals,templates=None,outside=None):
        rows=[]
        for j in best(vals,12):
            ix=selection[j]
            start,ring=anchor.setting(x['physical'][ix],cfg['choices'])
            plug=plugs(bs[ix]);reading=strpt(pt[ix])
            row=dict(value=round(float(vals[j]),3),language=round(float(allscore[ix]),3),
                 copies=int(copies[ix]),order=w,ring=ring,start=start,plug=plug,raw=reading,
                 anneal=int(sc[ix]),index=int(good[ix]),lane=int(x['lane'][ix]))
            if templates is not None:
                guess=templates[j];m=sum(a==b for a,b in zip(guess,reading))
                row.update(guess=guess,matched=m,known=len(guess)-guess.count('.'),residual=round(float(outside[j]),3))
            if not rows:
                g,c=cfg['ind'].split()
                assert external(w,ring,g,plug,c,cfg['ref'])==start
                assert external(w,ring,start,plug,reading,cfg['ref'])==cfg['ct']
            rows.append(row)
        by[label]=rows
    selection=np.arange(len(good))
    save('recurrence',selection,copies*1000.+allscore)
    save('recurring-language',selection,allscore+np.log2(copies)*3.5)
    save('language',selection,allscore)
    n=pt.shape[1];b,pen,ends=masks
    for k,grp in enumerate(labels):
        # Up to 600 results per order, from the union of all retention rules.
        sel=best(q[:,k].astype(float)*100.+allscore,600)
        start=ends[k-1] if k else 0;end=ends[k];g=b[start:end,:n]
        p=pt[sel];val=8*(p[:,None,:]==g).sum(2)-pen[start:end]
        match=val.max(1)
        assert np.all(match==q[sel,k])
        which=val.argmax(1)
        residual=p.copy();residual[g[which]<26]=26
        outside=lang(residual)
        templ=[forms[grp][ix] for ix in which]
        save(grp,sel,match*100.+allscore[sel],templ,outside)
        save(grp+'-outside',sel,.28*match+outside+np.log2(copies[sel])*2.,templ,outside)
    return dict(**obj,best=by)
def run(tag):
    d=ROOT/'results'/tag;cfg=json.loads((d/'settings.json').read_text())
    assert terms.sha(ROOT/'data'/cfg['forms'])==cfg['form_hash']
    forms,masks=terms.masks(cfg['ct'],cfg['forms']);assert list(forms)==cfg['groups']
    out=d/'contextual';out.mkdir(exist_ok=True);records=[]
    for f in sorted(d.glob('[1-5][1-5][1-5].npz')):
        w=f.stem;t=time.time();dest=out/(w+'.json')
        if not dest.exists():
            obj=process(w,f,cfg,forms,masks)
            temp=dest.with_suffix('.part');temp.write_text(json.dumps(obj,indent=1));temp.replace(dest)
            print(now(),w,obj['eligible'],obj['hist'],round(time.time()-t,2),flush=True)
        records.append(json.loads(dest.read_text()))
    summary={k:sum(r[k] for r in records) for k in ['rows','trials','unique','exact','eligible']}
    summary.update(hist=np.sum([r['hist'] for r in records],axis=0).tolist(),orders=len(records))
    print(summary,flush=True);summary['top']={}
    for label in records[0]['best']:
        hits=sorted((row for r in records for row in r['best'][label]),key=lambda x:-x['value'])[:40]
        summary['top'][label]=hits
        h=hits[0];print(label,h['copies'],h['order'],h['ring'],h['start'],h['raw'],h.get('matched',''),h.get('known',''),h.get('guess',''),flush=True)
    (out/'summary.json').write_text(json.dumps(summary,indent=1))
if __name__=='__main__':run(sys.argv[1])

