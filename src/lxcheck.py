"""Review a completed 20-letter anchored search.

Keep exact full guesses separate from guesses containing free slots.
For partials we search for unforced text by evaluating each free span
with a word and character model. A fit to another guess using the same
data is not independent. No phrase correction is fed back to the solver.
"""
from lex import *
from multicrib import validate
import noise
def main(tag):
    d=ROOT/'results'/tag
    cfg=json.loads((d/'plan.json').read_text());review=json.loads((d/'review.json').read_text())
    assert review['summary']['complete'] and cfg['target']=='LXACA'
    opts=cfg['hypotheses'];used=collections.defaultdict(list)
    wt=json.loads((ROOT/'results/noise/channels.json').read_text())['summary']['weights']
    wt=np.array([wt[t] for t in noise.matrices])
    alg=Lex(6000,.16);allrows=review['hits'];out=[]
    for i,h in enumerate(allrows):
        for f in h['fits']:used[f['hyp']].append(i)
    windows=collections.Counter()
    for ix,g in enumerate(opts):
        goal=g['full'];n=len(goal);assert n==20
        rows=used[ix];hits=len(rows)
        assert hits==review['table'][ix]['hits']
        if not hits:continue
        unique={allrows[i]['raw']:i for i in rows}
        pt=np.frombuffer(''.join(unique).encode('ascii'),'u1').reshape(-1,n)-65
        want=np.array([ABC.find(c) for c in goal],'i4')
        dist=np.sum((pt!=want)&(want>=0),axis=1).astype('i4')
        assert int(dist.max())<=g['t']
        text=pt.copy();text[:,want>=0]=26
        f=alg.apply(text)
        merit=f[:,0]+.24*f[:,2]+.3*f[:,1]-dist*4.9
        sort=np.argsort(-merit);idx=np.array(list(unique.values()),'i4')
        keep=sort[:15 if '.' in goal else 100]
        best=[]
        for j in keep:
            h=allrows[idx[j]];validate(h,cfg,cfg['choices'])
            rec=noise.score(h['order'],h['ring'],h['start'],h['board'],cfg['ct'],goal,wt)
            assert rec['raw']==h['raw'] and rec['wrong']==dist[j]
            if '.' in goal:windows[rec['raw']]+=1
            best.append(dict(**h,free=strpt(text[j]),free_lex=float(f[j,0]),error_model=rec))
        r=dict(guess=goal,slots=g['known'],count=hits,readings=len(unique),
            nearest=int(dist.min()),distances=np.bincount(dist).tolist(),chosen=best)
        out.append(r)
        print(goal,hits,len(unique),r['distances'],*(v['raw'] for v in best[:3]),flush=True)
    (d/'extension.json').write_text(json.dumps(dict(source='review.json',table=out),indent=1))
if __name__=='__main__':main(sys.argv[1])
