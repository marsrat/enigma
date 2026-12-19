"""Independent-restart agreement on terminal switchboard at each path.
Use only a lanes.py output. Include non-indicator cases as a control.
Any frequency estimates refer to this optimizer and its RNG, not to the
probability of a key or reading. All copies >=3 were saved, including
when not language winner and irrespective of the indicator.
"""
from lex import *
def scan(file, cfg, alg):
    w=file.stem;ct=cfg['ct'];ref=cfg['ref']
    with np.load(file) as z:
        which=np.flatnonzero(z['copies']>=3)
        ids=z['ids'][which];bs=z['boards'][which]
        score=z['score'][which];dup=z['copies'][which]
        fits=z['fits'][which];wins=z['winner'][which]
        runs=int(z['lane_count']);vis=int(z['visited']);distinct=int(z['unique_terminal'])
    pairs=(bs>np.arange(26)).sum(1)
    good=(fits>0);ten=(pairs==10);idx=good&ten
    freq={}
    for title,k in [('all',dup>=3),('indicator',good),('ten',ten),('both',idx)]:
        freq[title]=np.bincount(dup[k],minlength=cfg['reps']+1).tolist()
    report=dict(order=w,visits=vis,launches=runs,distinct=distinct,counts=freq,best={})
    if not len(ids):return report
    attrs=testind(w,len(ct),ids,bs,cfg['ind'],ref)
    assert np.all(fits==attrs[:,0])
    pt=decipher(w,ct,ids,bs,ref)
    v,prior,g,m,c,l,diff,fb=alg.apply(pt).T
    s=rank_matrix(features(pt),attrs)['language']
    soft=v-.24*prior+.21*m
    weak=attrs[:,1].clip(0,2)
    combo=.46*soft+.62*s
    criteria=dict(recurrence=(dup.astype(float)*100+combo,np.ones(len(ids),bool)),
       match=(combo+1.8*dup,idx),text=(combo,ten),observed=(combo+2*dup,idx&(weak>0)),
       attached=(dup.astype(float)*100+combo,idx),other=(combo+1.8*dup,good&~ten),
       word=(soft+dup,idx),character=(s+dup,idx))
    for label,(val,mask) in criteria.items():
        options=np.flatnonzero(mask)
        best=options[np.argsort(-val[options])[:10]]
        rows=[]
        for j in best:
            plug=plugs(bs[j]);raw=strpt(pt[j])
            if not rows:assert plain(w,int(ids[j]),plug,ct,ref)==raw
            row=(round(float(val[j]),2),int(dup[j]),w,int(ids[j]),display(attrs[j,3]),display(attrs[j,2]),int(pairs[j]),int(fits[j]),int(weak[j]),raw,plug,int(score[j]),int(wins[j]),int(which[j]))
            rows.append(row)
        report['best'][label]=rows
    return report
def main(tag):
    d=ROOT/'results'/tag;cfg=json.loads((d/'settings.json').read_text())
    sub=d/'recurrent';sub.mkdir(exist_ok=True);alg=Lex()
    counts=collections.defaultdict(lambda:np.zeros(cfg['reps']+1,'i8'))
    ranking=collections.defaultdict(list);n=visits=starts=distinct=0
    for f in sorted(d.glob('???.npz')):
        cache=sub/(f.stem+'.json')
        if not cache.is_file():
            rep=scan(f,cfg,alg);cache.write_text(json.dumps(rep))
        else:rep=json.loads(cache.read_text())
        n+=1;visits+=rep['visits'];starts+=rep['launches'];distinct+=rep['distinct']
        for k,v in rep['counts'].items():counts[k]+=v
        for k,v in rep['best'].items():ranking[k].extend(v)
    lines=[f'{tag} {n} orders {visits:,} settings {starts:,} restarts {distinct:,} distinct terminal boards at those paths',
           'Saved multiplicity distribution by path/board, starting at three copies']
    for label,v in counts.items():lines.append(f'{label} {v.sum()} {v[3:].tolist()}')
    lines.append('label rank copies order path rings start leads fits weak raw plugboard GPUscore winner sourceRow')
    print('\n'.join(lines))
    seen=set()
    for label,items in ranking.items():
        for i,row in enumerate(sorted(map(tuple,items),reverse=True)[:100]):
            text=label+' '+' '.join(map(str,row));lines.append(text)
            if i<3 and row[9] not in seen:print(text);seen.add(row[9])
    (sub/'review.txt').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main(sys.argv[1])

